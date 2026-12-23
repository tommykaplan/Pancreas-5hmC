#!/usr/bin/env python3
"""v10. Call extended 5hmC domains in ONE individual or pooled sample.

python3 beta_domains10.py --beta Beta-10.5hmC.beta --cpg hg38.CpG.bed.gz \
    --out Beta-10.5hmC.domains.bed --k 2

Requires Python 3.9+, NumPy and SciPy. Use a zero-based BED in binary CpG
order, sorted within each chromosome. .beta = uint8 (modified,total) pairs,
.lbeta = little-endian uint16 pairs. BED coordinates are half-open.

1. Filter CpGs by coverage. Average CpG fractions within fixed physical bins.
   Require both min_cpgs passing sites and min_cpg_fraction of all reference
   CpGs in each bin. Exactly 10 reads passes at the default depth. Empty bins
   remain missing. Use --min_cpg_fraction 0 --min_callable 0.7 for v9 defaults.
2. Smooth fractions by normalized Gaussian convolution. Missing bins retain
   their positions and are excluded from the numerator and denominator.
   Long uncallable runs block smoothing and merging.
3. Compute Q25 and Q50 across ALL callable smoothed bins in this sample.
   The single genome-wide threshold is Q50 + k*(Q50-Q25). Select bins at
   or above this threshold, merge nearby runs and filter span and callability.
   No absolute mean filter. If Q25=Q50 the relative scale is undefined and
   the program stops rather than labeling all background bins as enriched.

Writes BED4, <out>.qc.tsv (global quantiles and by-chromosome counts) and
<out>.npz (unsmoothed bin means, missing as NaN, for the comparison script).
The companion filenames omit the final .gz if present. In BED4, mean_beta
is the unweighted mean of callable, unsmoothed bin fractions across the span,
including bridged callable bins. mean_score and max_score refer to smoothed
(beta-Q50)/(Q50-Q25). No score is a P value. The final bin is clipped at the
last CpG BED end. --region restricts output, never the background estimate.
Use a distinct --out path for each job. Outputs are replaced only with --force.
"""
import argparse
from array import array
import gzip
import hashlib
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import numpy as np
from scipy.ndimage import gaussian_filter1d


def bp(s):
    m = re.fullmatch(r'(\d+)(kb|mb|bp)?', s.lower())
    if not m:
        raise argparse.ArgumentTypeError('expected integer bp, Kb or Mb')
    return int(m[1]) * {'kb':1000, 'mb':1000000, 'bp':1, None:1}[m[2]]


def arguments():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--beta', required=True, type=Path, help='one .beta or .lbeta file')
    p.add_argument('--cpg', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True, help='output BED or BED.gz')
    p.add_argument('--min_cov', type=int, default=10, help='minimum depth per CpG (10)')
    p.add_argument('--min_cpgs', type=int, default=3, help='minimum usable CpGs per bin per file (3)')
    p.add_argument('--min_cpg_fraction', type=float, default=0.5,
                   help='minimum fraction of reference CpGs reaching min_cov per bin (0.5, inclusive)')
    p.add_argument('--window_size', type=bp, default=1000, help='fixed genomic bin width (1Kb)')
    p.add_argument('--smooth', type=float, default=5, help='Gaussian sigma in bins (5), 0 disables')
    p.add_argument('--k', type=float, default=2., help='multiple of Q50-Q25 above Q50 (2)')
    p.add_argument('--min_len', type=bp, default=10000, help='minimum length (10Kb)')
    p.add_argument('--merge_gap', type=bp, default=10000, help='maximum gap between seeds (10Kb)')
    p.add_argument('--max_missing', type=bp, default=2000, help='longer missing runs interrupt smoothing and merging (2Kb)')
    p.add_argument('--min_callable', type=float, default=.8, help='minimum fraction of bins callable per domain (.8)')
    p.add_argument('--region', help='chrom or chrom:start-end, 1-based inclusive')
    p.add_argument('--force', action='store_true', help='replace existing outputs for this sample')
    a = p.parse_args()
    if min(a.min_cov, a.min_cpgs, a.window_size, a.min_len) < 1:
        p.error('min_cov, min_cpgs, window_size and min_len must be positive')
    if not 0 <= a.min_cpg_fraction <= 1:
        p.error('--min_cpg_fraction must be between 0 and 1')
    if not np.isfinite(a.smooth) or a.smooth < 0 or not (0 < a.k and np.isfinite(a.k) and 0 <= a.min_callable <= 1):
        p.error('invalid smoothing or fraction threshold')
    if a.region:
        match = re.fullmatch(r'([^:]+)(?::(\d+)-(\d+))?', a.region)
        if not match or (match[2] and not 1 <= int(match[2]) <= int(match[3])):
            p.error('invalid region')
        a.chrom, a.left, a.right = match[1], int(match[2] or 1)-1, int(match[3] or 10**13)
    else:
        a.chrom, a.left, a.right = None, 0, 10**13
    return a


def chromosomes(path):
    """Stream the coordinate index, retaining only one chromosome at a time."""
    opener = gzip.open if path.suffix in ('.gz','.bgz') else open
    seen = set()
    chrom = None
    with opener(path, 'rt') as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            c, s, e = line.split()[:3]
            s, e = int(s), int(e)
            if c != chrom:
                if chrom is not None:
                    yield chrom, np.frombuffer(starts, dtype=np.int64), last
                if c in seen:
                    raise ValueError(f'{c} occurs in multiple blocks')
                seen.add(c)
                chrom, starts, last = c, array('q'), 0
            if s < 0 or e <= s or (starts and s <= starts[-1]):
                raise ValueError(f'invalid or unsorted CpG at {c}:{s}')
            starts.append(s)
            last = max(last, e)
    if chrom is not None:
        yield chrom, np.frombuffer(starts, dtype=np.int64), last


def counts(path):
    dtype = {'.beta':'u1', '.lbeta':'<u2'}.get(path.suffix.lower())
    if not dtype or not path.stat().st_size or path.stat().st_size % (2*np.dtype(dtype).itemsize):
        raise ValueError(f'invalid .beta or .lbeta file: {path}')
    return np.memmap(path, dtype=dtype, mode='r').reshape(-1, 2)


def runs(mask):
    edges = np.flatnonzero(np.diff(mask.astype(np.int8), prepend=0, append=0))
    return edges.reshape(-1, 2)


def binned(x, pos, last, a):
    if np.any(x[:,0] > x[:,1]):
        raise ValueError('modified count exceeds total count')
    ok = x[:,1] >= a.min_cov
    idx = pos[ok] // a.window_size
    n = (last+a.window_size-1)//a.window_size
    number = np.bincount(idx, minlength=n)
    sums = np.bincount(idx, weights=x[ok,0] / x[ok,1], minlength=n)
    reference_n = np.bincount(pos // a.window_size, minlength=n)
    fraction = np.divide(number, reference_n, out=np.zeros(n), where=reference_n > 0)
    enough = number >= a.min_cpgs
    rejected = enough & (fraction < a.min_cpg_fraction)
    valid = enough & ~rejected
    raw = np.divide(sums, number, out=np.full(n, np.nan), where=valid)
    return raw, int(ok.sum()), int(rejected.sum())


def grid(valid, a):
    """Pad long holes past kernel reach so no convolution crosses a break."""
    gaps = runs(~valid)
    gaps = gaps[(gaps[:,1]-gaps[:,0])*a.window_size > a.max_missing]
    labels = np.searchsorted(gaps[:,1], np.arange(len(valid)), side='right')
    radius = int(4*a.smooth+.5)
    padding = np.zeros(len(valid)+1, dtype=np.int64)
    padding[gaps[:,1]] = np.maximum(0, radius-(gaps[:,1]-gaps[:,0]))
    at = np.arange(len(valid)) + padding[:-1].cumsum()
    def blur(y):
        if not radius:
            return y
        padded = np.zeros(at[-1]+1)
        padded[at] = y
        return gaussian_filter1d(padded, sigma=a.smooth, mode='constant', cval=0.)[at]
    denom = blur(valid.astype(float))
    def smooth(y):
        numerator = blur(np.where(valid, y, 0.))
        return np.divide(numerator, denom, out=np.full(len(valid), np.nan), where=valid)
    return labels, smooth


def domains(raw, smoothed, labels, last, q50, scale, a):
    score = (smoothed-q50)/scale
    seeds = np.flatnonzero(score >= a.k-1e-12)
    if not len(seeds):
        return
    cuts = np.flatnonzero(((np.diff(seeds)-1)*a.window_size > a.merge_gap) |
                          (np.diff(labels[seeds]) != 0)) + 1
    for l,r in zip(seeds[np.r_[0,cuts]], seeds[np.r_[cuts,len(seeds)]-1]+1):
        start = l*a.window_size
        end = min(r*a.window_size, last)
        if end-start < a.min_len or end <= a.left or start >= a.right:
            continue
        values = raw[l:r]
        m = np.isfinite(values).sum()
        if m/(r-l) < a.min_callable:
            continue
        attributes = (f'mean_beta={np.nanmean(values):.8g};mean_score={np.nanmean(score[l:r]):.8g};'
                      f'max_score={np.nanmax(score[l:r]):.8g};callable_bins={m};'
                      f'callable_fraction={m/(r-l):.8g}')
        yield start, end, attributes


def main(a):
    stem = str(a.out)
    if stem.endswith('.gz'):
        stem = stem[:-3]
    qc, npz = Path(stem+'.qc.tsv'), Path(stem+'.npz')
    paths = [qc, npz, a.out]
    for path in paths:
        if path.resolve() in {a.beta.resolve(), a.cpg.resolve()}:
            raise ValueError('output path conflicts with input')
        if path.exists() and not a.force:
            raise ValueError(f'{path} exists, choose a new --out or specify --force')
    data = counts(a.beta)
    offset = 0
    tracks = {}
    reference = hashlib.sha256()
    for chrom, pos, last in chromosomes(a.cpg):
        reference.update(chrom.encode()+b'\0')
        reference.update(pos.astype('<i8',copy=False).tobytes())
        reference.update(str(last).encode()+b'\0')
        if offset+len(pos) > len(data):
            raise ValueError('CpG BED has more rows than the binary input')
        raw, passed, rejected = binned(data[offset:offset+len(pos)],pos,last,a)
        offset += len(pos)
        labels, smooth = grid(np.isfinite(raw),a)
        tracks[chrom] = (raw, smooth(raw), labels, last, passed, rejected)
    if offset != len(data):
        raise ValueError(f'CpG BED has {offset} records, expected {len(data)}')
    if a.chrom and a.chrom not in tracks:
        raise ValueError('requested chromosome missing from reference')
    genome = np.concatenate([x[1][np.isfinite(x[1])] for x in tracks.values()])
    if not len(genome):
        raise ValueError('no callable bins; check coverage, bin size --min_cpgs and --min_cpg_fraction')
    quantiles = (5,10,25,50,75,90,95)
    q = dict(zip(quantiles,np.percentile(genome,quantiles)))
    scale = q[50]-q[25]
    if scale <= 1e-12:
        raise ValueError(f'Q25 and Q50 coincide near {q[50]:.6g}; score undefined. Inspect coverage or increase smoothing/bin size.')
    threshold = q[50]+a.k*scale
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=a.out.parent) as temp:
        tmp = Path(temp)
        opener = gzip.open if a.out.suffix=='.gz' else open
        digest = hashlib.sha256()
        arrays, stats, ends = {}, [], []
        with opener(tmp/'bed','wt',newline='\n') as bed:
            for i,(chrom,(raw, smoothed, labels, last, passed, rejected)) in enumerate(tracks.items()):
                ends.append([chrom,last])
                arrays[f'x{i}'] = raw
                count = span = 0
                if not a.chrom or a.chrom==chrom:
                    for lo, hi, attr in domains(raw,smoothed,labels,last,q[50],scale,a):
                        line = f'{chrom}\t{lo}\t{hi}\t{attr}\n'
                        bed.write(line)
                        digest.update(line.encode())
                        count += 1
                        span += hi-lo
                stats.append((chrom, passed, len(raw), int(np.isfinite(raw).sum()), count, span, rejected))
        summary = ('ALL', *[sum(row[j] for row in stats) for j in range(1,7)])
        with (tmp/'qc').open('w') as f:
            print('sample','chrom','cpgs_passing_depth','grid_bins','callable_bins','domains','span_bp',
                  *[f'genome_q{p}' for p in quantiles],'k','threshold',
                  'bins_failed_fraction_only','min_cov','min_cpgs','min_cpg_fraction','min_callable',sep='\t',file=f)
            for row in [summary]+stats:
                print(a.beta.name,*row[:6],*[f'{q[p]:.10g}' for p in quantiles],a.k,f'{threshold:.10g}',
                      row[6],a.min_cov,a.min_cpgs,a.min_cpg_fraction,a.min_callable,sep='\t',file=f)
        settings = {k:v for k,v in vars(a).items() if k not in ('beta','cpg','out','force','chrom','left','right')}
        # Preserve the NPZ schema expected by compare_domains9.py.
        meta = dict(format='beta_domains9.1',caller_version=10,sample=a.beta.name,settings=settings,
                    reference=reference.hexdigest(),ends=ends,bed_sha256=digest.hexdigest(),
                    q25=q[25],q50=q[50],threshold=threshold)
        np.savez_compressed(tmp/'bins.npz',meta=json.dumps(meta),**arrays)
        for src,dst in zip(('qc','bins.npz','bed'),paths):
            (tmp/src).replace(dst)
    print(f'{a.beta.name}: {len(genome):,} bins, Q25={q[25]:.6f}, Q50={q[50]:.6f}, '
          f'T={threshold:.6f}, {summary[4]:,} domains, {summary[5]:,} bp')


if __name__ == '__main__':
    try:
        main(arguments())
    except (OSError,ValueError) as error:
        raise SystemExit(f'Error: {error}')
