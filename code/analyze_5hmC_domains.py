#!/usr/bin/env python3
"""Compare one pooled BED against independently called replicate BEDs.

python3 compare_domains9.py --pool Beta.5hmC.domains.bed \
    --replicates Beta-*.5hmC.domains.bed --out Beta.comparison

Inputs are BED3+ or BED.gz. Files, not intervals, are voters. Repeated
intervals within a file count once. The pool never votes. Each position
needs floor(n/2)+1 donor votes by default. --percent X instead requires
at least ceil(n*X/100), so 50 includes ties. --votes N sets an exact minimum.
Adjacent qualifying spans are joined even if the supporting donors change.
No gaps are bridged. After voting and joining contiguous qualifying spans,
keep consensus regions of at least 10 kb by default. Use --min_len 1 to
retain every qualifying span, including short fragments.
The denominator is all supplied individuals, even if a sample has no calls.
A merged gap in an input domain is part of its span. No call at a site means
no vote, whether due to missing data or below-threshold signal.

Outputs in --out:
 consensus.bed          BED4 consensus intervals with vote and pool support
 votes.bedgraph         number of supporting donors, positive runs only
 pairwise.tsv           all span comparisons, including pool and consensus
 pooled_support.tsv     per pooled interval, fraction covered by each donor,
                        consensus and distribution of votes by covered bp
 support.tsv            exact and cumulative vote histogram within the pool
                        before the consensus length filter
 samples.tsv            domain counts and sizes
 settings.json          inputs, voting rule and output settings

With v9 .npz companions (NumPy required), also produces:
 signal.tsv             per pool and consensus domain, one row per input.
                        Mean raw 5hmC fraction over that sample's callable bins
                        and separately over bins callable in ALL inputs.
                        Use the latter to compare the same positions by age.
 pairwise_callable.tsv  Jaccard and overlap restricted to bins callable in
                        both compared inputs (individuals and pool only).

All means are unweighted across bins. No extra mean track is generated.
Pooled fractions are used as supplied. The scripts do not divide them by n.
If no companions exist, BED-only comparison runs with Python 3.9+ alone.
--bed_only explicitly ignores companions. All coordinates are 0-based
half-open. NA indicates an undefined fraction. Use distinct input names.
"""
import argparse
from collections import defaultdict
from contextlib import ExitStack
from fractions import Fraction
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import statistics
from tempfile import TemporaryDirectory


def arguments():
    p = argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--pool', '--pooled', required=True, type=Path)
    p.add_argument('--replicates', '--reps', required=True, nargs='+', type=Path)
    p.add_argument('--out', required=True, type=Path, help='output directory')
    g = p.add_mutually_exclusive_group()
    g.add_argument('--percent',type=Fraction,help='minimum percent of donors, 0 < X <= 100')
    g.add_argument('--votes',type=int,help='minimum number of donors')
    p.add_argument('--min_len',default='10Kb',help='minimum length after voting (default %(default)s, accepts bp, Kb or Mb)')
    p.add_argument('--bed_only',action='store_true')
    p.add_argument('--force',action='store_true')
    a = p.parse_args()
    n = len(a.replicates)
    if a.percent is not None and not 0 < a.percent <= 100:
        p.error('--percent must be in (0,100]')
    if a.votes is not None and not 1 <= a.votes <= n:
        p.error('--votes must be between 1 and the number of individuals')
    a.required = math.ceil(n*a.percent/100) if a.percent is not None else (a.votes or n//2+1)
    m = re.fullmatch(r'(\d+)(kb|mb|bp)?',a.min_len.lower())
    if not m or int(m[1])<1:
        p.error('invalid minimum consensus length')
    a.min_len = int(m[1])*{None:1,'bp':1,'kb':1000,'mb':1000000}[m[2]]
    return a


def stem(p):
    return p.with_suffix('') if p.suffix=='.gz' else p


def read_bed(path):
    regions = defaultdict(list)
    digest = hashlib.sha256()
    with (gzip.open if path.suffix=='.gz' else open)(path,'rb') as f:
        for i, line in enumerate(f,1):
            digest.update(line)
            s = line.decode().strip()
            if not s or s.startswith(('#','track ','browser ')):
                continue
            try:
                chrom, left, right = s.split()[:3]
                lo, hi = int(left), int(right)
                if not 0 <= lo < hi:
                    raise ValueError()
            except ValueError:
                raise ValueError(f'{path} line {i}: expected BED3+ with start < end')
            regions[chrom].append((lo,hi))
    for c, rows in regions.items():
        out = []
        for lo,hi in sorted(rows):
            if out and lo < out[-1][1]:
                out[-1] = (out[-1][0], max(hi,out[-1][1]))
            else:
                out.append((lo,hi))
        regions[c] = out
    return dict(regions),digest.hexdigest()


def frac(x,y):
    return f'{x/y:.9g}' if y else 'NA'


def write(f,*fields):
    print(*fields,sep='\t',file=f)


def distribution(lengths):
    if not lengths:
        return 0,0,'NA','NA','NA','NA','NA'
    return (len(lengths),sum(lengths),min(lengths),statistics.median(lengths),
            max(lengths), f'{statistics.mean(lengths):.9g}',
            f'{statistics.stdev(lengths):.9g}' if len(lengths)>1 else 'NA')


def overlap(first,second):
    """Intersection bp per interval of first, for two sorted, disjoint tracks."""
    j = 0
    for lo,hi in first:
        while j<len(second) and second[j][1]<=lo:
            j += 1
        t = j
        value = 0
        while t<len(second) and second[t][0]<hi:
            x,y = second[t][:2]
            value += min(hi,y)-max(lo,x)
            t += 1
        yield value


def vote_runs(chrom, donors):
    events = defaultdict(int)
    for d in donors:
        for lo,hi in d.get(chrom,[]):
            events[lo]+=1
            events[hi]-=1
    depth = last = 0
    for point,change in sorted(events.items()):
        if not change:
            continue
        if depth:
            yield last,point,depth
        depth += change
        last = point


def consensus(runs, required, min_len):
    spans = []
    for lo,hi,v in runs:
        if v<required:
            continue
        if spans and spans[-1][1]==lo:
            rec = spans[-1]
            rec[1] = hi
            rec[2] = min(rec[2],v)
            rec[3] += (hi-lo)*v
        else:
            spans.append([lo,hi,v,(hi-lo)*v])
    return [x for x in spans if x[1]-x[0]>=min_len]


def vote_counts(pooled, runs, n):
    j = 0
    for lo,hi in pooled:
        bins = [0]*(n+1)
        while j<len(runs) and runs[j][1]<=lo:
            j+=1
        t = j
        while t<len(runs) and runs[t][0]<hi:
            x,y,v = runs[t]
            bins[v] += min(hi,y)-max(lo,x)
            t+=1
        bins[0] = hi-lo-sum(bins)
        yield bins


PAIR = ('sample1','sample2','bp1','bp2','intersection_bp','union_bp','jaccard',
        'fraction_of_1_in_2','fraction_of_2_in_1')


def pair_row(s,t,a,b,both):
    union = a+b-both
    return s,t,a,b,both,union,frac(both,union),frac(both,a),frac(both,b)


def compare(a,tmp,names,tracks,chroms):
    pool,*donors = tracks
    n = len(donors)
    hist = [0]*(n+1)
    voted = {}
    with (tmp/'votes.bedgraph').open('w') as bg, (tmp/'consensus.bed').open('w') as bed, \
         (tmp/'pooled_support.tsv').open('w') as detail:
        write(detail,'chrom','start','end','fraction_in_consensus',
              *['fraction_in_'+s for s in names[1:]], *[f'bp_{k}_votes' for k in range(n+1)])
        for c in chroms:
            runs = list(vote_runs(c,donors))
            for r in runs:
                write(bg,c,*r)
            calls = consensus(runs,a.required,a.min_len)
            voted[c] = [(lo,hi) for lo,hi,_,_ in calls]
            p = pool.get(c,[])
            for (lo,hi,v,mass), amount in zip(calls,overlap(voted[c],p)):
                write(bed,c,lo,hi,f'min_votes={v};n={n};mean_votes={frac(mass,hi-lo)};pool_fraction={frac(amount,hi-lo)}')
            parts = [overlap(p,d.get(c,[])) for d in [voted]+donors]
            for (lo,hi),counts,covers in zip(p,vote_counts(p,runs,n),zip(*parts)):
                write(detail,c,lo,hi,*[frac(x,hi-lo) for x in covers],*counts)
                for k,b in enumerate(counts):
                    hist[k]+=b
    with (tmp/'support.tsv').open('w') as f:
        write(f,'k','n','bp_exactly_k','fraction_exactly_k','bp_at_least_k','fraction_at_least_k')
        total = sum(hist)
        for k,b in enumerate(hist):
            write(f,k,n,b,frac(b,total),sum(hist[k:]),frac(sum(hist[k:]),total))
    all_names = names+['consensus']
    all_tracks = tracks+[voted]
    sizes = []
    with (tmp/'samples.tsv').open('w') as f:
        write(f,'sample','role','domains','span_bp','min_bp','median_bp','max_bp','mean_bp','sd_bp')
        for s,role,t in zip(all_names,['pool']+['individual']*n+['consensus'],all_tracks):
            stats = distribution([y-x for rows in t.values() for x,y in rows])
            write(f,s,role,*stats)
            sizes.append(stats[1])
    with (tmp/'pairwise.tsv').open('w') as f:
        write(f,*PAIR)
        for i,j in itertools.combinations(range(len(all_names)),2):
            both = sum(sum(overlap(x,all_tracks[j].get(c,[]))) for c,x in all_tracks[i].items())
            write(f,*pair_row(all_names[i],all_names[j],sizes[i],sizes[j],both))
    return voted


def signal(tmp,names,tracks,voted,companions,hashes):
    import numpy as np
    totals = {pair:[0]*4 for pair in itertools.combinations(range(len(names)),2)}
    with ExitStack() as stack, (tmp/'signal.tsv').open('w') as f:
        archives = [stack.enter_context(np.load(p,allow_pickle=False)) for p in companions]
        meta = [json.loads(str(z['meta'].item())) for z in archives]
        ref = meta[0]
        for p,m,h in zip(companions,meta,hashes):
            if m['format']!='beta_domains9.1' or m['bed_sha256']!=h:
                raise ValueError(f'{p} is incompatible or does not match the BED')
            if any(m[key]!=ref[key] for key in ('settings','reference','ends')):
                raise ValueError(f'{p} has a different CpG reference or caller settings')
        w = ref['settings']['window_size']
        write(f,'set','chrom','start','end','sample','role','total_bins',
              'callable_bins','mean_beta','common_bins','common_mean_beta')
        for index,(c,last) in enumerate(ref['ends']):
            raw = np.stack([z[f'x{index}'] for z in archives])
            valid = np.isfinite(raw)
            common = valid.all(axis=0)
            called = np.zeros_like(valid)
            for i,t in enumerate(tracks):
                for l,r in t.get(c,[]):
                    called[i,l//w:(r+w-1)//w] = True
            for (i,j),sums in totals.items():
                mask = valid[i] & valid[j]
                x,y = mask & called[i],mask & called[j]
                for k,b in enumerate((x,y,x&y,mask)):
                    sums[k]+=int(b.sum())*w - (len(b)*w-last)*int(b[-1])
            for kind,regions in [('pool',tracks[0]),('consensus',voted)]:
                for l,r in regions.get(c,[]):
                    a,b = l//w,(r+w-1)//w
                    shared = common[a:b]
                    ns = int(shared.sum())
                    for i,s in enumerate(names):
                        v = raw[i,a:b]
                        ok = valid[i,a:b]
                        n = int(ok.sum())
                        write(f,kind,c,l,r,s,'individual' if i else 'pool',b-a,n,
                              frac(v[ok].sum(),n),ns,frac(v[shared].sum(),ns))
    with (tmp/'pairwise_callable.tsv').open('w') as f:
        write(f,*PAIR,'jointly_callable_bp')
        for (i,j),(a,b,inter,usable) in totals.items():
            write(f,*pair_row(names[i],names[j],a,b,inter),usable)


def main(a):
    paths = [a.pool]+a.replicates
    names = [stem(p).name.removesuffix('.bed').removesuffix('.domains') for p in paths]
    ids = {(p.stat().st_dev,p.stat().st_ino) for p in paths}
    if len(ids)!=len(paths) or len(set(names+['consensus']))!=len(paths)+1:
        raise ValueError('pool and individuals must be distinct files with unique sample names; consensus is reserved')
    companions = [Path(str(stem(p))+'.npz') for p in paths]
    available = [p.is_file() for p in companions]
    if not a.bed_only and any(available) and not all(available):
        raise ValueError('incomplete v9 .npz set; supply the missing files or choose --bed_only')
    use_signal = not a.bed_only and all(available)
    a.out.mkdir(parents=True,exist_ok=True)
    base = ['votes.bedgraph','consensus.bed','support.tsv','pooled_support.tsv',
            'samples.tsv','pairwise.tsv','settings.json']
    extra = ['signal.tsv','pairwise_callable.tsv']
    for t in base+extra:
        p = a.out/t
        if p.resolve() in {x.resolve() for x in paths+companions}:
            raise ValueError(f'output conflicts with input: {p}')
        if p.exists() and (not a.force or (t in extra and not use_signal)):
            raise ValueError(f'output exists: {p}; use a fresh directory or --force with the same output mode')
    data = [read_bed(p) for p in paths]
    tracks = [t for t,h in data]
    hashes = [h for t,h in data]
    chroms = list(dict.fromkeys(c for t in tracks for c in t))
    with TemporaryDirectory(dir=a.out) as d:
        tmp = Path(d)
        voted = compare(a,tmp,names,tracks,chroms)
        if use_signal:
            signal(tmp,names,tracks,voted,companions,hashes)
        (tmp/'settings.json').write_text(json.dumps(dict(version=9,signal=use_signal,**vars(a)),default=str,indent=2)+'\n')
        for t in base+(extra if use_signal else []):
            (tmp/t).replace(a.out/t)
    print(f'{a.required}/{len(a.replicates)} donors required; {sum(map(len,voted.values())):,} consensus domains; '
          f'{"v9 signal included" if use_signal else "BED only"}')


if __name__=='__main__':
    try:
        main(arguments())
    except (OSError,ValueError,ImportError,KeyError) as e:
        raise SystemExit(f'Error: {e}')
