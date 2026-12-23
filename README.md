# Atlas of cell type-specific 5-hydroxymethylcytosine in the normal human pancreas

**Authors**  
Noa Erlitzki, Agnes Klochendler, Judith Magenheim, Yotam Rosenmann, Zeina Drawshy, Jonathan Rosenski, Netanel Loyfer, Jared B. Parker, Zohar Shipony, Eti Meiri, Nika Iremadze, Cameron N. Cloud, Sol Moe Lee, Josephine R. Giles, A. M. James Shapiro, Wanding Zhou, Benjamin Glaser, Rahul M. Kohli, Yuval Dor and Tommy Kaplan

**Correspondence**  
[Rahul M. Kohli](mailto:rkohli@pennmedicine.upenn.edu) · [Yuval Dor](mailto:yuvald@ekmd.huji.ac.il) · [Tommy Kaplan](mailto:tommy@cs.huji.ac.il)

[NCBI GEO · GSE355485](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355485) · [UCSC Genome Browser · hg38](https://genome-euro.ucsc.edu/s/tomkap/5hmC_Panc)

This repository accompanies our study of 5-hydroxymethylcytosine (5hmC) in human pancreatic alpha, beta, delta, duct and acinar cells. We combined ACE-seq measurements of 5hmC with EM-seq measurements of total modified cytosine (modC) to infer 5-methylcytosine (5mC) at individual CpGs. We examined how these modifications relate to gene expression, cell identity and donor age, and mapped extended domains of 5hmC across the genome.

Browse the 5hmC, 5mC and modC tracks and extended 5hmC domains in the [UCSC session](https://genome-euro.ucsc.edu/s/tomkap/5hmC_Panc). The processed sequencing data are associated with [GEO accession GSE355485](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355485).

## Data

| Workbook | Size | Contents |
| --- | ---: | --- |
| [Panc-5hmC-scRNA4.xlsx](data/Panc-5hmC-scRNA4.xlsx) | 31 MB | Gene-level cytosine modification and expression data by cell type |
| [Panc-5hmC-scRNA4.replicates.age-sorted.xlsx](data/Panc-5hmC-scRNA4.replicates.age-sorted.xlsx) | 113 MB | Individual biological replicates ordered by donor age |

The age analysis (Fig. 5) includes two additional beta cell samples, Beta-41 and Beta-43, from donors aged 13 and 42 years, respectively. These samples were used only for the age analysis.

The [data directory](data/) also contains the reference gene intervals in [genes.bed](data/genes.bed) and separate BED files for [alpha cells](data/genes.Alpha.bed), [beta cells](data/genes.Beta.bed), [delta cells](data/genes.Delta.bed), [acinar cells](data/genes.Acinar.bed), [duct cells](data/genes.Duct.bed) and [blood T cells](data/genes.Blood-T.bed).

## Analysis code

### MATLAB

The MATLAB scripts analyze the workbooks and generate plots for the manuscript. The expression models use generalized additive models to predict gene expression from cytosine modification levels in promoters, gene bodies and flanking regions.

| Script | Purpose |
| --- | --- |
| [analyze_panc_5hmC_table.m](code/analyze_panc_5hmC_table.m) | Analyze the pancreatic 5hmC tables and generate plots |
| [haystacks.m](code/haystacks.m) | MATLAB plotting helper |
| [panc_5hmC_txn_model.m](code/panc_5hmC_txn_model.m) | Fit and evaluate gene expression models |
| [panc_5hmC_txn_model_chrom-fold-CV.m](code/panc_5hmC_txn_model_chrom-fold-CV.m) | Evaluate prediction on held-out chromosomes |
| [panc_5hmC_txn_model_Conf_Interval.m](code/panc_5hmC_txn_model_Conf_Interval.m) | Estimate confidence intervals for model performance |
| [panc_5hmC_txn_model_LOOCV.m](code/panc_5hmC_txn_model_LOOCV.m) | Evaluate models by leave-one-out cross-validation |

### Metagene profiles and 5hmC domains

| Script | Purpose |
| --- | --- |
| [deepTools.sh](code/deepTools.sh) | Generate metagene profiles using deepTools |
| [find_5hmC_domains.py](code/find_5hmC_domains.py) | Identify extended 5hmC domains in individual or pooled samples |
| [analyze_5hmC_domains.py](code/analyze_5hmC_domains.py) | Compare 5hmC domains across samples |

The domain analysis uses genome-wide 5hmC profiles. The caller averages 5hmC levels in genomic bins, smooths the profiles and identifies regions of elevated 5hmC relative to each sample’s genome-wide distribution. The Excel workbooks contain gene-level summaries and are insufficient on their own to call domains.

<!-- Add example commands, software versions and figure-specific instructions here. -->

## Citation

Erlitzki N. et al. *Atlas of cell type-specific 5-hydroxymethylcytosine in the normal human pancreas*.

<!-- Add journal, year and DOI when available. -->
