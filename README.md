# Chronic heat and the red flour beetle transcriptome: an independent RNA-seq re-analysis

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Abhishek-Kumar-Bio/tribolium-heat-rnaseq/blob/main/notebooks/tribolium_heat_rnaseq.ipynb)

A reproducible, Colab-runnable RNA-seq differential-expression pipeline (**fastp → Salmon → tximport → DESeq2**) applied to public data from *Tribolium castaneum* reared at 33 °C (control) or 37 °C (hot). The results are checked against the published answer key.

> **What this is, and what it is not.** This re-analyses a published dataset (GEO [GSE133570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133570); Koch & Guillaume 2020, *PLOS Genetics*) with a different toolchain and a random subset of 8 + 8 beetles. Its aim is to show that the pipeline works end to end and that the published signals replicate. It does **not** claim new biology.

---

## Data

| | |
|---|---|
| Organism | *Tribolium castaneum*, Cro1 strain, adult females (11 weeks), whole body, one beetle per library |
| Treatments | Control 33 °C / 70 % RH vs Hot 37 °C / 70 % RH, from the egg stage onwards (chronic, not acute) |
| Sequencing | Illumina NextSeq 500, single-end 75 bp |
| Used here | **8 control + 8 hot beetles**, drawn at random (seed 42) from about 45 per condition; each randomly subsampled to 5 M reads |
| Reference | NCBI RefSeq transcripts of the icTriCast1.1 assembly (GCF_031307605.1) |

## Pipeline

```
GEO/ENA metadata ─► seeded random pick of 8 + 8 beetles ─► download (md5-verified, retry + fallback)
      ─► random 5 M-read subsample (seqtk) ─► fastp (adapters, quality, poly-X)
      ─► Salmon index + quant (library type auto-detected) ─► tximport (gene level)
      ─► DESeq2 (~ condition, Wald test, BH-FDR; apeglm shrinkage for ranking)
      ─► checks against the published results ─► figures + summary
```

Everything runs in one Google Colab notebook: [`notebooks/tribolium_heat_rnaseq.ipynb`](notebooks/tribolium_heat_rnaseq.ipynb). Tool versions: fastp 1.4.0, Salmon 2.12.0, seqtk 1.5, R 4.5.3, DESeq2 1.50.2, tximport 1.38.2, apeglm 1.32.0.

## Results

### 1. Quality control passed for all 16 beetles
* After trimming: median **4.61 M reads** per beetle, 91–94 % of reads kept, Q30 above 91 %.
* Salmon mapping rate: median **76.5 %** (range 71.5–78.2 %), with no outlier beetle.
* Library type detected by Salmon: **SR** (stranded; each read comes from the reverse strand of its transcript).

![Per-beetle QC](figures/qc.png)

### 2. 100 genes differ at FDR < 0.05 (72 up, 28 down in Hot)
Out of 9,420 genes tested. The paper, with about 45 beetles per group and three times the depth, found 2,849. A smaller number is the expected effect of statistical power, not a failure: a gene that is "not significant" here has **not** been shown to be unchanged.

![Volcano plot](figures/volcano.png)

### 3. The positive control works
Two small heat-shock-protein genes are among the top hits:

| Gene | log2FC | padj |
|---|---|---|
| *l(2)efl*, protein lethal(2)essential for life (LOC663240) | +1.45 | 1e-4 |
| *Hsp23* (LOC662134) | +1.35 | 0.003 |
| *Hsp68a* / *Hsp68b* (named in the paper) | +1.20 / +1.20 | 0.31 / 0.20 |

Hsp68a and Hsp68b move the same way as in the paper, by about 2.3-fold, but don't pass FDR with n = 8.

### 4. The published family-level signals replicate in direction

| Gene family | Genes | Median log2FC | Paper | Replicated? |
|---|---|---|---|---|
| Heat shock proteins | 27 | +0.16 | up | yes |
| Chitin-related | 19 | +0.54 | up | yes |
| DNA replication | 31 | −0.14 | down | yes |

Each family's Wald statistics were compared with those of all other genes (Mann–Whitney U): *p* = 3.2e-6, 9.2e-5 and 7.3e-6. Genes in a family are co-regulated, so these *p*-values are descriptive, not independent tests.

![Gene families](figures/gene_families.png)

### 5. A prediction that was not supported: antioxidant transcripts don't respond
Before looking at the results, I predicted that chronic heat would raise superoxide dismutase, catalase and peroxiredoxin transcripts. This followed from my M.Sc. work on SOD and catalase activity in another beetle, *Zygogramma bicolorata*. **No antioxidant family shifted:**
* SOD: median log2FC +0.12, *p* = 0.27;
* peroxiredoxin: −0.11, *p* = 0.22;
* GST: −0.02, *p* = 0.85;
* glutathione peroxidase: −0.05, *p* = 0.99;
* catalase: one gene, +0.15.

This doesn't contradict enzyme-activity data: mRNA abundance is not enzyme activity, and this is a different species under a constant rather than a fluctuating regime. Still, it is a clean negative result for the transcript-level version of the hypothesis.

![Antioxidant genes](figures/antioxidants.png)

### 6. An observation worth following up (not tested here)
Among the top hits, *eiger* (the fly TNF ligand; padj 5e-5) and *puckered* (the JNK-pathway phosphatase, itself a JNK target; padj 0.003) both rise in Hot. That is suggestive of JNK stress-signalling activity under chronic heat. Two genes are a hypothesis, not a pathway result.

### 7. Sample structure
* PC1 (30.6 % of variance) partly separates the two conditions, with overlap; one control beetle sits among the hot ones.

![PCA](figures/pca.png)

* The GEO sample titles (for example `245-3CT`, `245-4CT`) appear to encode a family ID before the hyphen. Five same-family pairs ended up in the same condition. Their expression distance was not clearly smaller than that of unrelated beetles (median 50.2 vs 54.5; one-sided Mann–Whitney *p* = 0.11), but one sibling pair was the second-most-similar of all 56 within-condition pairs.

## Limitations, stated plainly
1. **Low power.** 8 vs 8 beetles and 5 M reads each. A non-significant gene is not evidence of no change.
2. **Family not modelled.** The random draw ignored family, and siblings share genes and rearing. A better design takes one beetle per family, or blocks on family (two families have beetles in both conditions).
3. **No batch check.** ENA's FASTQ headers for this study carry no flow-cell IDs, so sequencing batch could not be identified.
4. **Gene families by name.** Families were assigned by matching RefSeq product names, not by a curated GO/KEGG annotation, so some members may be missed or wrongly included.
5. **No gene-level comparison with the paper.** The paper's per-gene results use older Ensembl Tcas3.30 IDs and aren't provided as a full list, so agreement was checked at family level only.
6. **No decoy-aware index.** A Salmon index with the genome as a decoy would reduce spurious mappings.

## Reproduce
1. Open `notebooks/tribolium_heat_rnaseq.ipynb` in Google Colab and choose **Runtime → Run all**. It takes about 1.5–2.5 h depending on ENA's download speed; each step is cached, so it is safe to rerun after a disconnect.
   *Note:* The results here came from the first run. The notebook in this repo adds two fixes made afterwards: download retries over https/http/ftp, and family summaries and plots on unshrunk fold changes. The DESeq2 model is unchanged; `scripts/make_figures.py` redraws the figures from the saved tables.
2. The final figures in this repository were redrawn from the saved tables with `python scripts/make_figures.py`. That needs only pandas, numpy and matplotlib, and takes seconds.

## Repository layout
```
notebooks/   tribolium_heat_rnaseq.ipynb   the whole pipeline (Colab)
scripts/     deseq2.R                      the R step the notebook writes and runs
             make_figures.py               redraws the volcano and gene-family figures from results/tables
results/     summary.md                    key numbers
             tables/                       QC, DESeq2 results (all genes and FDR < 0.05), family checks, PCA,
                                           normalized counts, the 16 samples
             fastp/                        per-beetle fastp JSON reports
             R_sessionInfo.txt             exact R package versions
figures/     qc.png, pca.png, volcano.png, gene_families.png, antioxidants.png
docs/        LEARNING_LOG.md               what each step does and why, and questions I prepared for
```

## References
* Koch EL, Guillaume F (2020). Additive and mostly adaptive plastic responses of gene expression to multiple stress in *Tribolium castaneum*. *PLoS Genet* 16(5): e1008768. PMID 32379753.
* Chen S et al. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34: i884. PMID 30423086.
* Patro R et al. (2017). Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods* 14: 417. PMID 28263959.
* Soneson C, Love MI, Robinson MD (2015). Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Res* 4: 1521. PMID 26925227.
* Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 15: 550. PMID 25516281.
* Zhu A, Ibrahim JG, Love MI (2019). Heavy-tailed prior distributions for sequence count data. *Bioinformatics* 35: 2084. PMID 30395178.

Data: NCBI GEO GSE133570 and ENA, used under their open-access terms. The original authors bear no responsibility for this re-analysis.

## Author
Abhishek Kumar Mandal, M.Sc. Zoology (Entomology), Banaras Hindu University · [LinkedIn](https://www.linkedin.com/in/abhishek-kumar-mandal-6750a0315) · [GitHub](https://github.com/Abhishek-Kumar-Bio)

Built with AI assistance (Claude). I ran the pipeline in Colab; `docs/LEARNING_LOG.md` records what each step does and why.

License: MIT.
