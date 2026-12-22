# Summary: GSE133570, Hot (37 °C) vs Control (33 °C), adult female *T. castaneum*

- Beetles: 8 control + 8 hot, chosen at random (seed 42) from about 45 per condition
- Reads per beetle after random subsampling and fastp: median 4.61 M
- Salmon mapping rate: median 76.5 % (range 71.5–78.2 %); library type detected: SR
- Genes tested: 9,420
- DE at FDR < 0.05: **100** (72 up, 28 down; 72 % up)
- Paper (about 45 per group, STAR + featureCounts + edgeR): 2,849 (1,594 up, 1,255 down; 56 % up)

## Gene-family checks (unshrunk log2 fold change)

Mann–Whitney *p* compares each family's Wald statistics with those of all other genes. Family members are co-regulated, so treat the *p*-values as descriptive.

| Family | Genes | Up | Median log2FC | Genes at FDR < 0.05 | Mann–Whitney p | Paper direction / replicated? |
|---|---|---|---|---|---|---|
| Heat shock proteins | 27 | 23 | +0.16 | 2 | 3.2e-06 | up / yes |
| Chitin-related | 19 | 16 | +0.54 | 0 | 9.2e-05 | up / yes |
| DNA replication | 31 | 4 | −0.14 | 0 | 7.3e-06 | down / yes |
| Superoxide dismutase | 5 | 4 | +0.12 | 0 | 0.27 | – |
| Catalase | 1 | 1 | +0.15 | 0 | – | – |
| Peroxiredoxin | 6 | 2 | −0.11 | 0 | 0.22 | – |
| Glutathione S-transferase | 20 | 8 | −0.02 | 0 | 0.85 | – |
| Glutathione peroxidase | 3 | 1 | −0.05 | 0 | 0.99 | – |

The first notebook run reported these medians from the apeglm-shrunk fold changes (all within ±0.03). With n = 8, shrinkage pulls most genes almost to zero, so the medians above use the unshrunk estimates instead. The tables in `tables/` hold both.

## Top 15 DE genes (log2FC apeglm-shrunk, for ranking)

| Gene | Product | log2FC (shrunk) | padj |
|---|---|---|---|
| LOC661206 | uncharacterized LOC661206 | +1.38 | 4.8e-05 |
| egr | eiger | +0.85 | 4.8e-05 |
| LOC663240 | protein lethal(2)essential for life | +1.34 | 0.00011 |
| LOC103314978 | XK-related protein 6 | +2.18 | 0.00022 |
| LOC663846 | myosin light chain alkali | +1.60 | 0.0017 |
| LOC100142521 | E3 ubiquitin-protein ligase UHRF2 | +1.25 | 0.0017 |
| SREBP | Sterol regulatory element binding protein | +0.41 | 0.0022 |
| LOC655536 | oxidative stress-induced growth inhibitor 2-like | +0.59 | 0.0024 |
| Pmp2-b | peritrophic matrix protein 2-B | +1.50 | 0.0029 |
| puc | puckered | +0.63 | 0.003 |
| LOC100141899 | protein takeout | +0.93 | 0.003 |
| LOC656826 | phospholipase A1-like | −1.17 | 0.003 |
| LOC657462 | cytochrome P450 6BK3 | +0.62 | 0.0032 |
| LOC103312546 | uncharacterized LOC103312546 | −1.02 | 0.0035 |
| LOC103314285 | hypothetical protein | −0.45 | 0.0035 |

## Sample structure
- PCA (VST, top 500 variable genes): PC1 explains 30.6 % of variance and partly separates the conditions (Mann–Whitney on PC1 scores, *p* = 0.015).
- Batch: ENA FASTQ headers carry no flow-cell IDs, so all samples are `unknown` and no batch model was fitted.
- Family: the GEO titles appear to encode a family ID. In 5 same-family pairs within a condition, median distance was 50.2 vs 54.5 for unrelated pairs (top 500 genes, log2 normalized counts; one-sided Mann–Whitney *p* = 0.11).

## Tool versions
- fastp 1.4.0
- Salmon 2.12.0
- seqtk 1.5-r133
- R 4.5.3, DESeq2 1.50.2, tximport 1.38.2, apeglm 1.32.0
