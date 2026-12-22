# Learning log: RNA-seq differential expression, step by step

What each step does, why it is there, what went wrong, and answers to common questions about the choices made.

## The question
Female red flour beetles reared their whole life at 37 °C instead of 33 °C: which genes change expression, and do the published signals (heat-shock proteins up, chitin genes up, DNA-replication genes down) replicate with a different toolchain and a small random subset?

## Step by step

### 1. Metadata: which beetle is which
* GEO holds the sample descriptions; each GSM sample links to an SRA experiment (SRX).
* The condition (CT, D, H, HD) is read from GEO's own text, never inferred from the order of the samples.
* ENA, the European mirror of SRA, gives each run's FASTQ URL, read count and md5 checksum.

### 2. Random selection (seed 42)
* 8 beetles per condition, drawn at random from about 45. Random, so I can't be accused of cherry-picking; seeded, so anyone gets the same 16.
* **What I'd change:** the GEO titles (`245-3CT`) seem to encode family. A better draw takes one beetle per family, or keeps families and models them.

### 3. Download, verify, subsample
* **md5 check:** a corrupted download changes the checksum, so a damaged file never enters the analysis. This actually happened: "md5 mismatch … re-downloading".
* **Random subsample** to 5 M reads with `seqtk sample -s42`. Not the first 5 M reads: a FASTQ is in flow-cell tile order, and tile quality varies.
* **What went wrong:** EBI's server dropped connections (wget exit 4, curl 18 "transfer closed", curl 9). The fix was retries with back-off, falling back from https to http to ftp and from wget to curl, and reporting failed samples instead of crashing.

### 4. fastp
* Removes adapters, trims low-quality 3′ ends (`--cut_right`), removes poly-A/poly-X tails, and drops reads under 30 bp.
* QC: 91–94 % of reads kept, Q30 above 91 %.
* **Lesson from testing:** fastp can stop early on a malformed FASTQ and still exit with "success". The notebook therefore checks that the reads fastp read match the reads expected.

### 5. Salmon
* **Index:** a k-mer (k = 31) index of all RefSeq transcripts.
* **Quant:** Salmon finds which transcripts each read is compatible with (selective alignment) and uses an EM algorithm to share multi-mapping reads between isoforms. It works without a full genome alignment, so it is fast enough for Colab.
* `-l A` auto-detected the library type as **SR**: stranded, with each read coming from the reverse strand of its transcript.
* Mapping rate 71.5–78.2 %. Unmapped reads are likely rRNA, unannotated genes or contaminants.

### 6. tximport
* Sums transcript estimates to gene level, using `tx2gene` built from the RefSeq FASTA headers.
* Passes the average transcript length to DESeq2 as an offset, so a change in which isoform is used is not mistaken for a change in expression.

### 7. DESeq2
* **Model:** counts ~ negative binomial, `design = ~ condition`.
* **Why negative binomial:** counts are discrete and over-dispersed (variance greater than the mean). Biological replicates vary more than a Poisson distribution allows.
* **Dispersion:** estimated per gene, then shrunk towards a trend shared across all genes. This is what makes n = 8 workable.
* **Size factors:** median-of-ratios, which corrects for library size and composition.
* **Test:** Wald test of the condition coefficient, with Benjamini–Hochberg FDR across 9,420 genes.
* **Filter:** genes with at least 10 reads in at least 8 samples. Removing near-empty genes reduces the multiple-testing burden.
* **apeglm shrinkage:** stabilises fold changes of noisy genes, which is useful for ranking. **Lesson:** with n = 8 it pulled Hsp68 from +1.2 to +0.03, so family-level summaries and the volcano use the *unshrunk* estimate. DESeq2's Wald test is based on that unshrunk estimate.

### 8. Checks against the paper
* Hsps (positive control) up, chitin genes up, DNA-replication genes down: all three replicate in direction.
* 100 DE genes vs the paper's 2,849: this is expected from power (8 vs about 45 beetles per group, 5 M vs about 15 M reads).
* My antioxidant prediction (SOD, catalase, peroxiredoxin up) was **not** supported. I wrote it down before running the analysis, so it counts as a real test.

## Common questions about this analysis
1. **Why Salmon and not STAR + featureCounts?** It is fast, needs little memory and handles multi-mapping reads between isoforms well. I'd use STAR when I need genome coordinates, splice junctions, novel transcripts or variant calling.
2. **What does SR mean?** A stranded library where each read comes from the reverse strand of its transcript. The wrong strand setting would throw reads away or assign them to antisense genes.
3. **Why random subsampling?** Reads are in tile order, not random order; the first N reads can carry tile-specific quality bias.
4. **Why fewer DE genes than the paper?** Statistical power: fewer beetles and fewer reads. Not-significant does not mean unchanged; Hsp68 shows a 2.3-fold change at padj 0.2–0.3.
5. **Why not a t-test on counts?** Counts are over-dispersed and discrete, and with n = 8 per-gene variance estimates are unstable. DESeq2 borrows information across genes.
6. **What does padj mean?** The Benjamini–Hochberg-adjusted p-value. Calling genes at padj < 0.05 keeps the expected share of false discoveries among the called genes at 5 %.
7. **Shrunk or unshrunk fold changes?** Shrunk for ranking and display of single genes. Unshrunk for family-level summaries here, because shrinkage at n = 8 erased real but noisy shifts. I checked that no DE gene changes sign between the two.
8. **Batch effects?** I couldn't identify sequencing batch: ENA's headers have no flow-cell IDs. A PCA shows partial separation by condition and no obvious outlier.
9. **Family structure?** Siblings within a condition could inflate apparent differences. My distance check was inconclusive (p = 0.11). The fix is to block on family or take one beetle per family.
10. **How does this connect to your M.Sc. work?** My dissertation reanalysed SOD and catalase *activity* in another beetle under thermal regimes. Here, antioxidant *transcripts* did not respond to chronic heat. That suggests regulation after transcription, or simply that constant heat is a different stress from fluctuating heat. I would test it by measuring activity and mRNA in the same individuals.

## What I'd do next
* Use all of about 45 beetles per condition at full depth, with family as a blocking or random effect.
* Add the Dry and Hot-Dry groups and fit `~ heat * dry` to test whether the two stressors interact.
* Run GO or KEGG enrichment against the tested genes as background, instead of families found by name matching.
* Build a decoy-aware Salmon index.
* **A new question:** does stress increase *variation between individuals* in expression (decanalization; Chen, Nolte & Schlötterer 2015, *PLoS Genet* 11: e1004883)? This dataset, with one beetle per library and about 45 per condition, is unusually well suited to it.
