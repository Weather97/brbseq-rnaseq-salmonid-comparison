# 00 Upstream processing: raw reads to count matrices

These scripts turn the raw sequencing reads into the gene count matrices used by all later sections. They were run on a Linux workstation (Ubuntu 24.04) with the conda environments in `environment/`. Server paths were removed: each script reads its working folder from `PROJECT_DIR` (and `GENOME_DIR` for STARsolo), set on the command line.

## Data

| Platform | Species | NCBI BioProject | Libraries |
|---|---|---|---|
| BRB-seq | rainbow trout and lake trout | PRJNA1566741 | one pooled FASTQ pair per study (barcode pools MQ_UDI_3 and MQ_UDI_4) |
| Conventional RNA-seq | lake trout | PRJNA1288517 | 25 paired-end libraries |
| Conventional RNA-seq | rainbow trout | PRJNA1000951 | 26 paired-end libraries |

Lake trout: the analysis uses the 20 fish sequenced on both platforms (concentration groups C2–C6); the solvent controls were different fish on the two platforms, so they are not used, and the 0.22 µg/L group (C6) is the reference. Rainbow trout: 24 libraries per platform, 3–5 fish per group; the 2 RNA-seq water controls are not used. Which libraries are analysed is recorded in the `analysed` column of `data/samples/<species>_samples.csv`.

## Reference genomes (NCBI RefSeq)

| Species | Assembly | Annotation |
|---|---|---|
| Lake trout (*Salvelinus namaycush*) | GCF_016432855.1 (SaNama_1.0) | NCBI Annotation Release 100 |
| Rainbow trout (*Oncorhynchus mykiss*) | GCF_013265735.2 (USDA_OmykA_1.1) | NCBI Annotation Release 101 |

The same STAR index (STAR 2.7.11b, `--sjdbOverhang 99`) is used for RNA-seq and BRB-seq of a species.

## Steps

| Folder / script | What it does | Software |
|---|---|---|
| `reference/build_star_index.sh` | Builds the STAR index from the genome FASTA and GTF. The exact commands run are on the first line of `genomeParameters_LT.txt` / `genomeParameters_RBT.txt` | STAR 2.7.11b |
| `rnaseq/01_trim_RBT.sh` | Rainbow trout: adapter trimming (TruSeq3-PE-2; `ILLUMINACLIP:2:30:10 MINLEN:36`) | Trimmomatic 0.39 |
| `rnaseq/01_trim_LT.sh` | Lake trout: adapter and quality trimming (`adapters_GQ_PE.fa`; `ILLUMINACLIP:2:30:10 LEADING:20 TRAILING:20 SLIDINGWINDOW:4:20 MINLEN:36`) | Trimmomatic 0.39 |
| `rnaseq/02_star_align_RBT.sh`, `02_star_align_LT.sh` | Paired-end alignment, coordinate-sorted BAM, `--outFilterMultimapNmax 10` | STAR 2.7.11b |
| `rnaseq/03_featurecounts_RBT.sh`, `03_featurecounts_LT.sh` | Gene counts: read pairs counted as fragments, reverse-stranded, exon features summarised by `gene_id` (`-p --countReadPairs -s 2 -t exon -g gene_id`); multimapping fragments and fragments overlapping more than one gene are not counted | featureCounts (subread 2.0.6) |
| `brbseq/01_starsolo_RBT.sh`, `01_starsolo_LT.sh` | BRB-seq demultiplexing, alignment and UMI counting: `CB_UMI_Simple`, 14-nt barcode + 14-nt UMI on R1, `--soloStrand Forward`, `--soloUMIdedup 1MM_Directional`, `--soloMultiMappers Unique`; barcode whitelists in `brbseq/whitelists/` | STARsolo (STAR 2.7.11b) |
| `brbseq/02_build_count_matrix_RBT.R`, `02_build_count_matrix_LT.R` | Reads the STARsolo `umiDedup-1MM_Directional` matrix, maps barcodes to plate wells (`barcodes_v5D_96_brb.txt`) and wells to samples (`../metadata/metadata_brbseq_trout_samples.csv`), and writes a gene × sample UMI matrix. No genes or samples are filtered here. Run from the repository root with `BRBSEQ_DIR` set to the STARsolo working folder | R |
| `03_build_count_matrices.R` | Last step. Reads the featureCounts and STARsolo outputs (copied into `../data/upstream/`) and writes the standard inputs of every downstream analysis: `../data/counts/<species>_<platform>_counts.csv` (raw counts, all libraries) and `../data/samples/<species>_samples.csv` (one row per library: sample ID, group, replicate, cross-platform `pair_key`, nominal and measured concentration, reference group, whether the library is `analysed`, and its name in the upstream output). Run from the repository root | R |

Run logs from the original runs are in `logs/`.

## Hand-over to the downstream analyses

Copy the six upstream outputs into `data/upstream/` (repository root) with these names, then run `Rscript 00_upstream/03_build_count_matrices.R`:

| Name in `data/upstream/` | Upstream output |
|---|---|
| `lt_rnaseq_featurecounts.txt` | `gene_counts.txt` from `rnaseq/03_featurecounts_LT.sh` |
| `rbt_rnaseq_featurecounts.txt` | `gene_counts.txt` from `rnaseq/03_featurecounts_RBT.sh` |
| `lt_brbseq_umi_counts.rds`, `lt_brbseq_samples.tsv` | `lt_els_brbseq_ncbi_umi_counts.rds`, `lt_els_brbseq_ncbi_samples.tsv` from `brbseq/02_build_count_matrix_LT.R` |
| `rbt_brbseq_umi_counts.rds`, `rbt_brbseq_samples.tsv` | `rbt_els_brbseq_ncbi_umi_counts.rds`, `rbt_els_brbseq_ncbi_samples.tsv` from `brbseq/02_build_count_matrix_RBT.R` |

Sample names everywhere downstream: `<RNA|BRB>_<group>_<replicate>`. Lake trout groups C2–C6 (measured 7.6, 3.4, 1.3, 0.58, 0.22 µg/L) and SC (solvent control), replicates R1–R5 (e.g. `RNA_C2_R1`, `BRB_C2_R1`). Rainbow trout groups S (solvent control), 1ug, 3ug, 9ug, 27ug, 81ug (nominal; measured 0.064, 0.22, 1, 5.5, 17 µg/L) and WC (water control), replicates a–e (e.g. `RNA_1ug_a`).

Note: the sequencer named the rainbow trout BRB-seq FASTQ pair `RT_ELS_6ppdq_S3`; it holds the rainbow trout B[a]P libraries.

## Example

```bash
conda env create -f environment/brbseq_v1.yml      # STAR, samtools, R
conda env create -f environment/trimmomatic.yml
conda env create -f environment/featurecounts.yml

# lake trout RNA-seq
conda activate trimmomatic   && PROJECT_DIR=/data/lt_rnaseq bash rnaseq/01_trim_LT.sh
conda activate brbseq_v1     && PROJECT_DIR=/data/lt_rnaseq bash rnaseq/02_star_align_LT.sh
conda activate featurecounts && PROJECT_DIR=/data/lt_rnaseq bash rnaseq/03_featurecounts_LT.sh

# rainbow trout RNA-seq: same steps with the _RBT scripts; save the trimming output as
# trimming_run.log, which 02_star_align_RBT.sh checks before aligning:
#   PROJECT_DIR=/data/rbt_rnaseq bash rnaseq/01_trim_RBT.sh > /data/rbt_rnaseq/trimming_run.log

# lake trout BRB-seq
conda activate brbseq_v1
PROJECT_DIR=/data/brbseq GENOME_DIR=/data/lt_rnaseq/star_index_ncbi bash brbseq/01_starsolo_LT.sh
BRBSEQ_DIR=/data/brbseq Rscript 00_upstream/brbseq/02_build_count_matrix_LT.R   # from the repository root
```
