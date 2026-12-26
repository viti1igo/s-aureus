# master/docs

Explanatory notes for the `master/` part of this repository. These notes
describe what the folders and files are, how the results were produced, and
known data exceptions. They contain no project-management or personal
information.

## Contents

- `../data/` — input workbooks and the notebook that built the genome and
  host table. `final_PhARIS_results.xlsx` is the main input: 887 genomes,
  28 columns, host and taxonomy, primary and secondary RBP annotation,
  cluster and binding group, and RBP sequences. 633 of 887 genomes carry a
  primary RBP; 254 do not.
- `../manifest.tsv` — the 887 accessions with taxonomy, host and RBP
  classification, derived from the main input workbook. Genome FASTA files
  are not in this repository; retrieve them from NCBI GenBank/RefSeq by
  accession. Bulk genome-annotation output is likewise excluded.
- `../annotation/` — RBP annotation tables split by accession range, the
  combined table, the 95% identity cluster table (633 primary RBPs,
  54 representatives, 579 members), and notebooks for annotation and
  merging.
- `../analysis/` — exploratory analysis notebook, earlier clustering and
  tree outputs (633-sequence alignment, 1,332 columns, and its tree),
  InterProScan table and images, and output images.
- `../pipelines/rbp99/` — reproducible pipeline script and tests.
  Deliverable note: planned notebooks `01_align.ipynb` and `02_iqtree.ipynb`
  do not exist yet; this pipeline script replaces the notebooks for now.
  Packaging as notebooks for clean re-running belongs to the reproducibility
  stage.
- `../runs/` — run outputs. `run-652gq67h` is the 99% identity pipeline run:
  633 primary RBPs, 153 clusters, MAFFT alignment of 153 representatives
  (1,366 columns), IQ-TREE tree with ultrafast bootstrap and SH-aLRT support.
  `trim-652gq67h-20261226` is the trimmed-alignment run (trimAl
  `-automated1`, 696 columns) with a comparison of the earlier 633-leaf tree,
  the untrimmed 153-representative tree and the trimmed tree, including
  figures. `reference-run-2026-12-26` is a reference run of the same steps
  kept for comparison; it is not pipeline output.

## Methods

- Clustering: MMseqs2 `easy-cluster --min-seq-id 0.99 -s 7.5 --cov-mode 0`,
  coverage threshold 0.8, current MMseqs2 build (20-ae60e). The earlier 95%
  identity clustering used MMseqs2 13-45111 and gave 54 clusters; a current
  build gives 51 clusters at 95% and 153 at 99% on the same 633 sequences.
  Representative selection in the 95% table was random with no recorded seed;
  the saved table is the record of that selection.
- Alignment: MAFFT 7.526 `--auto`. Trimming: trimAl 1.5.0 `-automated1`.
- Trees: IQ-TREE 3.1.4, ModelFinder, ultrafast bootstrap 1000, SH-aLRT 1000.
  Untrimmed model Q.YEAST+F+I+R4. Trimming reduced gap/ambiguity content from
  56.61% to 30.79% of alignment cells; branch support did not increase
  uniformly, so no claim is made that the trimmed tree is globally stronger.
  Groups phi11, phi12 and phi13 are stable; phiP68 and phiK subgroups b, c
  and e split in the 153-representative trees.

## Data exceptions

Inventory check of the 887 accessions across the input workbook, genome
FASTA set and bulk annotation folders found complete agreement, with three
exceptions recorded here as data notes:

- `MF001367.1` is present in the dataset and in the 54-representative table
  but absent from the InterProScan results table (53 sequences).
- `AB626963.1` has complete annotation output and a finished log line but
  lacks the batch completion marker present for the other 886 genomes.
- `PQ849840.1` protein length differs between sources: 457 aa in the input
  workbook and representative table, 456 aa in the InterProScan table. The
  other 52 InterProScan sequences match the workbook in length and checksum.

## Sources

See the repository README for full citations: NCBI GenBank/RefSeq; PhARIS
and Krusche et al. 2025, *Cell Reports*, DOI 10.1016/j.celrep.2025.115369
(tool repository has no licence; no code copied); MMseqs2; MAFFT; trimAl;
IQ-TREE; Pharokka; InterProScan.
