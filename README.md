# s-aureus

Code, input data and outputs for an analysis of receptor-binding proteins (RBPs)
of *Staphylococcus* phages: genome inventory, RBP annotation, clustering,
alignment and phylogenetic trees.

This repository contains two parts:

- `master/` — the main dataset and analysis: 887 phage genomes with RBP
  annotation, clustering of 633 primary RBPs, alignments and trees.
- `independent/` — a from-scratch rebuild of the dataset inventory from public
  NCBI metadata, kept separate from `master/` so the two can be compared.

## Layout

### master/

- `data/` — input workbooks: `final_PhARIS_results.xlsx` (887 genomes, host,
  taxonomy, primary and secondary RBP annotation and sequences),
  `final_RBP_annotation_and_host_data.xlsx`,
  `10RBPs_staphylococcus_phage.xlsx`, and the notebook used to build the
  genome and host table.
- `manifest.tsv` — one row per genome (887 rows): accession, taxonomy, host,
  RBP type, cluster and binding group, derived from
  `data/final_PhARIS_results.xlsx`. Genome FASTA files and bulk annotation
  output are not included; genomes are retrievable from NCBI by accession.
- `annotation/` — RBP annotation workbooks and notebooks: per-accession-range
  result tables, the combined table, the 95% identity cluster table with
  taxonomy (633 primary RBPs, 54 representatives), and merging notebooks.
- `analysis/` — exploratory analysis: the main analysis notebook, clustering
  and tree outputs including the earlier 633-sequence alignment and tree,
  InterProScan results, and output images.
- `pipelines/rbp99/` — the reproducible pipeline: cluster primary RBPs at 99%
  identity, align representatives, build a tree. See `master/docs/`.
- `runs/` — pipeline run outputs: clustering, alignment, trimmed alignment,
  trees with branch support, and comparison figures and tables.
  `runs/reference-run-2026-12-26/` is a reference run of the same steps,
  kept for comparison with the pipeline runs.
- `docs/` — explanatory notes on contents, methods and data exceptions.

### independent/

- `scripts/` — NCBI accession inventory retrieval and inventory checks.
- `results/accessions-01/` — accession inventory: 2,591 records retrieved,
  2,277 *Staphylococcus*-related candidates.
- `results/h1-01/` — ambiguity and duplicate analysis of the inventory.
- `docs/` — explanatory notes on the independent rebuild.

## Methods summary

- Primary RBP means the receptor-binding protein associated with irreversible
  binding; secondary RBP with reversible binding. Of 887 genomes, 633 carry a
  primary RBP.
- Clustering: MMseqs2 `easy-cluster`, sensitivity 7.5, coverage mode 0,
  coverage threshold 0.8. At 95% identity the 633 primary RBPs form 54
  clusters in the original table (51 with a current MMseqs2 build; the
  original run used MMseqs2 13-45111). At 99% identity they form 153
  clusters; one representative per cluster is used for alignment and trees.
- Alignment: MAFFT `--auto`, 153 sequences, 1,366 columns. Trimming: trimAl
  `-automated1`, 696 columns retained.
- Trees: IQ-TREE 3.1.4, ModelFinder (`-m MFP`), ultrafast bootstrap 1000
  (`-B 1000`) and SH-aLRT 1000 (`--alrt 1000`). Untrimmed alignment model
  Q.YEAST+F+I+R4. Support is reported per internal branch in the tree files.
- Deliverable note: planned notebooks `01_align.ipynb` and `02_iqtree.ipynb`
  do not exist yet. The pipeline script in `master/pipelines/rbp99/` replaces
  the notebooks for now; packaging the pipeline as notebooks for clean
  re-running belongs to the reproducibility stage.

## Sources

- Genome sequences and metadata: NCBI GenBank and RefSeq, by the accessions
  in `master/manifest.tsv` and `independent/results/accessions-01/`.
- RBP annotation approach and reference RBPs: PhARIS, Krusche et al. 2025,
  "Characterization and host range prediction of *Staphylococcus aureus*
  phages through receptor-binding protein analysis", *Cell Reports* 44(3):
  115369, DOI 10.1016/j.celrep.2025.115369. Tool repository:
  https://github.com/JKrusche1/PhARIS — that repository carries no licence,
  and none of its code is copied here.
- MMseqs2: Steinegger and Söding, *Nature Biotechnology* 2017,
  https://github.com/soedinglab/MMseqs2 (MIT).
- MAFFT: Katoh and Standley, *Molecular Biology and Evolution* 2013,
  https://mafft.cbrc.jp/alignment/software/ (BSD-style).
- trimAl: Capella-Gutiérrez et al., *Bioinformatics* 2009,
  https://github.com/inab/trimal (GPL-3.0).
- IQ-TREE: Minh et al., *Molecular Biology and Evolution* 2020,
  https://github.com/iqtree/iqtree3 (GPL-2.0).
- Pharokka: Bouras et al., *Bioinformatics* 2023,
  https://github.com/gbouras13/pharokka (MIT). Bulk Pharokka output is not
  included in this repository.
- InterProScan: Jones et al., *Bioinformatics* 2014,
  https://github.com/ebi-pf-team/interproscan (Apache-2.0).

## History

- 2026-12-27 — repository assembled: master data, annotation, analysis,
  pipeline and runs; independent inventory, scripts and results; explanatory
  docs. Genome FASTA and bulk annotation output excluded; manifest included.
