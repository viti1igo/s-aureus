# independent/docs

Explanatory notes for the `independent/` part of this repository: a
from-scratch rebuild of the *Staphylococcus* phage genome inventory from
public NCBI metadata, kept separate from `master/` so the two datasets can
be compared without either inheriting the other's intermediate files.

## Contents

- `../scripts/fetch_accessions.py` — retrieves accession metadata from NCBI
  GenBank and RefSeq for *Staphylococcus* phage candidates.
- `../scripts/check_inventory.py` — checks the retrieved inventory tables.
- `../results/accessions-01/` — first inventory: 2,591 records retrieved,
  2,277 *Staphylococcus*-related candidates (1,152 complete genomes, 1,124
  partial, 1 unknown completeness; 1,386 records flagged ambiguous for host
  scope). Tables: `accessions.tsv`, `complete.tsv`, `summary.tsv`, plus
  `metadata.json` and `taxonomy.json` snapshots of the retrieved metadata.
- `../results/h1-01/` — ambiguity and duplicate analysis: reasons for the
  1,386 ambiguous records (1,000 carry only an UNVERIFIED flag), 173
  duplicate length/checksum groups covering 350 accessions, and four
  dataset-freeze scenarios (2,277 / 1,152 / 982 / 820 records). No scenario
  has been selected; no genomes have been downloaded for this part yet.

## Method

Queries combined a phage organism filter with *Staphylococcus* host terms,
run separately against GenBank and RefSeq with no date or completeness
limit. Ambiguous records were kept and flagged rather than discarded, so
host-scope decisions can be applied later without re-querying. Duplicate
groups share sequence length and NCBI checksum; they are counted separately
in the inventory and analysed as groups in `results/h1-01/`.

Toolchain versions checked for later stages: Pharokka 1.10.1, Phold 1.1.0,
Phynteny 0.1.13, MMseqs2 20-ae60e. No annotation has been run on this
inventory yet.

## Sources

NCBI GenBank and RefSeq metadata by accession. See the repository README
for full citations of PhARIS/Krusche et al. 2025 and the analysis tools.
