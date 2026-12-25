# Human P2X Receptor Family AlphaFold Analysis

![CI](https://github.com/AHS9877/p2x-alphafold-family-analysis/actions/workflows/ci.yml/badge.svg)
![Python](https://img.shields.io/badge/python-3.12-blue)
![License](https://img.shields.io/badge/license-MIT-green)

A reproducible comparative analysis of the seven human P2X receptor subunits
(**P2RX1–P2RX7**) using reviewed UniProt sequences and canonical AlphaFold
Protein Structure Database monomer models.

P2X receptors are ATP-gated cation channels that function as trimers. Each
subunit contains intracellular N- and C-termini, two transmembrane helices
(TM1 and TM2), and a large extracellular domain. This project asks:

> **How conserved are human P2X subunit sequences and predicted channel-core
> structures, and where is AlphaFold confidence high or low across the family?**

The project complements my MSc research and first-author publication on
AlphaFold3 modelling of P2X receptor conformational states.

## Data

Canonical reviewed human entries were verified through the UniProt REST API.
The corresponding canonical AlphaFold model was selected through the AlphaFold
DB API; isoform models returned by the API were excluded.

| Gene | UniProt | Length (aa) | TM1 | TM2 | Mean pLDDT |
|---|---|---:|---:|---:|---:|
| P2RX1 | [P51575](https://www.uniprot.org/uniprotkb/P51575/entry) | 399 | 29–50 | 339–358 | 87.8 |
| P2RX2 | [Q9UBL9](https://www.uniprot.org/uniprotkb/Q9UBL9/entry) | 471 | 43–63 | 338–358 | 79.9 |
| P2RX3 | [P56373](https://www.uniprot.org/uniprotkb/P56373/entry) | 397 | 21–43 | 323–341 | 88.4 |
| P2RX4 | [Q99571](https://www.uniprot.org/uniprotkb/Q99571/entry) | 388 | 34–54 | 339–359 | 89.3 |
| P2RX5 | [Q93086](https://www.uniprot.org/uniprotkb/Q93086/entry) | 444 | 31–51 | 320–362 | 81.6 |
| P2RX6 | [O15547](https://www.uniprot.org/uniprotkb/O15547/entry) | 441 | 40–60 | 334–354 | 82.9 |
| P2RX7 | [Q99572](https://www.uniprot.org/uniprotkb/Q99572/entry) | 595 | 23–46 | 329–353 | 88.0 |

TM ranges are UniProt transmembrane annotations. Note that the current
P2RX5 TM2 annotation is unusually long (43 residues); region summaries follow
the annotation exactly rather than silently replacing it.

All seven models used here were AlphaFold DB version 6 models created on
2025-08-01, as returned by the API at analysis time. Downloaded models are
cached locally under `data/cache/` and are not redistributed in this
repository.

## Key findings

### 1. The channel core is predicted with high confidence; termini are not

Across the family, mean pLDDT by UniProt-annotated region was:

- **TM1:** 93.9
- **Extracellular domain:** 91.8
- **TM2:** 91.6
- **N-terminal region:** 76.5
- **C-terminal region:** 62.1

P2RX4 had the highest whole-model mean pLDDT (**89.3**), whereas P2RX2 had the
lowest (**79.9**), largely because 17.0% of its residues had pLDDT < 50,
concentrated in its long C-terminal region. P2RX7 is an important exception
to a simple “termini are always low confidence” story: its 242-residue
C-terminal region had mean pLDDT **82.8**, consistent with substantial
predicted structure rather than a uniformly disordered tail.

![Per-residue pLDDT profiles](results/plddt_profiles.png)

![Mean pLDDT by region](results/region_mean_plddt.png)

### 2. Sequence identity is moderate, but the predicted channel core is conserved

Pairwise global-alignment identity ranged from **42.3%** (P2RX1–P2RX2) to
**58.3%** (P2RX4–P2RX5).

For the primary structural comparison — aligned Cα residues spanning TM1
through TM2, requiring pLDDT ≥ 70 in both models — pairwise RMSD ranged from
**1.27 Å** to **4.26 Å**. The closest channel-core pair was **P2RX1–P2RX4**
(RMSD **1.27 Å**, 312 aligned core pairs, 95.7% coverage of the shorter
channel span). P2RX7 was the most structurally divergent member in this
comparison, with channel-core RMSDs of 1.85–4.26 Å against the other subunits.

![Sequence identity and channel-core structural similarity](results/identity_and_structural_similarity.png)

### 3. Whole-chain RMSD can be misleading

When all aligned residues with pLDDT ≥ 70 were included, RMSD rose as high as
**10.03 Å** (P2RX6–P2RX7). That does not mean their channel cores differ by
10 Å. Confident terminal domains, especially the long P2RX7 C-terminus, can
adopt different relative orientations and dominate a whole-chain superposition.
For that reason, the channel-core RMSD is the primary result and whole-chain
values are retained only as sensitivity analyses in
`results/pairwise_comparisons.csv`.

## Methods

1. **UniProt verification:** Query reviewed human entries by exact gene name
   and verify the expected primary accession, canonical sequence and
   transmembrane features.
2. **AlphaFold retrieval:** Query the AlphaFold DB API by accession, select
   only the canonical model, verify that its sequence matches UniProt, and
   download the PDB file from the API-provided URL.
3. **pLDDT extraction:** Read per-residue pLDDT from the Cα B-factor column.
4. **Regional confidence:** Assign residues to N-terminal, TM1, extracellular
   domain, TM2 and C-terminal regions using UniProt TM annotations.
5. **Sequence comparison:** Needleman–Wunsch global alignment implemented in
   this repository (match +2, mismatch −1, linear gap −2). Identity is
   identical residues divided by aligned non-gap pairs.
6. **Structural comparison:** Kabsch superposition and Cα RMSD on aligned
   residue pairs. The primary channel core requires residues from TM1 start
   to TM2 end in both proteins and pLDDT ≥ 70 in both models. Whole-chain
   pLDDT ≥ 70 and pLDDT ≥ 50 analyses are reported as sensitivity checks,
   together with aligned-pair counts and coverage.

## Outputs

- [`results/protein_summary.csv`](results/protein_summary.csv) — accessions,
  lengths, TM annotations, model metadata and confidence summaries
- [`results/per_residue_plddt.csv`](results/per_residue_plddt.csv) — residue,
  region, pLDDT and confidence band for every modelled residue
- [`results/region_confidence.csv`](results/region_confidence.csv) — regional
  mean/median pLDDT and confidence fractions
- [`results/pairwise_comparisons.csv`](results/pairwise_comparisons.csv) —
  identity, coverage and RMSD sensitivity analyses for all 21 pairs
- [`results/sequence_identity_matrix.csv`](results/sequence_identity_matrix.csv)
- [`results/core_ca_rmsd_matrix.csv`](results/core_ca_rmsd_matrix.csv)
- [`results/summary.json`](results/summary.json) — machine-readable key
  findings, methods and limitations

## Usage

```bash
pip install -r requirements.txt
python src/analyze_p2x_family.py
python -m unittest discover -s tests -v
```

The first run downloads UniProt metadata and AlphaFold PDB models into
`data/cache/`. Later runs reuse the cache. Delete the cache to force a fresh
download and re-verification against the current APIs.

## Limitations

- AlphaFold monomer predictions are **not experimental structures**.
- The models omit the physiological trimer, membrane, ATP/ligands, ions,
  glycosylation and other cellular context. They therefore cannot by
  themselves establish gating state, pore radius or ATP-bound conformation.
- pLDDT estimates local prediction confidence. It is not a direct measure of
  accuracy, disorder, dynamics or biological importance.
- Pairwise RMSD depends on sequence alignment, region definition and pLDDT
  threshold. RMSD should always be interpreted with aligned-pair count and
  coverage.
- UniProt TM annotations define the regions used here; they are curated
  annotations, not membrane boundaries independently measured from the models.
- A simple linear-gap alignment score was chosen for transparency. A
  substitution-matrix alignment could change some aligned pairs, particularly
  in divergent terminal regions.

## Repository structure

```text
├── src/
│   └── analyze_p2x_family.py
├── tests/
│   └── test_analyze_p2x_family.py
├── results/
│   ├── plddt_profiles.png
│   ├── region_mean_plddt.png
│   ├── identity_and_structural_similarity.png
│   ├── protein_summary.csv
│   ├── per_residue_plddt.csv
│   ├── region_confidence.csv
│   ├── pairwise_comparisons.csv
│   ├── sequence_identity_matrix.csv
│   ├── core_ca_rmsd_matrix.csv
│   └── summary.json
├── CITATION.cff
└── requirements.txt
```

## References

1. Varadi, M. et al. AlphaFold Protein Structure Database in 2024: providing
   structure coverage for over 214 million protein sequences. *Nucleic Acids
   Research* 52, D368–D375 (2024).
   [doi:10.1093/nar/gkad1011](https://doi.org/10.1093/nar/gkad1011)
2. UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023.
   *Nucleic Acids Research* 51, D523–D531 (2023).
   [doi:10.1093/nar/gkac1052](https://doi.org/10.1093/nar/gkac1052)
3. North, R. A. P2X receptors. *Philosophical Transactions of the Royal
   Society B* 371, 20150427 (2016).
   [doi:10.1098/rstb.2015.0427](https://doi.org/10.1098/rstb.2015.0427)
4. Hattori, M. & Gouaux, E. Molecular mechanism of ATP binding and ion
   channel activation in P2X receptors. *Nature* 485, 207–212 (2012).
   [doi:10.1038/nature11010](https://doi.org/10.1038/nature11010)

## Author

**Amirhossein Soltani** — computational biologist / bioinformatician.  
MSc Bioinformatics, University of Leicester. Research interests: structural
bioinformatics, protein conformational dynamics, genomics and machine
learning.
