# Antibody Interface Analyzer

A Python/Streamlit tool for descriptive structural analysis of antibody–antigen interfaces from PDB structures.

## Current functionality

- Load a local PDB file or retrieve a structure from the RCSB PDB.
- Select antibody and antigen chains.
- Identify residue pairs with at least one heavy-atom distance below a user-defined cutoff.
- Export residue-pair contacts as CSV.
- Optionally number antibody variable domains with AbNumber/ANARCII using IMGT and annotate contacts as CDR-H1/H2/H3, CDR-L1/L2/L3, or framework.
- Calculate solvent-accessible surface area (SASA) and buried surface area (BSA) with the Shrake–Rupley algorithm.
- Summarize unique antibody residues and residue-pair contacts by region.

## Installation

```bash
git clone https://github.com/drgbea/Antibody-Interface-Analyzer.git
cd Antibody-Interface-Analyzer
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## Run the application

```bash
streamlit run app.py
```

## Run tests

```bash
pytest -q
```

## BSA method and convention

The BSA module calculates:

```
total_buried_area = SASA(antibody alone) + SASA(antigen alone) - SASA(complex)
interface_BSA = total_buried_area / 2
```

SASA is calculated with Biopython's Shrake–Rupley implementation, using a 1.4 Å solvent probe and 100 surface points per atom by default. The reported interface BSA is half the total loss of solvent-accessible area, a common convention for a two-partner interface. Only standard amino-acid residues in the selected chains are included; glycans, ligands, waters, ions, and other non-protein entities are excluded. Values depend on atom coordinates, missing residues, probe radius, and surface sampling resolution.

## Case study: trastuzumab–HER2 (PDB 1N8Z)

The automated case study uses chains A and B as the antibody (light and heavy chain, respectively) and chain C as HER2.

At a 5.0 Å heavy-atom distance cutoff, the successful automated run reported:

- 47 residue-pair contacts involving 21 antibody residues and 19 antigen residues.
- 403 atom pairs within the cutoff.
- Antibody-chain split: 22 residue-pair contacts for chain A and 25 for chain B.
- IMGT annotation: 36 residue-pair contacts assigned to CDRs and 11 to framework.
- 17 unique antibody contact residues assigned to CDRs and 4 to framework.

The CDR distribution is:

| Region | Unique antibody residues | Residue-pair contacts |
|---|---:|---:|
| CDR-H1 | 1 | 2 |
| CDR-H2 | 3 | 4 |
| CDR-H3 | 4 | 12 |
| CDR-L1 | 4 | 9 |
| CDR-L2 | 1 | 1 |
| CDR-L3 | 4 | 8 |
| Framework | 4 | 11 |

For the protein-only SASA calculation (Shrake–Rupley; 1.4 Å probe; 100 points per atom), the run reported:

- Antibody SASA: 19,267.35 Å².
- HER2 SASA: 29,630.26 Å².
- Complex SASA: 47,441.02 Å².
- Total buried area: 1,456.59 Å².
- Interface BSA (half the total buried area): 728.29 Å².

These are descriptive geometric and surface-area measurements, not energetic measurements or evidence of binding affinity. The BSA excludes glycans and other non-protein entities. The CDR assignments are produced by AbNumber/ANARCII using IMGT numbering and IMGT CDR definitions; they remain dependent on the selected numbering convention and the correctness of mapping the sequence to the coordinate residues.

## Validation status

The latest successful GitHub Actions run (19 December 2026) installed the dependencies, passed all 21 unit tests, executed the automated 1N8Z contact/CDR/BSA analysis, and uploaded the five output files as a workflow artifact.

Successful software tests establish that tested code paths execute as expected. They do not independently establish biological validity of every contact, CDR assignment, or BSA value. The case study is a reproducible software test and a worked structural example, not an independent experimental validation.

## Scientific scope and limitations

- This is a descriptive structural analysis tool, not a binding-affinity, developability, or therapeutic-performance predictor.
- A contact indicates spatial proximity only; it does not prove a favorable interaction or strong binding.
- CDR labels depend on the numbering scheme and CDR definition. This project uses IMGT through AbNumber/ANARCII.
- The analysis includes standard amino-acid residues only. Glycans and other non-protein entities are excluded.
- BSA depends on structure completeness and the chosen SASA calculation settings.
- Contact counts depend on the selected distance cutoff; conclusions should not rely on a single threshold.

## License

MIT
