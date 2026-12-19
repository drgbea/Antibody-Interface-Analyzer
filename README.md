# Antibody Interface Analyzer

A Python/Streamlit tool for descriptive structural analysis of antibody–antigen interfaces from PDB structures.

## Current functionality

- Load a local PDB file or retrieve a structure from the RCSB PDB.
- Select antibody and antigen chains.
- Identify residue pairs with at least one heavy-atom distance below a user-defined cutoff.
- Export residue-pair contacts as CSV.
- Optionally number antibody variable domains with AbNumber/ANARCII using IMGT and annotate contacts as CDR-H1/H2/H3, CDR-L1/L2/L3, or framework.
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

## Case study: trastuzumab–HER2 (PDB 1N8Z)

The automated case study uses chains A and B as the antibody (light and heavy chain, respectively) and chain C as HER2. At a 5.0 Å heavy-atom distance cutoff, the current pipeline reports:

- 47 residue-pair contacts involving 21 antibody residues and 19 antigen residues.
- 403 atom pairs within the cutoff.
- Antibody-chain split: 22 residue-pair contacts for chain A and 25 for chain B.
- IMGT annotation: 36 residue-pair contacts assigned to CDRs and 11 to framework.

The CDR summary is available in the workflow artifact and in `results/automated/` when generated locally. Results are dependent on the selected cutoff and on the atoms/residues present in the input structure.

## Validation status

The GitHub Actions workflow currently:
1. installs the project dependencies;
2. runs the unit test suite (15 tests passed in the latest successful run);
3. downloads PDB 1N8Z and executes the end-to-end contact and IMGT/CDR case study;
4. uploads the generated CSV and JSON outputs as an artifact.

This confirms that the software pipeline executes on the selected case study. It does not by itself establish biological validity of the contact interpretation or independently validate every residue assignment. The mapping should be checked against the antibody sequence and the PDB entry before scientific interpretation.

## Scientific scope and limitations

- This is a descriptive geometry tool, not a binding-affinity, developability, or therapeutic-performance predictor.
- A contact indicates spatial proximity only; it does not prove a favorable interaction or strong binding.
- CDR labels depend on the numbering scheme and CDR definition. This project currently uses IMGT through AbNumber/ANARCII.
- The initial analysis includes protein residues and heavy atoms. Glycans, ligands, waters, and other non-protein entities are outside the current analysis scope.
- Buried surface area (BSA) / solvent-accessible surface area (SASA) is planned and is not yet implemented.

## License

MIT
