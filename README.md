# Antibody Interface Analyzer

A Python-based tool for structural characterization of antibody–antigen interfaces. The initial version focuses on residue–residue contacts from PDB structures.

## Scope

This project is a descriptive structural analysis tool. It does not predict binding affinity, developability, or therapeutic performance.

## Current functionality

- Load a PDB structure from a local file or retrieve one from the RCSB PDB.
- Select antibody and antigen chains.
- Identify residue pairs with at least one heavy-atom distance below a user-defined cutoff.
- Export residue-pair contact data as CSV.

## Antibody numbering and CDR annotation

The application includes an optional AbNumber/ANARCII workflow using IMGT numbering and IMGT CDR definitions. It maps numbered variable-domain positions back to observed PDB residues by sequence alignment, with coverage and identity checks. This annotation must be checked on each structure; unresolved residues can reduce mapping coverage. The numbering backend is ANARCII through AbNumber (`use_anarcii=True`).

Install the dependencies with `pip install -r requirements.txt`. ANARCII may require additional compute resources on first use.

## Planned extensions

- Buried surface area (BSA) / solvent-accessible surface area (SASA).
- Contact contributions from CDR-H1, CDR-H2, CDR-H3, CDR-L1, CDR-L2, CDR-L3, and framework regions.

These extensions are planned and should not be considered implemented until validated and included in a release.

## Installation

```bash
git clone https://github.com/drgbea/Antibody-Interface-Analyzer.git
cd Antibody-Interface-Analyzer
python -m venv .venv
source .venv/bin/activate  # Windows: .venv\\Scripts\\activate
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

## Scientific notes and limitations

- Contact counts depend on the selected distance cutoff and atom selection.
- Contacts describe geometric proximity; they do not establish favorable interactions or high binding affinity.
- The initial implementation considers protein residues and heavy atoms. Non-protein entities such as glycans and ligands are outside the current analysis scope.
- PDB author residue numbering is not automatically equivalent to IMGT numbering.

## Case study

The intended initial case study is PDB **1N8Z**, the trastuzumab Fab–HER2 complex. Chain assignments and structure completeness must be checked against the selected PDB entry before interpreting results.

## License

MIT


## 1N8Z case-study results

The initial 5.0 Å contact analysis and sequence-mapped CDR contribution analysis for trastuzumab–HER2 are documented in `results/`:
- `1N8Z_initial_analysis.md`: contact analysis and cutoff sensitivity.
- `1N8Z_cdr_analysis.md`: case-study CDR/framework classification and its methodological qualification.
- `1N8Z_cdr_contribution.csv`: residue-level classification.

The current CDR classification is specific to the trastuzumab sequences in 1N8Z and is based on locating published IMGT CDR sequence segments in the PDB chain sequences. It is not yet a general ANARCI/AbNumber-based implementation.
