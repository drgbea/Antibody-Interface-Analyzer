# Antibody Interface Analyzer

A Python/Streamlit tool for descriptive structural analysis of antibody–antigen interfaces from PDB structures.

## Current functionality

- Load a local PDB file or retrieve a structure from the RCSB PDB. For multi-model PDB files, both the Streamlit app and command-line workflow analyze the first coordinate model only; the app displays a warning, the CLI emits a runtime warning, and the CLI JSON summary records the model count and selected model index. Neither mode calculates ensemble averages.
- Select antibody and antigen chains.
- Identify residue pairs with at least one heavy-atom distance below a user-defined cutoff.
- Export residue-pair contacts as CSV.
- Optionally number antibody variable domains with AbNumber/ANARCII using IMGT and annotate contacts as CDR-H1/H2/H3, CDR-L1/L2/L3, or framework.
- Calculate solvent-accessible surface area (SASA) and buried surface area (BSA) with the Shrake–Rupley algorithm.
- Summarize unique antibody residues and residue-pair contacts by region.
- Screen candidate hydrogen bonds, salt bridges, and hydrophobic contacts using explicit atom-type definitions and distance cutoffs.

## Installation

The reproducible setup uses the committed `uv.lock` file, which declares Python 3.11–3.13 compatibility. The current CI workflow tests Python 3.11 only; Python 3.12 and 3.13 are not yet covered by automated CI. On Linux, the lock selects the CPU-only PyTorch wheel, avoiding CUDA runtime packages because this application does not require GPU inference:

```bash
git clone https://github.com/drgbea/Antibody-Interface-Analyzer.git
cd Antibody-Interface-Analyzer
python -m pip install uv==0.11.25
uv sync --locked
```

`uv sync --locked` installs the exact resolved versions from `uv.lock`, including
the development tools used by CI. `uv.lock` is the authoritative dependency lock.
For Linux users who prefer pip, `requirements.txt` is also pinned to exact versions
and SHA-256 hashes; install it with:

```bash
python -m pip install --require-hashes -r requirements.txt
```

The pip file is a compatibility installation route; dependency updates are managed
through `pyproject.toml` and `uv.lock`.

## Run the application

```bash
uv run --locked streamlit run app.py
```

## Run tests

```bash
uv run --locked pytest -q
```

## Dependency security

- `uv.lock` records exact direct and transitive dependency versions and artifact hashes.
- GitHub Actions runs `pip-audit` on every pull request, relevant pushes, and weekly; see the [scan report](security/dependency_audit.md).
- Dependabot checks Python dependencies and GitHub Actions weekly.
- Gitleaks scans the full reachable Git history on pushes, pull requests, and weekly.
- The ANARCII runtime network review and its offline regression test are documented in
  [security/anarcii_network_review.md](security/anarcii_network_review.md).

## Generate a PyMOL interface visualization

After running the case-study analysis, generate a PyMOL command script:

```bash
PYTHONPATH=. python scripts/generate_pymol_script.py \
  --pdb 1N8Z.pdb \
  --mapping results/automated/1N8Z/1N8Z_imgt_mapping.csv \
  --contacts results/automated/1N8Z/1N8Z_contacts_with_cdr.csv \
  --output results/automated/1N8Z/1N8Z_interface.pml \
  --output-prefix results/automated/1N8Z/1N8Z \
  --antigen-chain C
```

Open `results/automated/1N8Z/1N8Z_interface.pml` in PyMOL (or run `@results/automated/1N8Z/1N8Z_interface.pml` in the PyMOL command line). The script creates two 2200 × 1600 PNG views at 300 dpi: a complete-complex overview (`*_overview.png`) and an interface close-up (`*_interface_detail.png`) with interface residues shown as sticks against a translucent cartoon context, plus an editable PyMOL session (`*_interface.pse`). It colors the six IMGT CDRs separately, distinguishes antibody chains and antigen, and highlights interface residues. PyMOL itself is not a Python dependency of the analysis pipeline; the generated command script is included in the CI artifact.

## BSA method and convention

The BSA module calculates:

```
total_buried_area = SASA(antibody alone) + SASA(antigen alone) - SASA(complex)
interface_BSA = total_buried_area / 2
```

SASA is calculated with Biopython's Shrake–Rupley implementation, using a 1.4 Å solvent probe and 100 surface points per atom by default. The reported interface BSA is half the total loss of solvent-accessible area, a common convention for a two-partner interface. Only standard amino-acid residues in the selected chains are included; glycans, ligands, waters, ions, and other non-protein entities are excluded. Values depend on atom coordinates, missing residues, probe radius, and surface sampling resolution. The implementation filters residues consistently before both surface calculation and area summation, so excluded non-protein residues cannot occlude the protein SASA.

## Independent BSA validation

An optional, separate validation compares the project's Biopython Shrake–Rupley BSA calculation with RDKit's FreeSASA Lee–Richards implementation using matched atomic radii. See [the validation report](validation/freesasa_bsa_validation.md), the [standalone script](validation/validate_bsa_freesasa.py), and [optional dependencies](validation/requirements-freesasa.txt).

The FreeSASA workflow is separate from the application's required environment and main CI. It runs on every pull request and can also be run manually; pushes trigger it when the validation files or workflow change. It validates the numerical BSA calculation for the two reference structures, not biological relevance or binding affinity.

## Case studies and scientific interpretation

The automated workflow analyzes trastuzumab–HER2 (PDB 1N8Z; antibody chains A/B, antigen chain C) and adalimumab–TNFα (PDB 3WD5; antibody chains L/H, antigen chain A). It reports residue-pair and atom-pair contacts at a 5.0 Å heavy-atom cutoff, IMGT CDR annotation, BSA, cutoff sensitivity, BSA sampling convergence, and distance-based candidate chemical interactions.

Previously recorded reference results are summarized in the [case-study report](validation/freesasa_bsa_validation.md) and in the automated CI artifacts. The analysis is descriptive: contact counts and BSA values must not be interpreted as binding affinity, energetic hotspots, antibody quality, or therapeutic performance. The two complexes have different antigens, epitopes, constructs, and crystallographic contexts, so their raw values are not directly rankable.

The geometric contact extraction has also been independently cross-checked against PDBe Arpeggio for both reference structures at the same 5.0 Å threshold; the residue-pair sets and atom-pair counts matched. This cross-check does not validate CDR annotation, BSA, chemical interaction classifications, or biological interpretation.

## Chemical interaction descriptors

The workflow screens candidate hydrogen bonds, salt bridges, and hydrophobic contacts using explicit atom definitions and distance cutoffs. The hydrogen-bond screen uses donor–acceptor heavy-atom distance only and does not validate donor–hydrogen–acceptor angles. These results are candidates, not confirmed chemical interactions or energetic measurements. Histidine protonation, solvent-mediated interactions, glycans, and other non-protein entities are not modeled.

## Input validation and upload limits

The Streamlit app accepts PDB uploads up to **25 MB** (also enforced by `.streamlit/config.toml`). PDB files downloaded from RCSB are subject to the same size limit and are read with a bounded read. RCSB identifiers must be four characters, beginning with a digit and followed by three alphanumeric characters. The case-study CLI applies the same PDB ID and chain-ID validation and rejects empty or oversized local PDB files. Uploaded filenames are sanitized before being used in generated download names. After parsing, the atom and residue limits (250,000 atoms and 25,000 residues) are checked on the first coordinate model, which is the only model analyzed. They are per-model limits, not aggregate limits across all models in a multi-model file; the 25 MB input cap still applies to the complete file.

## License

MIT
