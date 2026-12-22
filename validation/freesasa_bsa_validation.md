# Independent BSA validation with FreeSASA

## Scope

The buried surface area (BSA) implementation in `src/bsa.py` was compared with the independent FreeSASA implementation exposed by RDKit's `rdFreeSASA` module. The comparison uses the same PDB structures, chain selections, standard-amino-acid filter, heavy atoms only, and probe radius (1.4 Å).

This is a numerical validation of the SASA/BSA calculation. It does not validate biological relevance of the crystallographic interface or energetic binding affinity.

## Inputs and chain selections

| Complex | Antibody chains | Antigen chain | Standard amino-acid residues (Ab + Ag) | Heavy atoms (Ab + Ag) |
|---|---|---|---:|---:|
| 1N8Z, trastuzumab–HER2 | A, B | C | 434 + 581 | 3,287 + 4,491 |
| 3WD5, adalimumab–TNFα | L, H | A | 427 + 152 | 3,245 + 1,187 |

PDB input SHA-256:
- 1N8Z: `ed934d36503335c6764b08880f9e50933d99eb13b9bf145339cfcaee150eb21e`
- 3WD5: `fae6eee1b06b8cba0a466280dbc32563efaa54ec639afd921cb610d17debd216`

Only standard amino-acid residues and non-hydrogen atoms were retained. Non-protein entities (including glycans, waters, ions, and ligands) were excluded, matching the stated scope of the project.

## Matched-radii comparison

The project calculates SASA with Biopython's Shrake–Rupley implementation (`n_points=500`, probe radius 1.4 Å). For the independent calculation, FreeSASA used the Lee–Richards algorithm, probe radius 1.4 Å, and the same atomic radii as Biopython's `ATOMIC_RADII` table (C 1.70, N 1.55, O 1.52, S 1.80 Å, with the corresponding table values for any other retained element).

For both implementations:

`total buried area = SASA(antibody) + SASA(antigen) - SASA(complex)`

`interface BSA = total buried area / 2`

| Complex | Biopython Shrake–Rupley BSA (Å²) | FreeSASA Lee–Richards BSA (Å²) | Difference (Å²) | Difference (%) |
|---|---:|---:|---:|---:|
| 1N8Z | 719.43 | 721.51 | +2.08 | +0.29% |
| 3WD5 | 787.76 | 786.93 | −0.83 | −0.11% |

The two independent surface-area algorithms agree within 0.3% for both complexes when the atom radii and structural selections are matched. This supports the numerical implementation of the project's BSA calculation.

## FreeSASA classifier sensitivity

FreeSASA also provides standard atom-radius classifiers. Using FreeSASA's Lee–Richards algorithm and probe radius 1.4 Å, the resulting interface BSA values were:

| FreeSASA classifier | 1N8Z (Å²) | 3WD5 (Å²) |
|---|---:|---:|
| Protor (RDKit wrapper default) | 732.11 | 805.34 |
| NACCESS | 722.90 | 798.72 |
| OONS | 719.93 | 802.50 |

These values differ because the classifiers assign different atomic radii. They should not be interpreted as disagreement in the BSA formula. The matched-radii comparison above is the appropriate like-for-like algorithm check.

## Software and interpretation

- Biopython 1.86; Shrake–Rupley, 500 sphere points, probe radius 1.4 Å.
- RDKit 2025.09.4 `rdFreeSASA` binding to FreeSASA; Lee–Richards algorithm, probe radius 1.4 Å.
- FreeSASA calculations classified all retained atoms in both complexes; no retained atom was left unclassified.

The result validates the numerical BSA calculation for these two selected structures and chain assignments. It does not establish that the chosen chains represent every biological component, and the calculated BSA remains limited to the resolved standard-amino-acid atoms in the supplied PDB files.


## Reproducing the matched-radii comparison

The standalone script `validation/validate_bsa_freesasa.py` reproduces the matched-radii calculation from the local PDB files. It uses Biopython 1.86 for parsing and Shrake–Rupley SASA, and RDKit 2025.09.4's `rdFreeSASA` binding for the independent Lee–Richards calculation. The RDKit molecule is built directly from the selected heavy-atom coordinates; no hydrogens or bonds are added. Both methods use Biopython's element-based `ATOMIC_RADII` values.

Install the optional dependencies in a separate environment (these are not required by the Streamlit app):

```bash
python -m pip install -r validation/requirements-freesasa.txt
```

Download the PDB coordinate files from RCSB and run:

```bash
python validation/validate_bsa_freesasa.py \
  --pdb 1N8Z.pdb --antibody-chains A,B --antigen-chain C \
  --expected-sha256 ed934d36503335c6764b08880f9e50933d99eb13b9bf145339cfcaee150eb21e \
  --output 1N8Z_bsa_validation.json

python validation/validate_bsa_freesasa.py \
  --pdb 3WD5.pdb --antibody-chains L,H --antigen-chain A \
  --expected-sha256 fae6eee1b06b8cba0a466280dbc32563efaa54ec639afd921cb610d17debd216 \
  --output 3WD5_bsa_validation.json
```

The optional GitHub Actions workflow `freesasa-validation.yml` runs the same two checks and uploads JSON outputs as an artifact. It is separate from the main CI workflow, so RDKit/FreeSASA do not become dependencies of the application or its standard tests.

The script and workflow are provided as the reproducibility path for the reported comparison. The numerical values in the tables above remain the previously recorded validation results; they should only be described as freshly reproduced by this script after a successful run of the optional workflow.


## Automated reproduction status

The standalone script was executed successfully for both structures in GitHub Actions on 22 December 2026. The workflow used the SHA-256-verified RCSB PDB inputs and uploaded the machine-readable results as the `freesasa-bsa-validation` artifact.

| Complex | Biopython BSA (Å²) | RDKit/FreeSASA BSA (Å²) | Difference (Å²) | Difference (%) |
|---|---:|---:|---:|---:|
| 1N8Z | 719.43 | 721.51 | +2.08 | +0.289 |
| 3WD5 | 787.76 | 786.93 | −0.83 | −0.106 |

The Biopython values reproduce the 500-point reference values reported above. The small differences from FreeSASA are consistent with the different numerical surface-area algorithms (Shrake–Rupley versus Lee–Richards), with matched atom radii and probe radius.

Successful run: [FreeSASA BSA validation workflow](https://github.com/drgbea/Antibody-Interface-Analyzer/actions/runs/51032216252). The uploaded artifact contains the full JSON outputs for both complexes.
