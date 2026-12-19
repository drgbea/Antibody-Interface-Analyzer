# 1N8Z: trastuzumab–HER2 interface analysis

## Scope and structure

This report summarizes the automated analysis of PDB **1N8Z**, the trastuzumab Fab–HER2 complex. The pipeline uses chain A as the antibody light chain, chain B as the antibody heavy chain, and chain C as HER2.

The analysis is restricted to standard amino-acid residues and non-hydrogen atoms. Glycans, waters, ions, and other non-protein entities are excluded. The contact analysis uses a 5.0 Å heavy-atom distance cutoff. Antibody variable-domain numbering and CDR assignment are performed with AbNumber/ANARCII using IMGT numbering and IMGT CDR definitions.

## Geometric contacts

The automated run reported:

- **47 residue-pair contacts**.
- **21 distinct antibody residues** and **19 distinct HER2 residues** involved.
- **403 atom pairs** within the 5.0 Å cutoff.
- Chain A (light): 22 residue-pair contacts.
- Chain B (heavy): 25 residue-pair contacts.

A residue-pair contact is counted when at least one heavy-atom pair is within the cutoff. These counts describe spatial proximity; they do not measure interaction energy or binding affinity.

## CDR and framework contribution

The automated IMGT mapping assigned the 21 contacting antibody residues as follows:

| Region | Unique antibody residues | Residue-pair contacts |
|---|---:|---:|
| CDR-H1 | 1 | 2 |
| CDR-H2 | 3 | 4 |
| CDR-H3 | 4 | 12 |
| CDR-L1 | 4 | 9 |
| CDR-L2 | 1 | 1 |
| CDR-L3 | 4 | 8 |
| Framework | 4 | 11 |
| **Total** | **21** | **47** |

Overall, 17/21 distinct contacting antibody residues (81.0%) are assigned to CDRs and 4/21 (19.0%) to framework. CDR-H3 has the largest number of residue-pair contacts in this analysis (12), followed by CDR-L1 (9) and CDR-L3 (8).

The four framework contact residues are:
- Light chain A: TYR 49 and PHE 53.
- Heavy chain B: ARG 50 and ARG 59.

These values are specific to the IMGT definition and the 5.0 Å cutoff. They should not be interpreted as energetic contributions or as proof that one CDR is functionally more important than another.

## Buried surface area

SASA was calculated using Biopython Shrake–Rupley with a 1.4 Å solvent probe and 100 surface points per atom. Only standard amino-acid residues in chains A/B and C were included.

| Quantity | Area (Å²) |
|---|---:|
| Antibody SASA (A+B, isolated) | 19,267.35 |
| HER2 SASA (C, isolated) | 29,630.26 |
| Complex protein SASA (A+B+C) | 47,441.02 |
| Total buried area | 1,456.59 |
| Interface BSA (half total buried area) | **728.29** |

The calculation follows:

`total buried area = SASA(antibody) + SASA(HER2) - SASA(complex)`

`interface BSA = total buried area / 2`

The reported interface BSA is therefore the per-interface convention for this two-partner complex. It is not a binding free energy and cannot be used alone to infer affinity. The result depends on the resolved coordinates, atom selection, missing residues, probe radius, and surface sampling resolution. Residues excluded from the protein-only analysis are also excluded before SASA calculation, so they cannot occlude the included protein surface. Glycans are excluded, so this is a protein-only interface area.

## Parameter sensitivity and numerical convergence

The automated workflow repeated the heavy-atom contact analysis at three distance cutoffs:

| Cutoff | Residue-pair contacts | Antibody residues | HER2 residues | Atom pairs |
|---:|---:|---:|---:|---:|
| 4.0 Å | 32 | 14 | 17 | 107 |
| 5.0 Å | 47 | 21 | 19 | 403 |
| 6.0 Å | 76 | 26 | 22 | 977 |

The number of contacts increases with the cutoff because more spatially distant atom pairs are included. Thus, the 47 residue-pair contacts at 5.0 Å should always be interpreted with the threshold stated; they are not an intrinsic, parameter-independent property of the complex.

The BSA calculation was repeated with increasing Shrake–Rupley surface sampling:

| Points per atom | Interface BSA (Å²) | Absolute change vs. previous setting |
|---:|---:|---:|
| 100 | 728.29 | — |
| 300 | 721.24 | 0.97% |
| 500 | 719.43 | 0.25% |

The difference between 300 and 500 points per atom is approximately 0.25%, suggesting that the estimate is numerically stabilizing for this structure and these settings. This does not establish biological validity or eliminate uncertainty due to structure resolution, missing residues, atom selection, or the chosen SASA method.

## Reproducibility and software validation

The case study is run by `scripts/analyze_case_study.py`. The latest successful GitHub Actions run (19 December 2026) passed **24 unit tests**, completed the 1N8Z contact/CDR/BSA workflow, and uploaded the generated CSV and JSON outputs.

The automated outputs include:
- `1N8Z_contacts_5A.csv`
- `1N8Z_contacts_with_cdr.csv`
- `1N8Z_imgt_mapping.csv`
- `1N8Z_cdr_summary.csv`
- `1N8Z_summary.json`
- `1N8Z_cutoff_sensitivity.csv`
- `1N8Z_bsa_convergence.csv`
- `1N8Z_contacts_4p0A.csv` and `1N8Z_contacts_6p0A.csv`

Passing software tests confirms execution of the tested code paths. It does not independently validate the biological interpretation of the interface, the experimental completeness of the structure, or the general accuracy of CDR mapping across antibody structures.

## Limitations and next validation steps

1. **CDR mapping:** the pipeline maps the variable-domain sequence returned by AbNumber/ANARCII back to coordinate residues by sequence alignment. The automated 1N8Z output identifies chain A as kappa (K) and chain B as heavy (H), and maps 107 and 120 variable-domain residues, respectively. This is a useful internal consistency check, but broader validation should compare mappings against an independently curated antibody numbering reference and test additional antibodies with different insertions and unresolved loops.
2. **Cutoff sensitivity:** the automated 4.0/5.0/6.0 Å analysis quantifies how contact counts change with the threshold. Residue-level conclusions should be checked across cutoffs rather than inferred from one value alone.
3. **BSA convergence:** the 300-to-500 point estimate changes by approximately 0.25% in this case study. This supports numerical stability at the tested resolution, but further parameter and structure-level checks remain relevant.
4. **Structure completeness:** inspect missing residues, alternate conformations, insertion codes, and biological assembly selection before interpreting the structure.
5. **Glycosylation:** this implementation intentionally excludes glycans. A future glycan-aware mode would require explicit atom/residue selection and a documented treatment of glycan contributions.

## Primary structure reference

Cho H-S et al. (2003). *Structure of the extracellular region of HER2 alone and in complex with the Herceptin Fab*. Nature 421, 756–760. PDB: 1N8Z.
- RCSB entry: https://www.rcsb.org/structure/1N8Z
- PDB coordinates: https://files.rcsb.org/download/1N8Z.pdb
