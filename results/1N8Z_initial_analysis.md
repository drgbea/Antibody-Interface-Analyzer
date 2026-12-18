# 1N8Z antibody–antigen interface: initial contact analysis

## Input and chain assignment
- Input: `1N8Z.pdb`, supplied for this analysis.
- PDB title: extracellular domain of human HER2 complexed with Herceptin Fab.
- Resolution stated in the PDB header: 2.52 Å.
- Chain A: Herceptin Fab light chain.
- Chain B: Herceptin Fab heavy chain.
- Chain C: human HER2 extracellular domain.

## Method
The Antibody Interface Analyzer contact routine was applied to chains A and B against chain C.
A contact is defined as a residue pair with at least one pair of non-hydrogen protein atoms at a distance <= 5.0 Å.
Water, NAG, sulfate and other non-standard residues are excluded by the current implementation.
The atom-pair count is the number of heavy-atom pairs within the cutoff, not the number of unique interactions or bonds.

## Results at 5.0 Å
- Residue-pair contacts: 47
- Unique antibody residues involved: 21 (11 in light chain A; 10 in heavy chain B)
- Unique HER2 residues involved: 19
- Heavy-atom pairs within cutoff: 403
- Residue-pair contacts from light chain A: 22
- Residue-pair contacts from heavy chain B: 25

The HER2 contact residues observed in this analysis are concentrated in the C-terminal region of the coordinate numbering (residues 557–605).

## Cutoff sensitivity
| Heavy-atom cutoff | Residue-pair contacts | Antibody residues | HER2 residues | Atom pairs |
|---:|---:|---:|---:|---:|
| 4.0 Å | 32 | 14 | 17 | 107 |
| 5.0 Å | 47 | 21 | 19 | 403 |
| 6.0 Å | 76 | 26 | 22 | 977 |

## Structure completeness
The PDB header lists 26 HER2 residues as missing from the experimental model:
C:102–110, C:303–305, C:361–364 and C:581–590.
The coordinate model contains 581 standard amino-acid residues in chain C, versus 607 residues in its SEQRES record.
Chains A and B contain 214 and 220 standard amino-acid residues, respectively.
The current contact analysis can only detect contacts involving atoms present in the coordinate model.

## Interpretation and limitations
This is a geometric proximity analysis, not an energetic or affinity calculation. A larger contact count does not establish stronger binding, favorable chemistry, specificity or therapeutic performance.
The current version does not assign IMGT numbering and therefore does not yet classify contacts by CDR versus framework. PDB residue labels in the CSV are coordinate/author residue labels.
The analysis excludes glycans and other non-protein entities. It does not account for unresolved residues, protonation states, hydrogen bonds, electrostatics, solvation or conformational dynamics.

## Next validation steps
1. Inspect the interface in PyMOL and confirm that the selected chains and contact region are structurally plausible.
2. Map antibody residues to IMGT numbering before reporting CDR-specific contributions.
3. Consider adding SASA/BSA only after validating the contact analysis and documenting the BSA convention.
