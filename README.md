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
- Gitleaks scans the full reachable Git history on pushes, pull requests, and weekly.
- Dependabot checks Python dependencies and GitHub Actions weekly.
- The ANARCII runtime network review and its offline regression test are documented in
  [security/anarcii_network_review.md](security/anarcii_network_review.md).


## Generate a PyMOL interface visualization

After running the case-study analysis, generate a PyMOL command script:

```bash
PYTHONPATH=. python scripts/generate_pymol_script.py \\
  --pdb 1N8Z.pdb \\
  --mapping results/automated/1N8Z/1N8Z_imgt_mapping.csv \\
  --contacts results/automated/1N8Z/1N8Z_contacts_with_cdr.csv \\
  --output results/automated/1N8Z/1N8Z_interface.pml \\
  --output-prefix results/automated/1N8Z/1N8Z \\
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

An optional, separate validation compares the project's Biopython Shrake–Rupley BSA calculation with RDKit's FreeSASA Lee–Richards implementation using matched atomic radii. See [the validation report](validation/freesasa_bsa_validation.md), the [standalone script](validation/validate_bsa_freesasa.py), and [optional dependencies](validation/requirements-freesasa.txt). The separate FreeSASA validation workflow runs on every pull request and can also be started manually; pushes trigger it when the validation files or workflow change. It remains separate from the application's required environment and main CI workflow.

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

### Parameter sensitivity

The automated workflow also repeats the contact analysis at 4.0, 5.0, and 6.0 Å and the BSA calculation at 100, 300, and 500 surface points per atom.

| Heavy-atom cutoff | Residue-pair contacts | Antibody residues | HER2 residues | Atom pairs |
|---:|---:|---:|---:|---:|
| 4.0 Å | 32 | 14 | 17 | 107 |
| 5.0 Å | 47 | 21 | 19 | 403 |
| 6.0 Å | 76 | 26 | 22 | 977 |

The increase is expected because a larger distance threshold includes additional residue pairs. It shows why contact counts must always be reported together with the cutoff.

| Surface points per atom | Interface BSA (Å²) | Change vs. previous sampling |
|---:|---:|---:|
| 100 | 728.29 | — |
| 300 | 721.24 | 0.97% |
| 500 | 719.43 | 0.25% |

The BSA estimate changes by about 0.25% between 300 and 500 points per atom, suggesting numerical stabilization at this resolution for this structure and these settings. This is a numerical convergence check, not experimental or biological validation.

These are descriptive geometric and surface-area measurements, not energetic measurements or evidence of binding affinity. The BSA excludes glycans and other non-protein entities. The CDR assignments are produced by AbNumber/ANARCII using IMGT numbering and IMGT CDR definitions; they remain dependent on the selected numbering convention and the correctness of mapping the sequence to the coordinate residues.

## Case study: adalimumab–TNFα (PDB 3WD5)

The automated case study uses author chain IDs L and H for the antibody light and heavy chains, respectively, and chain A for TNFα.

At a 5.0 Å heavy-atom distance cutoff, the successful automated run reported:

- 53 residue-pair contacts involving 23 antibody residues and 18 antigen residues.
- 445 atom pairs within the cutoff.
- Antibody-chain split: 34 residue-pair contacts for chain L and 19 for chain H.
- Protein-only interface BSA: 785.86 Å² (half the total buried area; Shrake–Rupley, 1.4 Å probe, 100 points per atom).

The cutoff sensitivity analysis reported 34, 53, and 87 residue-pair contacts at 4.0, 5.0, and 6.0 Å, respectively. The BSA estimates were 785.86, 789.09, and 787.76 Å² at 100, 300, and 500 surface points per atom. The change between 300 and 500 points was about 0.17%, indicating numerical stabilization for this structure and these settings, not biological validation.

## Cross-case descriptive summary

| PDB | Antibody–antigen | Residue-pair contacts (5 Å) | Antibody residues | Antigen residues | Atom pairs (5 Å) | Protein-only interface BSA (Å²) |
|---|---|---:|---:|---:|---:|---:|
| 1N8Z | Trastuzumab–HER2 | 47 | 21 | 19 | 403 | 728.29 |
| 3WD5 | Adalimumab–TNFα | 53 | 23 | 18 | 445 | 785.86 |

These values describe two different complexes and must not be interpreted as a comparison of antibody affinity, quality, or therapeutic performance. The antigens, epitopes, constructs, structures, and crystallographic contexts differ.

## Validation status

The GitHub Actions workflow installs the project dependencies, runs the unit-test suite, executes the automated 1N8Z and 3WD5 case studies, and uploads generated CSV, JSON, and PyMOL-script outputs as workflow artifacts. The status of the latest run is available in the repository's Actions tab.

Successful software tests establish that tested code paths execute as expected. They do not independently establish biological validity of every contact, CDR assignment, or BSA value. The case study is a reproducible software test and a worked structural example, not an independent experimental validation.

## Candidate chemical interaction descriptors

The workflow also exports `*_chemical_interactions.csv` and includes counts in the JSON summary. The current screening definitions are:

| Descriptor | Atom selection | Distance cutoff | Interpretation |
|---|---|---:|---|
| Hydrogen-bond candidate | Common backbone/side-chain donor N or O to acceptor N or O | 3.5 Å | Distance-only donor–acceptor candidate |
| Salt-bridge candidate | Arg/Lys side-chain N to Asp/Glu carboxylate O | 4.0 Å | Geometric proximity of oppositely charged groups |
| Hydrophobic contact | Selected hydrophobic side-chain carbon atoms | 4.5 Å | Nonpolar side-chain proximity |

**Important limitation:** the current hydrogen-bond screen does not validate donor–hydrogen–acceptor angles. Hydrogen atoms are excluded from the analysis even if they are present in the input PDB; the screen therefore always uses donor–acceptor heavy-atom distance only. These rows are reported as *candidates*, not confirmed hydrogen bonds. Histidine side-chain donor/acceptor atoms are excluded from the hydrogen-bond screen because the tautomer state is not assigned; side-chain protonation, alternate conformations, waters, glycans, and other non-protein entities are not modeled. Salt bridges and hydrophobic contacts are likewise distance-based classifications, not energies. Atom definitions are conservative and do not cover every possible interaction chemistry.

Chemical interactions are also mapped to IMGT CDR/framework regions and exported in `*_chemical_interactions_with_cdr.csv` and `*_chemical_interactions_by_cdr.csv`. The salt-bridge screen intentionally excludes neutral polar donors such as Asn/Gln/Ser/Thr/Tyr and excludes histidine because its protonation state is context-dependent.

These descriptors help inspect interface composition, but they must not be interpreted as binding free energy, affinity, specificity, or evidence that a designed antibody will work experimentally.

## Comparing the two case studies

After the individual analyses, `scripts/compare_case_studies.py` creates:

- `antibody_interface_comparison.csv/json`: geometric contacts, protein-only interface BSA, and candidate chemical-interaction counts for each complex.
- `cdr_contact_comparison.csv`: residue-pair contacts and unique antibody residues by IMGT region.
- `cdr_chemical_interaction_comparison.csv`: candidate chemical interactions attributed to IMGT CDR/framework regions.
- `residue_contribution_comparison.csv`: per-residue counts of distinct antigen partners, residue-pair contacts, atom pairs, minimum distance, and candidate chemical interactions.

The residue-level table is ordered by observed geometric contribution (number of distinct antigen partners, residue-pair contacts, atom pairs, then minimum distance). It is an exploratory prioritization aid, **not an energetic hotspot prediction**. A residue with many contacts is not necessarily a major contributor to binding free energy; solvent effects, desolvation, conformational entropy, side-chain rearrangement, and structural context are not captured.

The comparison is descriptive. Trastuzumab–HER2 and adalimumab–TNFα involve different antigens, epitopes, constructs, structures, and crystallographic contexts. Their raw contact or interaction counts cannot be used to rank antibody quality or affinity.

## Scientific scope and limitations

- This is a descriptive structural analysis tool, not a binding-affinity, developability, or therapeutic-performance predictor.
- A contact indicates spatial proximity only; it does not prove a favorable interaction or strong binding.
- CDR labels depend on the numbering scheme and CDR definition. This project uses IMGT through AbNumber/ANARCII.
- The analysis includes standard amino-acid residues only. Glycans and other non-protein entities are excluded.
- BSA depends on structure completeness and the chosen SASA calculation settings.
- Contact counts depend on the selected distance cutoff; conclusions should not rely on a single threshold.
- For disordered atoms with alternate locations, Bio.PDB uses its selected conformer (normally the highest-occupancy one); alternate conformers are not analyzed as an ensemble.

## License

MIT


## External literature cross-check: adalimumab–TNFα (3WD5)

A published structural and molecular-dynamics study of adalimumab bound to TNFα reports interface-associated residues for the crystallographic complex 3WD5. Its Table 3 identifies residues in HCDR2 (Thr52 and His57), HCDR3 (Tyr101, Ser103 and Ala105), LCDR1 (Gln27, Arg30, Asn31 and Tyr32), LCDR2 (Ala50 and Thr53), and LCDR3 (Tyr91, Asn92 and Arg93); it reports no HCDR1 residues in that table. The study also marks selected hydrogen-bond-associated residues.

This published residue list provides a **qualitative literature cross-check** for the regions highlighted by this project (including H2, H3, L1, L2 and L3). It is not a direct numerical validation of the software output: the study's residue-selection and interaction criteria are not demonstrated to be identical to this project's 5.0 Å heavy-atom contact definition and IMGT mapping. Residue numbering conventions and construct/coordinate mapping must also be reconciled before a residue-by-residue comparison. Therefore, agreement at the CDR-region level should be interpreted as consistency, not proof of correctness.

### Independent Arpeggio benchmark (completed)

The two deposited mmCIF structures were independently processed with PDBe Arpeggio 1.4.4. The comparison was restricted to direct protein–protein contacts between antibody chains A/B and antigen chain C for 1N8Z, and antibody chains L/H and antigen chain A for 3WD5. Water-mediated contacts and non-protein atoms were excluded. Applying the same 5.0 Å atom-distance threshold gave:

| PDB | Project residue pairs | Arpeggio residue pairs | Arpeggio atom pairs | Exact residue-pair set match |
|---|---:|---:|---:|---|
| 1N8Z | 47 | 47 | 403 | Yes |
| 3WD5 | 53 | 53 | 445 | Yes |

For both structures, the full set of antibody–antigen residue pairs from the project exactly matched the set reconstructed from Arpeggio atom-level output at 5.0 Å. The unique atom-pair counts also matched the project's reported atom-pair counts. This is a strong independent cross-check of the geometric contact extraction and chain selection for these two structures.

Arpeggio additionally assigns atom-level interaction labels (for example, hydrophobic, polar, ionic, aromatic, and hydrogen-bond categories) using its own atom typing and geometric rules. These labels are not expected to match the project's simpler distance-only candidate screens one-to-one. In particular, the project's hydrogen-bond candidates use donor–acceptor distance only and do not validate donor–hydrogen–acceptor angles. The Arpeggio comparison therefore validates the geometric contact sets, not the project's chemical classifications, CDR annotation, BSA calculation, or biological interpretation. As a concrete example, at 5.0 Å Arpeggio labels no direct antibody–antigen atom pairs as `hbond` in 1N8Z and one in 3WD5, whereas the project's permissive distance-only screen reports 7 and 10 hydrogen-bond candidates, respectively, in the latest automated run. This discrepancy is expected to flag the current screen as a broad candidate generator rather than a reliable hydrogen-bond assignment; donor–hydrogen–acceptor geometry and protonation should be considered before making chemical claims.

The reproducible comparison utility is `scripts/compare_arpeggio_benchmark.py`. Residue-pair matching uses author chain IDs, residue names, author sequence numbers, and insertion codes; null mmCIF insertion-code markers are normalized before comparison. After downloading and extracting the two Arpeggio workflow artifacts and the standard case-study artifact, arrange the files as follows:

```
benchmark/
  project/
    1N8Z/1N8Z_contacts_5A.csv
    3WD5/3WD5_contacts_5A.csv
  arpeggio/
    1N8Z/1N8Z.json
    3WD5/3WD5.json
```

Then run:

```bash
python scripts/compare_arpeggio_benchmark.py \
  --project-root benchmark/project \
  --arpeggio-root benchmark/arpeggio \
  --output benchmark/arpeggio_comparison.json
```

The GitHub Actions run and its downloadable outputs are available at:
https://github.com/drgbea/Antibody-Interface-Analyzer/actions/runs/50630538906

### AppA methodological comparison (scope and limitations)

AppA defines interface contact residues using two conditions: a change in solvent-accessible area upon complex formation and proximity within 6 Å of the opposing interface. This differs from the present tool's primary contact definition, which identifies residue pairs from a 5 Å heavy-atom distance cutoff without requiring a minimum per-residue SASA change. Therefore, AppA contact-residue lists should not be expected to match the project's residue-pair list exactly.

The published AppA methods also use different chemical-interaction criteria: hydrogen bonds require a donor–hydrogen–acceptor angle above 120° and donor–acceptor distance below 3.5 Å; hydrophobic contacts use non-polar side-chain groups from nine specified amino-acid types with a 5 Å cutoff; ionic interactions include Arg, Lys, and His and use a 6 Å cutoff. These definitions differ from this project's deliberately simpler distance-based candidate screens. In particular, the current project does not assign histidine protonation and does not validate hydrogen-bond angles.

The AppA server and its published methods were reviewed as an external methodological reference, but no direct AppA output for 1N8Z or 3WD5 has been obtained in this benchmark. Accordingly, this section is **not** presented as a completed numerical validation. A valid future comparison would need to submit the same coordinate files and chain selections to AppA, retrieve its residue-level outputs, and reconcile residue numbering and its SASA/proximity criteria before comparing results.

Method source: Nguyen et al., *Nucleic Acids Research* (2019), AppA Methods, https://doi.org/10.1093/nar/gkz358; https://mspc.bii.a-star.edu.sg/minhn/methods_appa.html.

**References**

- Anti-TNF Alpha Antibody Humira with pH-dependent Binding Characteristics: a constant-pH Molecular Dynamics, Gaussian Accelerated Molecular Dynamics, and In Vitro Study. *Biomolecules* (2021), Table 3. https://doi.org/10.3390/biom11020334
- AppA: a web server for analysis, comparison, and visualization of contact residues and interfacial waters of antibody–antigen structures and models. *Nucleic Acids Research* (2019). https://doi.org/10.1093/nar/gkz358


## Input validation and upload limits

The Streamlit app accepts PDB uploads up to **25 MB** (also enforced by `.streamlit/config.toml`). PDB files downloaded from RCSB are subject to the same size limit and are read with a bounded read. RCSB identifiers must be four characters, beginning with a digit and followed by three alphanumeric characters. The case-study CLI applies the same PDB ID and chain-ID validation and rejects empty or oversized local PDB files. Uploaded filenames are sanitized before being used in generated download names. After parsing, the atom and residue limits (250,000 atoms and 25,000 residues) are checked on the first coordinate model, which is the only model analyzed. They are per-model limits, not aggregate limits across all models in a multi-model file; the 25 MB input cap still applies to the complete file. These checks reduce accidental misuse and resource-exhaustion risk; they do not replace validation of the scientific content or structure quality of a PDB file.
