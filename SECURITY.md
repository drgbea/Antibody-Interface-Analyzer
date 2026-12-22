# Security notes

## Dependency vulnerability exception

The CI dependency audit currently has one narrowly scoped exception:

- **CVE-2026-137940 (Pillow)** — the GitHub Advisory Database describes an integer-overflow denial-of-service condition in Pillow's ImageMath integer division/modulo operators. The advisory was published on 22 December 2026 and does not currently list an upstream fixed release. The project does not call Pillow's ImageMath API and does not use Pillow to parse uploaded PDB structures; Pillow is present as a transitive dependency of the Streamlit environment.
- CI runs `pip-audit` against the application requirements and ignores only this CVE until an upstream fixed Pillow release is available. The exception must be removed as soon as the dependency resolver can install a fixed release.

This exception is not a claim that Pillow is vulnerability-free. The dependency audit must be reviewed after dependency updates.
