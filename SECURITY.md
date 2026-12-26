# Security notes

## Dependency vulnerability exception

The CI dependency audit currently has one narrowly scoped exception:

- **CVE-2026-137940 (Pillow)** — the advisory describes an integer-overflow denial-of-service condition in Pillow ImageMath integer division/modulo operators. The project does not call Pillow's ImageMath API and does not use Pillow to parse uploaded PDB structures; Pillow is present as a transitive dependency of the Streamlit environment. The exception must be reviewed after dependency updates and removed as soon as the resolved dependency is no longer affected.

CI runs `pip-audit` against both the application and development lock files and ignores only this CVE. This exception is not a claim that Pillow is vulnerability-free.
