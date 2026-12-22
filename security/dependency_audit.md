# Dependency vulnerability scan

The dependency audit uses `pip-audit` against the fully installed, locked Python
environment. The workflow runs on relevant pull requests and pushes and every Monday.

## Initial scan and remediation

The first scan of the generated lockfile identified one advisory:

- Package: Pillow 13.0.0 (transitive dependency of Streamlit)
- Advisory: CVE-2026-137940 / GHSA-rr9w-vmjp-9cg9
- Affected versions: Pillow before 13.1.0
- Impact: a specific ImageMath integer division/modulo operation on a crafted mode-I
  image can terminate the process with a hardware exception.
- Remediation: add an explicit project constraint `pillow>=13.1.0,<14`, regenerate
  `uv.lock`, and keep the pip compatibility requirements aligned.

The issue is a dependency-level availability vulnerability. This application does not
currently call Pillow's ImageMath operations, but pinning the patched release removes
the vulnerable version from the resolved environment.

The audit workflow must pass on the final PR commit before merge. Future advisories are
expected to fail the workflow until the affected dependency is upgraded or an explicit,
reviewed exception is documented.

Advisory: https://github.com/advisories/GHSA-rr9w-vmjp-9cg9
