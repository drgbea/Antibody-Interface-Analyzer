# Dependency vulnerability scan

The dependency audit uses `pip-audit` against the fully installed, locked Python
environment. The workflow runs on relevant pull requests and pushes and every Monday.

## Initial scan and temporary exception

The first scan of the generated lockfile identified one advisory:

- Package: Pillow 13.0.0 (transitive dependency of Streamlit)
- Advisory: CVE-2026-137940 / GHSA-rr9w-vmjp-9cg9
- Affected versions: Pillow before 13.1.0
- Impact: a specific ImageMath integer division/modulo operation on a crafted mode-I
  image can terminate the process with a hardware exception.

**Remediation status as of 22 December 2026:** the advisory identifies 13.1.0 as the
fixed version, but the upstream Pillow release schedule lists 13.1.0 as unreleased and
planned for 2 January 2027. Therefore, a patched PyPI release is not yet available.
The project does not claim this finding is fixed.

The audit workflow temporarily ignores only this CVE using pip-audit's explicit
`--ignore-vuln CVE-2026-137940` option. All other known vulnerabilities continue to
fail the audit. The exception is justified by the narrow trigger: an application must
run Pillow ImageMath integer division/modulo on a specially crafted mode-I image using
a divisor of -1. This application accepts PDB/ENT files, does not call Pillow ImageMath,
and does not perform those operations on user-controlled images. This reduces exposure
in the current application, but does not make the vulnerable library version generally
safe.

**Follow-up:** remove the ignore as soon as Pillow 13.1.0 (or a vendor-confirmed fixed
release) is published and update the lockfile. Dependabot is configured to check the
Python lockfile weekly.

Advisory: https://github.com/advisories/GHSA-rr9w-vmjp-9cg9
Upstream release tracking: https://github.com/python-pillow/Pillow/issues/10276
