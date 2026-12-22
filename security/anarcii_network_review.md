# ANARCII runtime network review

**Reviewed package:** `anarcii==2.0.8` (the version pinned by this project).

**Upstream source reviewed:** Oxford Protein Informatics Group, ANARCII release commit
`e0d8f192f5a861e03a50918f114d0f5735e42333`:
- `src/anarcii/inference/model_loader.py`
- `src/anarcii/classifii/__init__.py`
- `src/anarcii/pipeline/__init__.py`
- `pyproject.toml`

## Findings

- ANARCII loads its model parameter JSON and `.pt` weights from package resources using
  `importlib.resources.files("anarcii.models")`; the classifier weights are loaded from
  files adjacent to the installed package. The reviewed inference path does not fetch
  model weights from a remote host at runtime.
- Model weights are loaded with `torch.load(..., weights_only=True)`.
- The reviewed runtime modules do not import or call HTTP clients, `urllib`, sockets,
  or other network APIs. Sequence input is passed to the local inference pipeline.
- The package does publish a separate hosted web tool. This application does not call
  that web service; it uses the Python package.
- Installing/updating ANARCII still requires downloading its distribution and
  dependencies from the configured Python package index. This is installation-time
  network traffic, not sequence upload during local numbering.

## Runtime regression check

`tests/test_anarcii_offline.py` runs an actual trastuzumab variable-domain numbering
operation while blocking Python socket connection methods. The main CI executes this
test, so a future runtime network attempt through those methods fails the test.

## Scope and limitations

This is a source review of the pinned release plus a runtime regression test. It is not
a formal audit of every transitive dependency, native library, operating-system
facility, or future ANARCII release. The socket test blocks Python's standard socket
connection entry points; it is not a complete OS-level network sandbox. Re-review this
report whenever the ANARCII version changes.
