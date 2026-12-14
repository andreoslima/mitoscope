# Release status and provenance

Public scientific preview v1.0, build 1.0.0-rc.1. Original private archive: 383,544 bytes, SHA-256 d3d5f9f960772cf42f0dadeaadd68975e25e1333a47c736b89b000f459f53bc9. This is not the checksum of the GitHub-generated ZIP.

Application, baseline, launcher, container definitions, requirements and tests were imported from the founder-supplied archive. Internal planning documents, private Git history bundle and raw internal logs were excluded. Public documentation and license are new; no scientific algorithm changes were made.

| Evidence | Status |
| --- | --- |
| Archive CRC and internal manifest | Verified |
| Python compile check | Passed |
| Automated tests | 15 passed in 8.59 s, Linux, synthetic/mocked inputs |
| Local functional test | Founder reports success |
| Full scientific parity and live NCBI in review environment | Not independently verified |
| Full Windows/Docker gate | Not independently verified |
| Security | Static scan for obvious credentials/private links; not exhaustive |
| Licensing | Metadata of 36 pinned Python distributions inspected; binary/image audit pending |

Run tests from repository root in a separate development environment with pinned dependencies plus pytest and httpx: `MITOSCOPE_DATA=/tmp/mitoscope-test-global OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m pytest -q tests/test_mitoscope.py`. Product deployment remains Docker-only.

Tests cover query parity, gene summaries, parsing and matrices, mocked partial recovery/resume, API upload and security checks, limits, PubMed mapping, cancellation, formula safety and image formats. Additional validation gaps include real NCBI, comprehensive alias/parameter parity, browser inspection and stress tests. Synthetic results are not biological findings.
