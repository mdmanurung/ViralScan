# Maintainer readiness checklist

**Draft for maintainer fill-in (PLAN `REL-24`; grill session 2, Q1-Q18).**
Unchecked fields are unresolved. This draft grants no publishing authority,
reserves no identifier and makes no new support or response-time promise.
Record the owner, decision date and evidence link for each completed item.

## Identity and contacts (`REL-15`, `MS-04`)

- [x] Final software authors and citation order: Emma Vonk (1st), Mikhael D. Manurung (2nd), approved 2026-12-19
- [x] Licence holder and approved licence text: `Copyright (c) 2025-2026 Leiden University Medical Centre` (MIT), approved 2026-12-19
- [x] Maintainer name and public contact: Mikhael D. Manurung (`m.d.manurung@lumc.nl`), approved 2026-12-19
- [x] Target publication venue and package naming decision (`PUB-READY-PHASE0-1`, approved 2026-12-30): target venue *NAR Genomics and Bioinformatics*; retain `ViralScan` package name with explicit disambiguation from `huangyh09/ViralScan` (Ban et al., *Brain* 2024, `doi:10.1093/brain/awad304`) in `README.md`, `docs/index.md`, and `CITATION.cff`
- [ ] Author ORCIDs, affiliations and CRediT roles: affiliations set to LUMC; ORCIDs & CRediT roles deferred to manuscript (`MS-04`)
- [ ] Funding, conflicts, acknowledgments, ethics/consent and data-access wording: deferred to manuscript (`MS-04`)

Update [CITATION.cff](CITATION.cff), [pyproject.toml](pyproject.toml) and
[LICENSE](LICENSE) only after the factual text is approved. Private dataset
results remain excluded unless their access and publication requirements are met.

## Repository and publishing settings (`RC-02`, `REL-14`)

- [x] `main` branch protection and required CI checks verified by repository owner: configured 2026-12-19 (11 always-running CI contexts, PR required with `required_approving_review_count: 0`, `enforce_admins: true`, `allow_force_pushes: false`, `allow_deletions: false`, `delete_branch_on_merge: true`)
- [x] Protected `testpypi` and `pypi` environments, reviewers and permitted deployment refs: configured 2026-12-19 (`testpypi` restricted to `v[0-9]*` tags; `pypi` requires reviewer `mdmanurung` and `v[0-9]*` tags)
  - Settings, Environments, New environment: `testpypi` (no reviewers; deployment branches and tags: `v[0-9]*`) and `pypi`
    (Required reviewers: you; deployment tags: `v[0-9]*`). The `container` and `publish` jobs both use the environment, so
    the `pypi` approval comes before the stable image push and before the upload.
  - TestPyPI and PyPI, Publishing, add a pending trusted publisher: owner `mdmanurung`, repository `ViralScan`,
    workflow `release.yml`, environment `testpypi` (on TestPyPI) or `pypi` (on PyPI).
- [ ] Trusted Publisher owner/repository/workflow/environment registered with TestPyPI and PyPI: `<evidence>`
- [x] GHCR, GitHub release and public artifact-hosting permissions approved: `default_workflow_permissions: read`, explicit per-job scopes in `.github/workflows/release.yml` (verified 2026-12-19)

Record settings and links only; never paste tokens or other secrets here.
The [release workflow](.github/workflows/release.yml) declarations do not configure
service accounts or required reviewers. No `v[0-9]*` tags before the RC gates pass.

## Support and reference policies (`OPS-01`, `OPS-02`, `REL-11`)

- [x] Supported versions and support window approved: latest stable 1.x (`OPS-01`, approved 2026-11-04 as "latest stable 3.x"; line renamed to 1.0, `RENAME-1.0-01`)
- [x] Private security contact, triage/fix targets and existing response policy reviewed: `m.d.manurung@lumc.nl`, 7d triage / 90d fix (`OPS-01`, finalized 2026-12-19)
- [x] Reference review cadence and responsible maintainer approved: 6 months (`OPS-02`, 2026-12-12); source licences reviewed (`REF-05`, 2026-12-19)
- [x] Weekly lock-audit reviewer and evidence-review route assigned: Mikhael D. Manurung (`m.d.manurung@lumc.nl`, 2026-12-19)
- [x] Vulnerability exceptions or supported-Python decision documented per affected pin: `security/reviewed_exceptions.yaml` and `.grype.yaml` signed off 2026-12-19 (`REL-11`); `environment.explicit.txt` re-solved 2026-12-31 (`curl 8.24.0`, `libcurl 8.24.0`, `numcodecs 0.16.6`, `krb5 1.22.5`, `setuptools 84.2.1`, `tornado 6.6.2`), `Dockerfile` base Python pinned `>=3.14.11,<3.15` (dropping `CVE-2026-119170`), and `.grype.yaml` updated with owner-approved exception for unreachable `docutils 0.22.4` (`GHSA-c3cf-rq9c-2hg9`, pinned `<0.23` by `snakemake-minimal`, review by `2027-03-01`); unused direct `seaborn` (`packaging-4`) and `scanpydoc` removed from package/docs specs and `uv.lock` refreshed (2026-12-31)

Review [release policy](docs/release_policy.md),
[SECURITY.md](SECURITY.md)
and [SUPPORT.md](SUPPORT.md) together. Their draft placeholders remain unresolved
until approval. The [weekly audit](.github/workflows/lock-audit.yml) reports findings
without blocking CI or release; failed/skipped scans require review and are not
clean results. It changes no lock pins. Conda OSV matches are approximate;
release OCI scanning remains a separate gate.

## Candidate and archives (`RC-01`–`RC-05`, `STB-02`)

- [ ] Exact reviewed main SHA and RC-gate receipts: `<SHA and evidence>` (post-`API-SIMPLIFY-01` verification on `main` @ `548b09ac`, recorded in `PLAN.md` `DOCS-E2E-REFRESH-01`: 12/12 GitHub CI green on PR #367; 91/91 local integration/E2E tests across all 15 `tests/integration/` suites + `test_bulk.py` with 0 missing-tool skips and 16/16 byte-identical `golden/tiny_run.json` digests; fresh-venv wheel smoke + `ViralScan-install-skills` + `viralscan demo` 16/16 digests; live multi-modality CLI + Python API E2E on paired/single-end bulk Influenza A + mock and Drop-seq Ebolavirus + `rerun multimap`; 131/131 docs-drift/consistency tests + 6/6 `nbmake` vignettes; final candidate SHA sign-off remains owner-only)
- [ ] External laboratories, contacts and tester-packet owner (`RC-04`): `<fill in>`
- [ ] Testers receive a pinned-commit installation reference before release artifacts exist: `<SHA and packet>`
- [ ] Zenodo archival DOIs reserved and minted (3 separate records):
  - [ ] Software archive DOI (`CITATION.cff` / Zenodo GitHub bridge)
  - [ ] Reference panel archive DOI (`REF-11`, 393-virus GTF corpus + Q77 `combined.fa + genome.fa` prebuilt panel index)
  - [ ] Reproducibility & planted-truth benchmark archive DOI (`ViralScan-reproducibility`, G3 + G5 receipts)
- [ ] Bioconda recipe submission (`STB-04`, fill PyPI sdist SHA-256 in `conda-recipe/meta.yaml` after stable `v1.0.0` upload)
- [ ] Planted-truth validation (G5) and pre-registered benchmark sign-off (G3) closed in `ViralScan-reproducibility` (lifts `defaults_status: "provisional"`)

Use [PLAN.md](PLAN.md) as the gate and status authority. DOI reservation, archive
publication, credentials, tester recruitment and final sign-off remain maintainer
work. Completing this draft alone does not qualify a release or scientific claim.
