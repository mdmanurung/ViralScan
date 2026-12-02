# Owner steps for the b1 tag, pre-filled (2026-12-01)

> Status update 2026-12-02: `docs/plans/2026-12-02-owner-packets.md` holds the current commands and counts. Since this page was written, #280 and #282 bumped `uv.lock`, and `security/reviewed_exceptions.yaml` now has 7 entries (5 on `uv.lock` for the Python 3.10 branch and below Python 3.11.5), so the table below shows the earlier 8-entry state. #277 is merged.

Every section below is a draft for the owner. Nothing here is signed, pushed or published. Text in `<angle brackets>` is for the owner to fill. An agent prepared this page from `CITATION.cff`, `pyproject.toml`, `git shortlog` of both repos, `security/reviewed_exceptions.yaml`, `.grype.yaml`, `.github/workflows/release.yml` and `.github/workflows/image-audit.yml` at `origin/main` `6b6ede32`.

## Authors (REL-15) — candidate, needs user confirmation

What the files say today:

- `CITATION.cff` lists one author, Emma Vonk (LUMC, `emma.vonk@hotmail.nl`). `preferred-citation` repeats her without the email. `pyproject.toml` lists the same single author.
- `LICENSE` reads `Copyright (c) 2025 ViralScan`. "ViralScan" is not a legal person.
- No ORCID appears anywhere in either repo. `CITATION.cff` has no `date-released`.

Commit counts on `origin/main` (not a measure of credit):

| person | package repo | repro repo | span, package repo |
|---|---|---|---|
| Mikhael D. Manurung (git names `mdmanurung`, `Mikhael D. Manurung`; emails `mikhael.manurung@gmail.com`, `m.d.manurung@lumc.nl`, one GitHub noreply) | 1,775 | 1,290 | through 2026-12-01 |
| Emma Vonk (git names `Emma Vonk`, `Vonk`; one GitHub noreply, eight `eevonk@...researchlumc.nl` host addresses) | 21 | 0 | 2025-09-01 to 2026-02-11 |

Excluded as non-persons: `Claude <noreply@anthropic.com>` (5 package, 3 repro) and `Biomni <biomni@localhost>` (2 each). The repro repo has no Vonk commits.

Candidate list, for the owner to confirm, reorder or replace:

```yaml
authors:
  - family-names: Manurung
    given-names: Mikhael D.
    email: <public contact; mikhael.manurung@gmail.com or m.d.manurung@lumc.nl>
    affiliation: <confirm; the lumc.nl address suggests Leiden University Medical Centre>
    orcid: https://orcid.org/<0000-0000-0000-0000>
  - family-names: Vonk
    given-names: Emma
    email: emma.vonk@hotmail.nl
    affiliation: Leiden University Medical Centre (LUMC)
    orcid: https://orcid.org/<0000-0000-0000-0000>
```

Decisions the owner must make:

1. Who is an author, and in which order. The order above is a placeholder: the 2.x author is first in the current files, the main developer by commits is second. Citation order is fixed after the first public tag.
2. Whether Emma Vonk's affiliation and email stay as they are, and whether she approves the list.
3. The licence holder line for `LICENSE` (now `ViralScan`): a named person or institution. The MIT text itself is unchanged by this.
4. CRediT roles, funding, conflicts and ethics wording (`MAINTAINER_CHECKLIST.md`, "Identity and contacts").
5. `date-released` for `CITATION.cff` (set at tag time).

After approval an agent edits `CITATION.cff` (both `authors` blocks), `pyproject.toml` `authors` and `LICENSE` in one commit, then runs `python scripts/check_versions.py --tag v3.0.0b1`.

## Vulnerability exceptions (REL-11) — draft sign-off text

Scope of the two files:

- `security/reviewed_exceptions.yaml` holds 8 OSV entries, all `status: pending maintainer review`. A pending entry silences nothing; the audit only labels it. An entry silences its ids once `status: reviewed` and `reviewer`, `reviewed_on` and `review_by` are filled.
- `.grype.yaml` holds 9 grype ignores: krb5 (5), gcc (3), python (1). They gate the product image in `release.yml` and `image-audit.yml`.

Facts found while drafting (OSV API read on 2026-12-01; severity is OSV's own label):

- **A fixed version exists today for all eight OSV entries.** A bump may be better than an exception. `uv.lock` pins can move with `uv lock --upgrade-package <name>`; the conda lock needs a rebuild, which is the user's.
- **The `uv.lock` tornado entry is stale.** `uv.lock` already pins tornado 6.6, the fixed version. Only the conda lock has 6.5.10.
- **The conda lock already has `certifi-2026.10.23`**, which is past the fix (2026.10.18). Only `uv.lock` (2026.7.22) is affected.
- No `src/` file imports `PIL`, `tornado`, `filelock`, `git`, `virtualenv` or `certifi` directly. `requests` uses `certifi` at runtime for TLS.
- `uv.lock` is not the product image. The image installs from `environment.explicit.txt` only. `uv.lock` pins serve dev, docs and extras installs. Parents in `uv.lock`: certifi from `requests` and `scanpy`; filelock and virtualenv from `pre-commit` (dev); gitpython from `snakemake`; pillow from `matplotlib`; tornado from `jupyter-client`.

### OSV entries

Proposed `review_by` for all eight: 2027-02-01, the date `.grype.yaml` already uses. The owner may change it.

| # | lock | package | pinned | advisory ids | OSV severity | fixed in | proposed rationale or action |
|---|---|---|---|---|---|---|---|
| 1 | `environment.explicit.txt` | setuptools | 84.0.0 | GHSA-xmj3-9gf7-h52w | Low | 84.1.0 | Windows path escape in legacy wheel install. The image is Linux. Not reachable. Prefer bumping at the next conda lock rebuild |
| 2 | `environment.explicit.txt` | tornado | 6.5.10 | GHSA-pcg2-g6cj-q92c, GHSA-pw9p-v7r6-gx4p, GHSA-r4j5-9xpp-3985 | Moderate, Low, Moderate | 6.6 | HTTP header, redirect and chunked-body flaws in tornado servers. ViralScan runs no tornado server and imports nothing from it; it arrives as a Jupyter dependency. Not reachable from the pipeline. Prefer bumping at the next rebuild |
| 3 | `uv.lock` | certifi | 2026.7.22 | GHSA-6q48-6c7w-9gw2, PYSEC-2026-4320 | Critical | 2026.10.18 | emSign root CA trust. `requests` (NCBI fetch) uses this bundle in a `uv.lock` install. Reachable in a pip install. Bump: `uv lock --upgrade-package certifi`. Do not accept as an exception |
| 4 | `uv.lock` | filelock | 3.32.2 | 12 GHSA ids (GHSA-567q-5qvw-pf92, -6627-m3xw-93mp, -69hj-f68j-2879, -8mx5-7m5m-r77g, -9c4x-gm8v-wgc4, -9vhv-jxww-xfm5, -cwqr-hh33-gh44, -fq56-3cx3-fjxp, -j8f7-rjxc-mr56, -m462-7rxw-wvpg, -rfpc-qcw5-3pc4, -v4x8-3wr5-3wq8) | Low to High | 4.2.1 (one 4.0.9) | Lock-file permission and symlink flaws on shared filesystems. Parent is `pre-commit` and `virtualenv` (dev only). Not in the image or the runtime path. Bump, or accept for dev only |
| 5 | `uv.lock` | gitpython | 3.2.0 | GHSA-83vg-56qc-22m7 | High | 3.2.1 | RCE through a crafted submodule `.git` path during clone. Parent is `snakemake`, which uses GitPython for remote workflow sources. ViralScan runs a local Snakefile and clones nothing. Not reachable. Prefer `uv lock --upgrade-package gitpython` |
| 6 | `uv.lock` | pillow | 12.3.0 | 59 ids: 41 GHSA and PYSEC-2026-4326 to 4343 (18 ids; ids in `reviewed_exceptions.yaml`) | up to Critical | 13.0.0 | Image-format decoder and PDF parser flaws. Pillow is a `matplotlib` dependency. ViralScan writes PNG and PDF figures with matplotlib and opens no untrusted image files. Not reachable on the intended inputs. 13.0.0 is a major bump; check `matplotlib` compatibility before `uv lock --upgrade-package pillow` |
| 7 | `uv.lock` | tornado | 6.5.10 | same three ids as entry 2 | Moderate, Low, Moderate | 6.6 | Stale. `uv.lock` pins 6.6 today. Delete this entry |
| 8 | `uv.lock` | virtualenv | 21.14.5 | 12 GHSA ids (GHSA-394h-qwmc-48pf, -43mp-35q3-x3fq, -494p-63j8-28p3, -558c-9hv2-4prj, -6w3r-xr62-4xcp, -c978-59m8-c77v, -cw65-gx24-rc82, -cx28-75q4-x26q, -fc2g-4w5p-6whm, -hhxq-47xx-j5xx, -qmx5-4p3x-wvqf, -vxj4-q4g9-crj7) | Low to High | 21.14.9 | Environment creation and activation flaws. Parent is `pre-commit` (dev only). Not in the image or the runtime path. Bump with `uv lock --upgrade-package virtualenv`, or accept for dev only |

Draft sign-off line for an accepted entry (one per entry):

```
status: reviewed
reviewer: <name>
reviewed_on: 2026-<MM-DD>
review_by: 2027-02-01
reason: <the rationale cell above, with the fixed version and why the vulnerable path is not reachable>
```

The pillow count (59) is the length of the `advisories` list in the file. I did not read the 18 PYSEC ids one by one; OSV lists each as fixed in 13.0.0.

### Grype entries

Review by 2027-02-01 for krb5 and gcc; 2027-01-15 for python (as written in `.grype.yaml`).

| ids | package | pinned | rationale in `.grype.yaml` | reachability | action |
|---|---|---|---|---|---|
| CVE-2007-3149, CVE-2007-5894, CVE-2026-107778, CVE-2026-40355, CVE-2026-40356 | krb5 (conda-forge `libkrb5`, `/opt/conda/envs/viralscan/lib/libkrb5.so.3.3`) | 1.22.2 | grype lists no fixed version for any of the five; the lock has the newest krb5 on conda-forge | no `src/` or `Dockerfile` line mentions Kerberos; the library is a transitive dependency of networking tools | Accept until a fixed krb5 ships; recheck at the review date |
| CVE-2018-12886, CVE-2019-15847, CVE-2021-37322 | gcc | 4.8.5 | false positive: grype read a wrong version from the conda gcc 16.2.0 driver binary (`libexec/gcc/x86_64-conda-linux-gnu/16.2.0/gcc`, SBOM run 41605114607) | not a real gcc 4.8.5; a compiler the pipeline does not run | Accept as a false positive; recheck if the SBOM source changes |
| CVE-2026-119170 | python | 3.14.10 | the Miniforge base-env interpreter, not the python 3.11 of the `viralscan` env that runs the pipeline; fixed in 3.14.11, not on conda-forge as of 2026-11-26 | the pipeline does not run the base interpreter | Accept to 2027-01-15; drop when conda-forge ships 3.14.11 and the Dockerfile pin moves. `.grype.yaml` marks this entry "Owner sign-off pending" |

`.grype.yaml` has no `status` field; sign-off is the owner's reviewed commit that removes the "pending" wording from the comment. The entries are scoped to one CVE, package and version, so a new CVE or a new version is not silenced.

## Image audit

- **Workflow:** `.github/workflows/image-audit.yml`, titled `Image audit (no publish)`. It has `workflow_dispatch`. It builds a wheel and the product image, writes a full SBOM, runs grype with `fail-build: true` and `severity-cutoff: high`, lists High and Critical matches, and uploads the `oci-vulnerabilities` artifact. It does not log in to a registry or push.
- **Command for the main session (not run here):**

```
gh workflow run image-audit.yml --ref main -R mdmanurung/ViralScan
gh run list -R mdmanurung/ViralScan --workflow image-audit.yml -L 1
gh run watch <run-id> -R mdmanurung/ViralScan --exit-status
```

- **Success looks like:** the run ends `completed` with conclusion `success`; the step "Audit the product image" passes; "List high and critical image findings" prints no line that `.grype.yaml` does not already ignore; the `oci-vulnerabilities` artifact exists (`gh run download <run-id> -n oci-vulnerabilities`).
- **Why a fresh run is needed:** the last runs (2026-11-26, on PR branches) all failed, and #259 added the python 3.14.10 exception afterwards. No run on `main` exists since then. `release.yml` repeats this audit before any push, so a red audit blocks the tag run.

## RC-02: `pypi` environment and Trusted Publisher

State read with `gh api` on 2026-12-01: environments are `github-pages` and `testpypi`. `testpypi` has no reviewers and no deployment-ref policy. `pypi` does not exist. `main` has no branch protection. Trusted Publisher registration cannot be read through the GitHub API; check the two package sites by hand.

Values from `release.yml`: workflow file `release.yml`; the `container` and `publish` jobs both use `environment: ${{ needs.build.outputs.publish_environment }}`, which is `pypi` for tags matching `^v[0-9]+\.[0-9]+\.[0-9]+$` and `testpypi` for every other tag (`v3.0.0b1` goes to `testpypi`). The publish step uses `pypa/gh-action-pypi-publish` with OIDC (`id-token: write`) and `repository-url: https://test.pypi.org/legacy/` for the `testpypi` channel.

GitHub, in the repository `mdmanurung/ViralScan`:

1. Settings, Environments, New environment, name `pypi`.
2. Required reviewers: the owner. Deployment branches and tags: selected, tag pattern `v*`.
3. Open `testpypi`: set deployment tags to `v*`. No reviewers.
4. Settings, Branches, add a rule for `main` with the required status checks from `ci.yml` (optional; `release.yml` checks CI on the exact SHA anyway).

CLI equivalent for the environments:

```
gh api -X PUT repos/mdmanurung/ViralScan/environments/pypi \
  -F "deployment_branch_policy[protected_branches]=false" \
  -F "deployment_branch_policy[custom_branch_policies]=true"
gh api -X POST repos/mdmanurung/ViralScan/environments/pypi/deployment-branch-policies -f name='v*' -f type=tag
gh api -X POST repos/mdmanurung/ViralScan/environments/testpypi/deployment-branch-policies -f name='v*' -f type=tag
```

Required reviewers need the numeric user id: `gh api user -q .id`, then add `-F "reviewers[][type]=User" -F "reviewers[][id]=<id>"` to the first command. The web UI is the safer route for that part.

Trusted Publishers (a pending publisher works before the project exists):

| site | page | project name | owner | repository | workflow | environment |
|---|---|---|---|---|---|---|
| test.pypi.org | Account settings, Publishing, "Add a new pending publisher" | `ViralScan` (from `pyproject.toml`) | `mdmanurung` | `ViralScan` | `release.yml` | `testpypi` |
| pypi.org | same | `ViralScan` | `mdmanurung` | `ViralScan` | `release.yml` | `pypi` |

Also: make the GHCR package `viralscan` public after the first image push (Packages, `viralscan`, Package settings, Change visibility). The b1 tag run pushes `ghcr.io/mdmanurung/viralscan:v3.0.0b1` and never `latest`.

## b1 tag sequence (text only; the owner runs it)

Preconditions, all read from the workflows:

- `scripts/check_versions.py --tag v3.0.0b1` passes. It does on `origin/main` now: every version string reads `3.0.0b1` (#252).
- `ci.yml` has a successful run on the exact commit (`check_release_ci.py`). Tag only a commit on `main` that shows green.
- RC-02 done, REL-11 signed, REL-15 text applied, image audit green on `main`.
- #277 (STAR CDS exon fix) merged first if b1 should carry it. The owner decides; it is not a release.yml condition.
- Expect the first tag run to fail in `sif` or `parity` (never run before). A failed run publishes nothing; fix, then move the tag (steps 5 and 6).

Commands:

```
# 1. Pick the commit: current main, green CI
git fetch origin
git log -1 --format=%H origin/main
gh run list -R mdmanurung/ViralScan --workflow ci.yml --branch main -L 1   # conclusion must be success

# 2. Delete the stale, never-published rc1 tag (on 4da4674), remote and local
git push origin :refs/tags/v3.0.0rc1
git tag -d v3.0.0rc1 2>/dev/null || true

# 3. Tag the chosen commit (annotated) and push; this starts release.yml
SHA=<the SHA from step 1>
git tag -a v3.0.0b1 "$SHA" -m "ViralScan 3.0.0b1: beta for outside laboratories, no validation claim"
git push origin v3.0.0b1

# 4. Watch; the testpypi environment runs without approval
gh run watch -R mdmanurung/ViralScan --exit-status

# 5. If a job after build fails: fix on main, wait for green CI, then move the tag
git push origin :refs/tags/v3.0.0b1
git tag -d v3.0.0b1
git tag -a v3.0.0b1 <new SHA> -m "ViralScan 3.0.0b1: beta for outside laboratories, no validation claim"
git push origin v3.0.0b1

# 6. Check the TestPyPI install in a clean venv
python -m venv /tmp/vs-b1 && /tmp/vs-b1/bin/pip install --pre -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ ViralScan==3.0.0b1
/tmp/vs-b1/bin/viralscan --version
```

Notes:

- Step 5 is allowed only while nothing reached TestPyPI. Once an upload succeeds, a version number cannot be reused; the next try is `v3.0.0b2` with a version bump.
- The tag run never moves `latest` for a non-stable tag and marks the GitHub release as a prerelease.
- Set the CHANGELOG b1 date and `CITATION.cff` `date-released` before step 3 if the owner wants them in the tag.
- A stable tag (`v3.0.0`) needs the `pypi` reviewer's approval in the Actions UI.
