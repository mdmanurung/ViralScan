# Release roadmap to 3.0.0 and publication (2026-12-01)

> Status update 2026-12-02: package PRs #276, #277, #278, #279, #280, #281, #282, #283 and #284 are merged; #195 and #275 are open. The command-level steps for the owner are in `docs/plans/2026-12-02-owner-packets.md`. Rows below that say "open, CI pending" for #277 or "draft" for #276 are history.

This page lists every open blocker to the `v3.0.0b1` tag, the `3.0.0` tag and publication. It refreshes `docs/plans/2026-11-25-release-3.0.0-unified-plan.md` against `origin/main` at `6b6ede32` (2026-12-01). It decides nothing: each impactful choice stays the user's, and no gate, tag or PyPI step is done here.

Science status below is tracker text only (`unsupported: no inspected figure`). Sources: package `PLAN.md`, repro `PLAN.md` on `origin/main` plus branch `codex/backend-factorial`, open PRs in both repos, `docs/plans/2026-07-22-viralscan-v3-correctness-and-publication.md`, `.github/workflows/`.

## State today

- **Version.** All strings read `3.0.0b1` (#252). `v3.0.0b1` is not tagged. The stale remote tag `v3.0.0rc1` (on `4da4674`) is still there.
- **Default multimap method.** `host-conservative-em-cell-af` since #273 (merged 2026-12-01, output-changing). `run_safety.DEFAULTS_STATUS` is `"provisional"` and is stamped as `defaults_status` in every `run_manifest.json`. It covers `multimap_method` with every other default. The stamp flips to `final` only at `DEF-FREEZE-01`, after G5 and the user's approval of row `D-MM`. This PR makes CHANGELOG, `docs/migration.md`, `docs/limitations.md`, `docs/v3_counting_contract.md`, `docs/output_reference.md` and `docs/results.md` say so. Two of them said "`3.0.0.devN`" and "final from the release candidate"; both were stale.
- **Opt-ins.** `--multimap-af-small-thresh` (#272) and `--multimap-af-resolution parsimony` (#274) are merged, off by default, outside the run fingerprint when unset.
- **Open package PRs.**
  - #277 (STAR-CDS-EXON-01): merged 2026-12-01.
  - #276 (FETCH-SRA-01): merged 2026-12-02.
  - #275 (protocol primary allocation, repro DEV-044): draft, pairs with repro #42.
  - #195 (packaged G3 schema): open, waits for repro #35.
- **Open repro PRs.** #41 (DEV-042) and #42 (DEV-044) are draft and mergeable. #35 (G3 amendment 0.4.0) is draft and, on 2026-12-02, MERGEABLE. #26 and #38 are CONFLICTING. #22, #23, #25, #27, #28, #36 and #37 are mergeable and need triage before the re-pin.
- **Backend factorial.** `CMP-STAR2P-01` runs on `codex/backend-factorial` (repro). The STAR arms (A3 to A5) undercount CDS-only EBV genes (16 of 96 genes carry exon lines), so STARsolo reports EBV-2 at about 80 % of EBV molecules against 4 % for kb. The fix is #277; A3 to A5 rerun on a rebuilt index after it merges. Descriptive only; STAR stays labels-only (`STAR-GATE-01`).
- **Disk-full incident and group-1 cleanup.** Reported by the main session on 2026-12-01. Neither repo records it, so cause, paths and what was deleted are not in this plan. `[EVIDENCE NEEDED]` the main session should add one line to repro `PLAN.md` that says what was lost and whether any run needs a rerun. `df` on 2026-12-01 showed `/exports/archive` at 11 % used (84 G free), so that mount is not full now.
- **Repo settings (read with `gh api`).** Environments: `github-pages`, `testpypi` (no reviewers, no deployment-ref policy). No `pypi` environment. `main` has no branch protection (HTTP 404). Release publishing needs an environment named `pypi` for stable tags only.
- **CI.** `CI` on `main` is green at `6b6ede32`. `Image audit (no publish)` last ran on 2026-11-26 and failed on every PR run. #259 added the python 3.14.10 grype exception after those runs, so a fresh dispatch is needed (see owner steps).

## (a) Agent-doable now

| id | blocker | gate | owner | status | evidence | next action |
|---|---|---|---|---|---|---|
| STAR-CDS-EXON-01 | `star-index` drops CDS-only viral genes, so STAR arms undercount | G5b, CMP-STAR2P-01 | agent | merged (#277, 2026-12-01) | PR #277 | Rerun A3 to A5 on the rebuilt index |
| FETCH-SRA-01 | `fetch-sra` verb | none (feature) | agent | merged (#276, 2026-12-02) | PR #276 | none |
| VERIFY-MERGED | Full suite on fresh `main` after the post-b1-bump merges | G1, G2 | agent | open | PLAN row; CI green at `6b6ede32` | Run the suite as 3 foreground chunks on the tag candidate SHA |
| SDIST-DOCS | `docs/migration.md`, `release_policy.md`, `evidence_unit.md` are outside the sdist ship scope | G2 | agent (user ruling if scope grows) | done in #280 | `config/public_ship_scope.json`; STB-03 | Add the three files with ship-scope entries, or write the decision that they ship as release assets only |
| HYG-14 / HYG-15 | Skip markers that can never run in a clean checkout; hand prose of `cli_reference.md` not checked against argparse | G6a | agent | done in #281 | PLAN rows | Audit skips; extend `gen_cli_reference.py --check` |
| BR-STALE | Merged `codex/*` branches and worktrees | none | agent local, user for remote deletes | open | PLAN row | Prune local; list remote deletes for approval |
| DEFAULTS-DOCS | Hybrid default stamped provisional in prose | G5 | agent | done in this PR | `run_safety.py:103`; six docs | none |
| DEF-FREEZE-EDITS | The freeze commit must also fix `tests/test_run_complete_marker.py:104` and the `run_safety.py:102` comment ("final from rc") | G5 | agent | open | `run_safety.py:102` | Edit at the freeze, not before: a source edit changes the software hash |
| REL-11-BUMP | Fixed versions exist for most OSV entries | G2 | agent (`uv lock`), user (conda lock rebuild) | `uv.lock` bumps done in #280 and #282; 7 entries remain (5 are Python 3.10 leftovers); conda lock is the user's | `docs/plans/2026-12-01-owner-steps.md`, REL-11 | `uv lock --upgrade-package` for certifi, gitpython, virtualenv, filelock, pillow (check `matplotlib` with 13.0.0); delete entry 7; the conda lock (setuptools, tornado) is the user's |
| FIRSTRUN-KB | Re-time the full-host 372-accession `build-ref`; one end-to-end `run --kb-params auto` | G2, G5b | agent plus Slurm | open | PLAN row; `B1-FUNC-01` Slurm 26137394 to 26137396 | Read the `B1-FUNC-01` steps.tsv outputs; submit the timing job |
| REL-11-ACCOUNT | Account for each exception in text the user can sign | G2 | agent | drafted | `docs/plans/2026-12-01-owner-steps.md` | User signs (group c) |
| REPRO-PR-TRIAGE | Seven mergeable repro PRs from 2026-11-02 to 2026-11-04 | G5 | agent (read), user (merge) | open | `gh pr list -R mdmanurung/ViralScan-reproducibility` | Summarise each as merge, rebase or close; user approves |
| REPRO-PROTO-RESOLVE | Rebase repro #35 (CONFLICTING), then #41 and #42 on it | G3 | agent (rebase), user (sign) | open | repro #35, #41, #42 | Rebase #35; check #41 and #42 apply; keep all three draft until the user signs |

## (b) Agent-doable after a dependency

| id | blocker | gate | owner | status | evidence | next action |
|---|---|---|---|---|---|---|
| B1-TAG-PREP | Merge-ready commit for `v3.0.0b1` | G2 | agent prepares, user tags | waits for #277, the b1 content decision, green CI | owner steps, section "b1 tag sequence" | Pick the SHA after #277 merges and CI is green |
| CHANGELOG-DATE | CHANGELOG b1 heading says "date set when tagged" | G2 | agent | waits for tag date | `CHANGELOG.md:8` | Set the date in a commit before the tag, or accept the wording |
| CITATION-META | `date-released`, author list in `CITATION.cff` and `pyproject.toml` | G2 | agent writes, user approves text | waits for REL-15 | owner steps, Authors | Apply the approved list in one commit |
| STAR-ARMS-RERUN | A3 to A5 of `CMP-STAR2P-01` on a CDS-to-exon index | G5b | agent plus Slurm | waits for #277 | repro `codex/backend-factorial` | Rebuild the index, rerun A3 to A5, compare with A1 |
| CMP-00..06 | Comparator arms (barcode sets, STAR two-step, host subtraction, Venus, Viral-Track, ViralScan 2.2.0) | G5b | agent plus Slurm | open; A6 jobs 26182001 to 26182003 | repro PLAN rows | Run on the b1 pin after G3 freezes |
| G4 | Byte rebuild, GRCh38 D-list, holdout safeguard, `REF-11` archive | G4 | agent (rebuild), user (publish) | partial | repro PLAN `REF-04`, `REF-11-PREP` | Rebuild after G3; hand the archive to the user |
| G5a | VAL-04 PBMC negative, VAL-08 receipt, VAL-09 freeze, VAL-10 full panels | G5 | agent plus Slurm | waits for G3 and G4 | repro PLAN | Do not add a freeze file before G3 |
| G5-SCI | `REF-08`, `REF-09`, `SCI-03`, `SCI-04`, `RES-01` to `RES-05` | G5 | agent proposes, user approves impactful rows | waits for G3 | repro PLAN | Calibrate on training controls only |
| OUTPUT-RERUNS | Detection and evidence reruns for 2026-11-09/10 changes, and for #273 | G5 | agent | waits for G5b plan | PLAN `HOSTFILTER-ONLIST-01`, `EVID-ONLIST-01` and others | Each rerun needs the user's approval |
| DEF-FREEZE-01 | Flip `defaults_status` to `final`; add `D-DISCOVER` and `D-CC-seed` rows | G5 | agent edits, user approves each D-* row | waits for G5 | PLAN row; ROADMAP section 7 | One commit after approval |
| REPRO-REPIN | Re-pin repro to the final package SHA, again per candidate | G4, G5 | agent, repro commit needs user OK | waits for last doc-changing package PR | PLAN row; repro #40 pins `3728a96` | Pin to a merge commit |
| G6a / DOC-09 / DOC-10 | Claim graph, executable docs, numerical docs | G6a | agent | waits for G5 | PLAN rows | Make `validate_claim_registry.py --coverage` fail on gaps |
| REL-03..12 | Locked env replay, Docker rebuild, SIF, parity, attestations | G2 | agent reads results | waits for a tag run | `release.yml` jobs `sif`, `parity` never passed | Expect one failed tag run; fix and move the tag |
| REL-05 | Clean-install `doctor --profile pip` and `validate-run` with the bundled panel | G2 | agent | waits for `REF-11` | PLAN row | Run after the archive is public |
| RC-05 | Close every laboratory-found failure, rerun gates | G7 | agent | waits for RC-04 | PLAN row | Triage weekly during the b1 window |
| STB-01 | Freeze truth-panel and comparator bundles | G5, G8 | agent | waits for G5 | PLAN row | Prove candidate fixes left outputs unchanged |
| STB-04 / STB-05 | Bioconda PR; archive and DOI checks. Both follow the tag | G8 | agent drafts, user submits | waits for `3.0.0` | PLAN rows; user decision `R35-REOPEN-01` | Draft after the PyPI sdist exists |
| G6 / MS-01..05 | Manuscript from artifacts. Does not block the `3.0.0` tag | G6 | agent drafts, user signs | waits for G5 | `R35-REOPEN-01` | Start after G5 |

## (c) User only

| id | blocker | gate | owner | status | evidence | next action |
|---|---|---|---|---|---|---|
| REL-15 | Final authors, order, ORCIDs, licence holder, contact | G2 | user | `[!]`; candidate list drafted | owner steps, Authors; `CITATION.cff` lists one author | Confirm or edit the list. Citation order is fixed after the first public tag |
| RC-02 | Create `pypi` environment; register Trusted Publishers on TestPyPI and PyPI | G2, G7 | user | `[!]`; `testpypi` exists, `pypi` does not | `gh api repos/mdmanurung/ViralScan/environments` | Follow owner steps, RC-02 |
| MAIN-PROTECT | `main` has no branch protection | G2 | user | open | `gh api .../branches/main/protection` returns 404 | Enable required checks; `release.yml` checks CI on the exact SHA either way |
| REL-11 | Sign off the OSV entries that stay after the bump, and 9 grype exceptions | G2 | user | pending maintainer review | `security/reviewed_exceptions.yaml`, `.grype.yaml` | Approve or edit the drafted text; set `status: reviewed` |
| IMAGE-AUDIT | Run the image audit on the tag candidate | G2 | main session dispatches, user reads | not run since 2026-11-26 | `.github/workflows/image-audit.yml` | `gh workflow run image-audit.yml --ref main` |
| RC-03 / b1 tag | Delete remote `v3.0.0rc1`; tag and push `v3.0.0b1` | G2 | user | open | owner steps, "b1 tag sequence" | Run the commands after RC-02, REL-11 and REL-15 |
| GHCR-VIS | Make the `viralscan` GHCR package public | G2 | user | open | `PLAN.md` REL-14 step 3 | Set after the first image push |
| RC-04 | Recruit three outside laboratories | G7 | user | `[!]` | `DEMO-01` tester packet exists | Name labs and contacts |
| G3 | Sign and freeze the protocol (values: `seeds.generation`, factor levels, holdout salt) | G3 | user | draft; repro #35 CONFLICTING | repro #35, #41, #42 | Supply the three values; sign after agent confirmation of round-15 fixes |
| G4-FREEZE | Approve `cat42d` as production reference (DEV-035) | G4 | user | open | repro PLAN `REPRO-G4` | Approve after the byte rebuild |
| REF-05 | Source-data licence terms; a legal read before the Zenodo deposit | G4 | user | open | PLAN row | Decide |
| REF-11 | Publish the panel archive; register the DOI | G4 | user | `[!]`; pinned `10.5281/zenodo.20112332` unchecked | `scripts/make_panel_archive.py` (two identical zips) | Upload and register, or correct the pin |
| STB-02 | Reserve software and benchmark DOIs | G8 | user | `[!]` | PLAN row | Reserve two distinct DOIs |
| D-* rows | Approve each default at G5: `D-INF`, `D-MINCELL`, `D-MM`, `D-CC`, `D-PROG`, `D-TIER`, `D-HOM`, `D-DISCOVER`, seeds | G5 | user | open; none decided | ROADMAP section 7 | Approve from G5 output; seeds have no recommended value |
| OPS-01 / OPS-02 | Release policy, support window, reference review cadence | G7, G8 | user | partial | `docs/release_policy.md` | Approve text; promise for the stable line |
| CLEAN-TREE | Untracked `curation/` link farm, `extras/vendor_sources/*`, `.mycelium*` in the main checkout | G2 | user | open | `git status` of the main checkout | Say which are yours; never commit symlinks |
| STB-03 | Tag and push `v3.0.0`; approve the `pypi` environment run | G8 | user | open | PLAN row | After G5, D-* approvals, G7 |
| ORCID | ORCIDs for each author | G8 | user | no ORCID in either repo | owner steps | Fill the placeholders |

## Order of work

1. Agent: merge #277; read #276's failed scan; prepare the b1 SHA.
2. User, in parallel and long lead: REL-15 text, RC-02, REL-11 sign-off, `main` protection, lab recruitment, G3 values.
3. Main session: dispatch the image audit on `main`; user tags `v3.0.0b1` once steps 1 and 2 are done and the audit is green.
4. After G3: G4, G5a, G5b, G5-SCI, G5, then the D-* approvals and `DEF-FREEZE-01`.
5. After labs and G5: `3.0.0rc1`, G7, then `3.0.0`.

The science gates are the long pole. A changed default after approval means a new candidate and a gate rerun.
