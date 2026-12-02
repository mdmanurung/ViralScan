# Owner packets: G3 sign-off, the b1 tag, and 3.0.0 later (2026-12-02)

Three packets of copy-paste steps for the owner. Nothing here is signed, merged, tagged or published, and no agent runs it. Each packet lists a precondition, the commands, the expected output, what to do if it differs, and how to undo it.

This page replaces the command parts of `docs/plans/2026-12-01-owner-steps.md` and refreshes `docs/plans/2026-12-01-release-roadmap.md`. The earlier pages keep the drafted authors text and the per-advisory rationale.

Every command below was read from a file or run read-only on 2026-12-02. Sources: package `origin/main` `58152e86`; repro `origin/codex/dev-infected-min2` tip `e20ac30e` (`analysis/v3_validation/G3_SIGNOFF_CHECKLIST.md`, `protocol.yaml`, `deviations.yaml`, `scripts/check_g3_diff.py`, `PLAN.md`); `.github/workflows/release.yml` and `image-audit.yml`; `security/reviewed_exceptions.yaml`; `.grype.yaml`; GitHub state read with `gh api` and `gh pr`. Values that changed since 2026-12-01 are listed at the end.

Conventions. `PKG` is a clone of `mdmanurung/ViralScan`. `REPRO` is a clone of `mdmanurung/ViralScan-reproducibility`. Text in `<angle brackets>` is for you to fill. A line starting `# expect` is the output to compare with.

## Packet A: G3 sign-off

### A0. State and digests (read first)

Open PRs on 2026-12-02:

| repo | PR | head | base | state |
|---|---|---|---|---|
| repro | #35 | `codex/g3-amend-2026-11-04` | `main` | draft, MERGEABLE |
| repro | #41 | `codex/dev-em-cell-af` | `codex/g3-amend-2026-11-04` | draft, MERGEABLE |
| repro | #42 | `codex/dev-hybrid-default` | `codex/dev-em-cell-af` | draft, MERGEABLE |
| repro | #45 | `codex/dev-infected-min2` | `codex/dev-hybrid-default` | draft, MERGEABLE |
| package | #195 | `codex/g3-amend-schema-copy` | `main` | open, behind `main` |
| package | #275 | `codex/protocol-hybrid-allocation` | `main` | draft, behind `main` |

Re-read the digests from the files before you trust this page. Run in `REPRO`:

```
git fetch origin
git rev-parse origin/codex/dev-infected-min2
git show origin/codex/dev-infected-min2:analysis/v3_validation/protocol.yaml | grep -n "_sha256:"
git show origin/codex/dev-infected-min2:analysis/v3_validation/deviations.yaml | grep -n "record_sha256" | tail -1
git show origin/codex/dev-infected-min2:schemas/v3/validation_protocol.schema.json | sha256sum
```

```
# expect
e20ac30e3645227a694d2cc0d55867b5b6c559c4
64:  contract_sha256: 5f5597e3df5436da7fc794d19fd4ce9c8e83719123f06ee6239f410288173e4e       (harmonization)
65:  dependent_fields_sha256: ab6f98dfb42f6c811d1cb0d4ec500304daac0efef4ed09c067ececaf1c4f72e3
1059:  contract_sha256: 983de63c04d0523b8c280d73d3337bf968af916ca38ca4a4a4c82fec370573f8     (calibration)
2571:  inventory_sha256: 541134ab0f12947795cbf2f1017eef449824a3dbc8fe5951e5db5aeabb43537e   (pre_freeze_runs)
3156:  schema_sha256: 9f33e6904a29bb42da816b8ac1e2f8f63cda92b72faa8dc6f7a96a4fbfc1e4c9      (frozen_inputs)
3188:  contract_sha256: af8b77a6aff9608496d7a12587d89f1594d399ed600b578a3005347e22201e7c    (frozen_inputs)
3541:  contract_sha256: 66b2d0c5a0128db9e222c5208ed9100ba6a954bb047420ffa215dbd6ec5ef26c    (workflow_matrix)
2396:    record_sha256: da7a003cd5ee5042808e90a91dc766bdcfa1c1fc46f6fcbe9b79a6bdb8ab406f    (DEV-051)
7332788c5115eb6195bf666944f06f38492c5cbe44c1b3a3331248d8b2e7835d  -                         (schema file)
```

(The grep also prints lines 14, 15, 768 and 3609: two null thresholds and two section digests that G3 recomputes.) If any value differs, the branch moved. Stop and read `G3_SIGNOFF_CHECKLIST.md` at the new tip.

Tips on 2026-12-02 after `DEV-051`. Test-only commits were merged down the chain (the `protocol_version` pins of `DEV-034` item 5), so each head moved:

| repro PR | head tip |
|---|---|
| #35 | `79c16517ba76656331eb570437517fc338d6398c` |
| #41 | `c337816ae3c0b8d99611ec39fa75a55d6cbbb3c2` |
| #42 | `8b87efaba5f3abe276eeb2bdfdcbcfbc4fe28981` |
| #45 | `e20ac30e3645227a694d2cc0d55867b5b6c559c4` |

The digests did not change with those commits. The tip can move again, so before you sign, re-read it:

```
git ls-remote origin refs/heads/codex/dev-infected-min2
```

If the tip differs from `e20ac30e`, rerun the five commands above against it and compare the digests. Use the new tip everywhere this page says `e20ac30e`.

#### Chain-CI failures that remain until `PACKAGE_BASE_SHA` moves

Repro CI runs against the pinned package commit `3728a969`. On 2026-12-02 I ran the six tests below in a scratch clone of repro `e20ac30e` against the pin and against package `main` `9fb88ec8`. All six fail at both, because of the package side and not the chain content:

- `tests/test_artifact_inventory.py::test_repository_artifact_inventory_is_valid`: row 33 pins `schemas/v3/validation_protocol.schema.json` at `7332788c`, and the pinned package file hashes to `f9d00c00` ("stale artifact sha256").
- `tests/test_claim_registry.py::test_repository_claim_registry_is_valid_and_covered`: claim `v3-validation-harmonization` pins the same schema file, with the same `7332788c` against `f9d00c00` mismatch.
- `tests/test_sci05_round14_code.py::test_both_schema_copies_agree_on_the_downgrade_and_frozen_at_rules`: it compares the repro schema with the package schema byte for byte. They differ at byte 7305, where the package copy lacks the `host-conservative-em-cell-af` enum value.
- `tests/test_validation_protocol.py::test_packaged_schema_matches_the_canonical_schema` and `tests/test_validation_protocol_round12.py::test_both_schema_copies_are_identical_and_match_the_pin`: the schema pinned in the package (`f9d00c00`) differs from the repro canonical schema (`7332788c`).
- `tests/test_workflow_comparison.py::test_page_is_current`: the package `docs/workflow_comparison.md` is stale at the pin and at package `main`. It still lists the virtus workflows and the `W10a`/`W10b` paragraph that `DEV-034` dropped.

What each open package PR changes, as tested in scratch (#195 at `447acff4`, #275 at `9277ffef`):

| package PR | schema | `test_page_is_current` | the two schema-copy tests and the round-14 test | inventory and claim tests |
|---|---|---|---|---|
| #195 | `7332788c` | passes | pass | fail: other pinned files are stale (for example `tests/test_multimapping.py`), so A5 re-pins them |
| #275 | `7332788c` | fails (page not regenerated) | pass | fail |

So #195 carries the regenerated `docs/workflow_comparison.md` that `test_page_is_current` needs. Merging #195 is part of the pin move, and the pin must name a commit that holds #195. A pin that holds only #275 leaves `test_page_is_current` failing.

Two earlier chain failures are fixed and no longer appear: `test_generate_truth_panel_real` (two tests) and `test_v3_scorer_m04`. Test-only commits `e5b6e7a5` and `79c16517` pin `protocol_version` 0.3.0 in them, because `DEV-034` item 5 moves it to 0.4.0 and the version feeds the stage seeds. No golden value changed.

After the pin move (A4) and the re-pin (A5), all six should pass. Confirm it with the A6 checks and the chain CI.

Package schema blobs, same hash on all three:

```
cd PKG && git fetch origin
git show origin/codex/g3-amend-schema-copy:src/viralscan/schemas/v3/validation_protocol.schema.json | sha256sum
git show origin/codex/protocol-hybrid-allocation:src/viralscan/schemas/v3/validation_protocol.schema.json | sha256sum
```

```
# expect (both lines)
7332788c5115eb6195bf666944f06f38492c5cbe44c1b3a3331248d8b2e7835d  -
```

`origin/main` carries `f9d00c00...`, so the schema is the only thing #195 and #275 change in `src/`. #195 also regenerates `docs/workflow_comparison.md`. After #195 merges, #275 has the same schema bytes, so it carries only its `PLAN.md` change.

### A1. Holdout-registry check (owner-only, before anything else)

Precondition: you hold the owner-only holdout registry (EVID-06, `GSE336913`, Set 3). Agents have no access.

Check these accessions against it: `GSE351695`, `GSE230239`, `GSE154900` (the `PFR-20` runs of 2026-11-26 to 2026-11-27). `GSE351695` and `GSE230239` are listed under `other_datasets` in the protocol. `GSE154900` GSM4682311 is a context-only protocol dataset. `PFR-22` (`DEV-050`) also plants held-out EBV genomes into `GSE351695` GSM10139029, so the same `GSE351695` check covers it.

The records `DEV-048` and `DEV-050` and the checklist name this as `OWNER OPEN`. No command: the registry is outside both repos.

- If none of the three is in the registry: note it in the sign-off sentence (A6) and go on.
- If one is: do not sign. Tell the agent session. `PFR-20`, `PFR-22` and the dataset role need a new ledger record first (the ledger is append-only).

Two more owner items sit in the same records. Neither needs the registry.

- Seed `20261104` (`TARGET-VERDICT-01`, `PFR-21`, `DEV-050`): confirm it, or decline the row. It is a seed, so it has no recommended value.
- `PFR-23` (`DEV-051`, `G5-EXPLORE-ALLOC-02`, 2026-12-02 to 2026-12-03): confirm that the planted HSV-1 and KSHV libraries are the context-only datasets `hsv1_srr8315713` and `kshv_gse190558`, and keep the row or decline it. `DEV-051` is still a draft, `proposed_pending_user_signoff`.
- Undo: nothing changes in A1.

### A2. The three values

None of them is a command. Each is yours to approve or change. The user approved the first two on 2026-11-04 (`DEV-040`); the file still shows them as pending until the signing commit.

1. `seeds.generation`: `20260727005` (next integer in the `20260727` series after `seeds.bootstrap`; the generator is Python, so the R integer limit of Q154 does not apply). Status `pending`, `value: null` in the file. The signing commit writes the value and flips the status.
2. Factor levels. Eight factors are `pending` in the file; `chemistry` is already frozen.

| factor | levels in the file |
|---|---|
| `viral_abundance` | 1, 3, 10, 30, 100, 300, 1000 |
| `infected_cell_fraction` | 0.01, 0.04, 0.15 |
| `host_virus_homology` | none, repeat_homology |
| `sibling_virus_similarity` | disjoint_cells, co_infected, one_member_only |
| `low_complexity` | 0, 0.01, 0.05 |
| `pcr_duplication` | 2, 5, 10 |
| `cb_umi_collisions` | 0, 0.005, 0.02 |
| `ambient_index_hopping` | 0, 0.01, 0.05 |

3. Holdout salt. This is a secret you create; it is not a value in the signing commit. `scripts/generate_truth_panel.py` reads it from `--holdout-salt-file`. The file must be owner-only (`chmod 600`) and at least 16 bytes, or the script refuses. The generator writes `holdout_salt_sha256` into its manifest. The text of `seeds.generation` says the protocol publishes the salt hash "before any holdout sample is generated", but no protocol field holds it and `check_g3_diff.py` allows no such path. Decide where the hash is recorded (a ledger record or the sidecar) before the first holdout generation. This is a gap in the files, not a step this page can give you.

Also confirm the four decisions in the checklist section "Decisions for you": the sixth grid level (`host-conservative-em-cell-af`), the M2 rule (the G5 winner replaces `supported_scope.primary_allocation`), and keeping `PFR-17` to `PFR-23` (`DEV-046` to `DEV-051`; each row stands or is declined on its own).

`PFR-20` evidence: its entry `scripts/fetch_10x_library.sh` is location `repo` since `DEV-050` (repro PR 50 merged; sha256 `804374342c457d1635e413a7335e1c0590e17c0c6f5a9dea97dfdf13f7946f92` unchanged). Nothing to do. `DEV-050` also re-hashes the `PFR-17` entry `scripts/functional_check_b1.sh` to the `main` version.

### A3. Merge order, repro then package

Precondition: A1 done, A2 decided, review rounds clean (checklist "Read this first": the Biomni round is still owed).

Repro. Merge with a merge commit so the content commits the re-pin rows name keep their SHAs (a squash rewrites them, and the checklist then asks for a re-pin after the last merge).

```
R=mdmanurung/ViralScan-reproducibility
gh pr ready 35 -R $R && gh pr merge 35 -R $R --merge
gh pr edit 41 -R $R --base main && gh pr ready 41 -R $R && gh pr merge 41 -R $R --merge
gh pr edit 42 -R $R --base main && gh pr ready 42 -R $R && gh pr merge 42 -R $R --merge
gh pr edit 45 -R $R --base main && gh pr ready 45 -R $R && gh pr merge 45 -R $R --merge
```

Check after each merge that the next PR still says `MERGEABLE`: `gh pr view 41 -R $R --json mergeable,baseRefName`. If one says `CONFLICTING`, stop and ask for a rebase. Do not resolve a protocol conflict by hand.

Package. #195 first, then #275. Both are behind `main`: rebase or merge `main` into each branch first, and wait for CI.

```
P=mdmanurung/ViralScan
gh pr view 195 -R $P --json mergeable,mergeStateStatus
gh pr merge 195 -R $P --squash
gh pr view 275 -R $P --json mergeable,mergeStateStatus
gh pr ready 275 -R $P && gh pr merge 275 -R $P --squash
```

Expect green CI on each before the merge. After #195, check the package `docs/workflow_comparison.md` test passes (`test_page_is_current`; the checklist lists it as not yet run).

Undo: a merged PR is reverted with a new PR, never by force-push. The ledger is append-only, so a bad record is corrected by a later record.

### A4. Move `PACKAGE_BASE_SHA`

The pin is `provenance/PACKAGE_BASE_SHA` in `REPRO` (today `3728a9699e3f193f88b5ea2e50e85c79dcc4cf23`, 3.0.0b1). It must name a package `main` commit that holds both #195 and #275. That is the merge commit of whichever merged later.

```
cd PKG && git fetch origin
A=$(gh pr view 195 -R mdmanurung/ViralScan --json mergeCommit --jq .mergeCommit.oid)
B=$(gh pr view 275 -R mdmanurung/ViralScan --json mergeCommit --jq .mergeCommit.oid)
git merge-base --is-ancestor "$A" "$B" && echo "275 is later" || echo "check order"
SHA=$B
git merge-base --is-ancestor "$SHA" origin/main && echo "on main"
git show "$SHA":src/viralscan/schemas/v3/validation_protocol.schema.json | sha256sum
git show "$SHA":src/viralscan/defaults.py | grep -n "HOST_CONSERVATIVE_EM_CELL_AF"
```

```
# expect
275 is later
on main
7332788c5115eb6195bf666944f06f38492c5cbe44c1b3a3331248d8b2e7835d  -
7:HOST_CONSERVATIVE_EM_CELL_AF = "host-conservative-em-cell-af"
```

If the schema hash differs, the package schema does not equal the repro schema: stop. (The repro `main` schema must equal this file after A3; compare with `git show origin/main:schemas/v3/validation_protocol.schema.json | sha256sum` in `REPRO`.) If #195 merged after #275, set `SHA=$A` instead. If a later package commit changed the schema or `defaults.py`, take the first commit after both merges and re-run the two `git show` lines.

Write the pin in `REPRO` on a branch off `origin/main`, in the same commit or before the signing commit (checklist, step 6):

- `provenance/PACKAGE_BASE_SHA`: the new SHA.
- `README.md` line 18 and `environment.yml` line 17 (`viralscan @ git+https://github.com/mdmanurung/ViralScan@<sha>`): the same SHA. Both name `3728a969` today; `git grep -n 3728a96` in `REPRO` finds every place.

Undo: restore the old value; the three files are the only pin sites.

### A5. Re-pin inventory and claim rows

Re-pin the protocol, ledger, schema, validator and test rows of `analysis/v3_artifact_inventory.tsv` and `claims/registry.json` to the new `main` content. No script does this. `PLAN.md` ("G3 signing procedure", step 3) gives the order: content commit, push, pin, push, re-pin the claim registry, push. Then, in `REPRO` with `VIRALSCAN_PKG` pointing at a checkout of `$SHA`:

```
python scripts/validate_artifact_inventory.py
python scripts/validate_claim_registry.py
python scripts/validate_v3_protocol.py --phase draft
python scripts/check_ledger_append_only.py --revision origin/main
```

Expect each to exit 0. (`git worktree add --detach pkg "$(head -1 provenance/PACKAGE_BASE_SHA)"` in `PKG` makes the checkout; `CLAUDE.md` in `REPRO` says so.) The checklist reports 279 protocol tests passing and two schema-copy tests failing until #195 is in; after A3 and A4 those two should pass.

### A6. Signing commit

The user signs by making the commit. Agents never do. The procedure is in repro `PLAN.md` ("G3 signing procedure"); the commands here are those it names.

1. Branch off `origin/main` after A3 to A5. That commit is `R`: `R=$(git rev-parse origin/main)`.
2. Edit only the paths `scripts/check_g3_diff.py` allows (`ALLOWED_PROTOCOL_PATHS`): factor `levels|status|pending_reason`; `seeds.generation.status|value|pending_reason`; the five section `status|frozen_at|contract_sha256`; `planned_freeze_sections.*.status`; `freeze.freeze_manifest|frozen_at`; `pre_freeze_runs.inventory|inventory_sha256`; `frozen_inputs.contract_sha256|recorded_deviations`; the three resolved blockers `partitions_metrics`, `independent_review_round_2`, `independent_review`. Leave top-level `status: draft`, `training_execution_allowed: false`, `holdout_execution_allowed: false`, `thresholds_sha256` and `training_results_sha256` null.
3. Write `analysis/v3_validation/freeze_sidecar.yaml`: `protocol_file_sha256` over the committed protocol bytes, reviewer identities and findings, `R`, the explore-ledger sha256, your sign-off sentence and date in your words. Name it in `freeze.freeze_manifest`.
4. Run, and paste the results in the commit body:

```
python scripts/check_g3_diff.py "$R" HEAD
python scripts/check_ledger_append_only.py --revision "$R"
cmp schemas/v3/validation_protocol.schema.json "$VIRALSCAN_PKG/src/viralscan/schemas/v3/validation_protocol.schema.json"
python scripts/validate_v3_protocol.py --phase draft
python scripts/validate_v3_protocol.py --phase training
python scripts/validate_artifact_inventory.py
python scripts/validate_claim_registry.py
```

Expect: `check_g3_diff.py` exits 0 (it fails on any path or file outside the lists); `cmp` prints nothing; the draft phase is valid; **`--phase training` must still fail** (blockers remain, fail-closed). Then ruff, mypy and the full suite. Any other result means the commit is not signed: drop it and read the failing path. `check_g3_diff.py` changes nothing; it only reports.

Undo: before push, `git reset` the branch. After merge, a freeze is undone only by a ledgered amendment.

### A7. Not part of this packet

`freeze.holdout_execution_allowed` stays `false`. It flips only at the frozen G5 run, in a later ledgered two-step freeze. Open design items (`sibling-weighted`, EBV-1/EBV-2 pairs, an abundance-ratio factor, objective weights) stay open.

## Packet B: the `v3.0.0b1` tag

Order matters. Steps B1 to B6 can run in parallel; B7 to B9 follow. Every `gh` call below targets `mdmanurung/ViralScan`.

### B1. REL-15: authors, ORCIDs, licence holder

Precondition: none. `CITATION.cff` and `pyproject.toml` still list one author, Emma Vonk (`emma.vonk@hotmail.nl`). `LICENSE` reads `Copyright (c) 2025 ViralScan`. No ORCID exists in either repo.

Decide, using the candidate block in `docs/plans/2026-12-01-owner-steps.md` ("Authors"): who, in what order (fixed after the first public tag), both ORCIDs, the licence-holder line, a public contact, and affiliations. Send the text to an agent session to apply in one commit to `CITATION.cff` (both `authors` blocks), `pyproject.toml` `authors` and `LICENSE`.

Check after the commit:

```
python scripts/check_versions.py --tag v3.0.0b1
```

```
# expect
Software versions agree; release metadata and sdist checksum remain maintainer-owned.
```

If it prints errors, a version string moved: fix before tagging. Undo: revert the commit.

### B2. RC-02: the `pypi` environment

State read on 2026-12-02: environments are `github-pages` and `testpypi` (no reviewers, no deployment policy). No `pypi`. `main` is not protected.

```
gh api repos/mdmanurung/ViralScan/environments --jq '.environments[].name'
```

```
# expect
github-pages
testpypi
```

Create `pypi` with you as required reviewer (your id from `gh api user -q .id`; it printed `10704760` for `mdmanurung` on 2026-12-02), limited to tags:

```
ID=$(gh api user -q .id)
gh api -X PUT repos/mdmanurung/ViralScan/environments/pypi --input - <<EOF
{"reviewers":[{"type":"User","id":$ID}],
 "deployment_branch_policy":{"protected_branches":false,"custom_branch_policies":true}}
EOF
gh api -X PUT repos/mdmanurung/ViralScan/environments/testpypi --input - <<EOF
{"deployment_branch_policy":{"protected_branches":false,"custom_branch_policies":true}}
EOF
gh api -X POST repos/mdmanurung/ViralScan/environments/pypi/deployment-branch-policies -f name='v*' -f type=tag
gh api -X POST repos/mdmanurung/ViralScan/environments/testpypi/deployment-branch-policies -f name='v*' -f type=tag
```

The PUT sets the policy mode first; the POST calls then add the tag pattern. The web route is Settings, Environments, "Deployment branches and tags: Selected branches and tags". Read back:

```
gh api repos/mdmanurung/ViralScan/environments/pypi --jq '{rules:[.protection_rules[].type],policy:.deployment_branch_policy}'
gh api repos/mdmanurung/ViralScan/environments/pypi/deployment-branch-policies --jq '.branch_policies[]|[.name,.type]'
```

Expect a `required_reviewers` rule, `custom_branch_policies: true`, and one policy `v*` of type `tag`. The `-f type=tag` form and the JSON body are from the GitHub REST reference; the PUT and POST were not run here.

Undo: `gh api -X DELETE repos/mdmanurung/ViralScan/environments/pypi`.

### B3. TestPyPI trusted publisher

Web only; GitHub's API cannot read it. In your TestPyPI account: Publishing, "Add a new pending publisher". Values from `release.yml`:

| field | value |
|---|---|
| project name | `ViralScan` (`pyproject.toml`) |
| owner | `mdmanurung` |
| repository | `ViralScan` |
| workflow | `release.yml` |
| environment | `testpypi` |

`v3.0.0b1` is not a bare `MAJOR.MINOR.PATCH` tag, so `release.yml` picks the `testpypi` environment and publishes to `https://test.pypi.org/legacy/`. The PyPI pending publisher (same fields, environment `pypi`) is only needed for `v3.0.0`; see C.

If it is wrong, the `publish` job fails after the image push with an OIDC error and nothing reaches TestPyPI. Undo: delete the pending publisher in the account page.

### B4. REL-11: sign-off

Precondition: B6 (conda lock) is optional here. If you rebuild the lock first, two entries below may drop.

The file `security/reviewed_exceptions.yaml` holds **7** entries on `main` `58152e86`, all `status: pending maintainer review`. (The 2026-12-01 page said 8; #280 and #282 dropped the stale ones and narrowed the rest.) A pending entry silences nothing. Read the live state:

```
python scripts/audit_locks.py
```

```
# expect (2026-12-02; needs network, no credentials, the exit code is 1 while advisories remain)
  filelock==4.1.0: exception entry is pending maintainer review (does not silence)
  pillow==12.3.0: ...
  soupsieve==2.10: ...
  tornado==6.5.10: ...
  virtualenv==21.14.5: ...
  230 registry packages queried, 5 with advisories
  setuptools==84.0.0: exception entry is pending maintainer review (does not silence)
  tornado==6.5.10: exception entry is pending maintainer review (does not silence)
  2 name-matched packages with advisories
```

The 7 entries, from the file:

| # | lock | package | pinned | ids | fixed in | why it stays |
|---|---|---|---|---|---|---|
| 1 | `environment.explicit.txt` | setuptools | 84.0.0 | 1 | 84.1.0 | in the product image; fix by conda rebuild (B6) |
| 2 | `environment.explicit.txt` | tornado | 6.5.10 | 3 | 6.6 | in the product image; fix by conda rebuild (B6) |
| 3 | `uv.lock` | filelock | 4.1.0 | 17 | 4.2.1 | Python 3.10 branch only; 4.2.1 needs Python 3.11 or newer |
| 4 | `uv.lock` | pillow | 12.3.0 | 62 | 13.0.0 | Python 3.10 branch only; 13.0.0 needs 3.11 or newer |
| 5 | `uv.lock` | soupsieve | 2.10 | 3 | 3.0.2 and 4.0.0 | Python below 3.11.5 only |
| 6 | `uv.lock` | tornado | 6.5.10 | 4 | 6.6 and 6.6.1 | Python 3.10 branch only |
| 7 | `uv.lock` | virtualenv | 21.14.5 | 25 | 21.14.7 to 21.14.10 | the fix forces `packaging >= 26.4`, which downgrades snakemake; dev tooling only |

Entries 3 to 7 sit in `uv.lock`, which the product image does not install (the image installs `environment.explicit.txt` only). The audit also finds a fourth tornado advisory in the conda lock (`GHSA-5cjw-f85j-cv6r`, fixed in 6.6.1) that entry 2 does not list. A rebuild to tornado 6.6.1 clears it; otherwise add the id to entry 2 before you sign it.

**The Python 3.10 decision.** Entries 3, 4 and 6 exist only because the package supports Python 3.10 (`requires-python >=3.10`, decision D-PY, 2026-11-17). Entry 5 (soupsieve) covers Python 3.10 to 3.11.4. Two ways out:

- Keep 3.10: sign entries 3 to 6 with their `removal_condition`. Nothing else changes.
- Drop 3.10: a code PR (`requires-python`, CI matrix, `uv lock`) removes the 3.10 branch, so entries 3, 4 and 6 go away. Entry 5 stays until Python 3.11.0 to 3.11.4 are no longer locked. This is a separate decision and PR, not a `release.yml` step.

To sign an entry, edit these fields for it in `security/reviewed_exceptions.yaml` (keep `reason`, `scope` and `removal_condition`; edit `reason` if you disagree):

```
status: reviewed
reviewer: <your name>
reviewed_on: "2026-12-<DD>"
review_by: "2027-02-01"
```

`2027-02-01` is the date `.grype.yaml` already uses; change it if you want. Check:

```
python scripts/audit_locks.py
PYTHONPATH=src python -m pytest tests/test_conda_lock.py -q
```

Expect the signed entries to print `all reviewed exceptions` and drop out of the "advisories" lines. The tests check that a reviewed entry silences only its listed ids. Do not sign an entry whose reachability you did not read. Undo: set `status` back to `pending maintainer review` and clear the three fields.

**Grype, 9 entries in `.grype.yaml`** (they gate the product image in `release.yml` and `image-audit.yml`):

| ids | package | review by |
|---|---|---|
| CVE-2007-3149, CVE-2007-5894, CVE-2026-107778, CVE-2026-40355, CVE-2026-40356 | krb5 1.22.2 | 2027-02-01 |
| CVE-2018-12886, CVE-2019-15847, CVE-2021-37322 | gcc 4.8.5 (grype misread the conda gcc 16.2.0 binary) | 2027-02-01 |
| CVE-2026-119170 | python 3.14.10 (Miniforge base interpreter, not the 3.11 pipeline env) | 2027-01-15 |

The file has no status field. Sign by committing an edit that removes the words "Owner sign-off pending (PLAN REL-11)" from the python comment and sets the review dates you want. Undo: revert.

### B5. REL-11: conda lock rebuild (setuptools, tornado)

Installs are yours, not an agent's. Work on local disk: NFS file locks break the solver here (the file header says so). The procedure is the header of `environment.image.yml`:

```
micromamba create -p /tmp/x -f environment.image.yml --override-channels \
    --channel-priority strict --dry-run --json
```

Then write each LINK `url#md5`, sorted, under `@EXPLICIT` in `environment.explicit.txt`. The 2026-11-03 solve also pinned every other package to its previously locked version (`conda-meta/pinned`), so only the security bumps moved; do the same, or you will move 400 pins. Targets: setuptools 84.1.0 or newer, tornado 6.6.1 or newer if conda-forge has it (`micromamba search -c conda-forge 'tornado>=6.6'`; not run here, micromamba is not installed on this host). No script writes the lock from the solver output; `scripts/write_explicit_lock.py <env_prefix>` writes one from an installed environment's `conda-meta` instead.

Check the new lock offline and against OSV:

```
PYTHONPATH=src python -m pytest tests/test_conda_lock.py -q
python scripts/audit_locks.py --conda-lock environment.explicit.txt
```

Expect the tests to pass and the two conda entries to disappear. Open the change as a PR: `image-audit.yml` runs on pull requests that touch `environment.explicit.txt`. Delete entries 1 and 2 from `reviewed_exceptions.yaml` in the same PR. Undo: revert the PR.

If the solve fails (the `solver_addrule` assertion hit CI on 2026-12-02), use micromamba 2.10: CI now pins `2.10.0-0` (PLAN `CI-SOLVER-01`).

### B6. Image audit on `main`

A passing run exists: id `46705162932`, `workflow_dispatch`, `main` `6b6ede32`, 2026-12-01. `main` has moved (#280 to #284), so dispatch again on the candidate:

```
gh workflow run image-audit.yml --ref main -R mdmanurung/ViralScan
gh run list -R mdmanurung/ViralScan --workflow image-audit.yml -L 1
gh run watch <run-id> -R mdmanurung/ViralScan --exit-status
```

Read it. The run is green when job "Build and scan the product image" concludes `success`. In the log, step "List high and critical image findings" prints only matches (it prints nothing when grype found none beyond the ignores). `gh run download <run-id> -R mdmanurung/ViralScan -n oci-vulnerabilities` fetches `oci-vulnerabilities.json` and `oci.sbom.spdx.json`. If it fails: read the step "Audit the product image"; a new CVE needs a fix (bump) or a reviewed `.grype.yaml` entry (B4). `release.yml` repeats this audit before any push, so a red audit blocks the tag run. Undo: nothing; the workflow does not push.

### B7. Delete the stale remote tag `v3.0.0rc1`

State: `v3.0.0rc1` points at an annotated tag object `f8e4d21c8a79b2e06503163a8e0582aa35fc4278` on commit `4da467487fcd2e58253c5d774d5a866254f295a3`. The three `Release` runs for it (2026-10-23) failed; no GitHub release exists.

```
git ls-remote --tags origin 'v3*'
git push origin :refs/tags/v3.0.0rc1
git tag -d v3.0.0rc1 2>/dev/null || true
```

Undo: `git push origin f8e4d21c8a79b2e06503163a8e0582aa35fc4278:refs/tags/v3.0.0rc1`. The later `rc1` tag (PLAN `RC-03`) is a different, later tag.

### B8. Tag and push `v3.0.0b1`

Preconditions (all must hold): B1 applied, B2 and B3 done, B4 signed, B5 merged if you chose to rebuild, B6 green on the commit you tag. `release.yml` itself checks, in order: `check_actions_pinned.py`; CI success on the exact SHA (`check_release_ci.py` needs a `main` push run of `ci.yml` for that SHA); `check_versions.py --tag`; `twine check`; `check_dist_size.py --max-mb 60`; `check_ship_scope.py`; clean wheel and sdist installs; the container build; the grype audit; the SIF build; the parity run of conda, Docker and Apptainer; publish; release assets. `sif` and `parity` have never run, so expect the first tag run to fail there. A failed run publishes nothing.

```
git fetch origin
SHA=$(git rev-parse origin/main)
gh run list -R mdmanurung/ViralScan --workflow ci.yml --branch main -L 3 --json headSha,conclusion
python scripts/check_versions.py --tag v3.0.0b1
git tag -a v3.0.0b1 "$SHA" -m "ViralScan 3.0.0b1: beta for outside laboratories, no validation claim"
git push origin v3.0.0b1
gh run watch -R mdmanurung/ViralScan --exit-status
```

The CI list must show `success` for `$SHA` (on 2026-12-02 it showed `success` for `58152e86`). Set the CHANGELOG b1 date and `CITATION.cff` `date-released` before the tag if you want them in it. If a job after `build` fails: fix on `main`, wait for green CI, then move the tag (allowed only while nothing reached TestPyPI):

```
git push origin :refs/tags/v3.0.0b1
git tag -d v3.0.0b1
git tag -a v3.0.0b1 <new SHA> -m "ViralScan 3.0.0b1: beta for outside laboratories, no validation claim"
git push origin v3.0.0b1
```

After a successful TestPyPI upload a version number cannot be reused; the next try is `v3.0.0b2` with a version bump. Check the result in a clean venv:

```
python -m venv /tmp/vs-b1 && /tmp/vs-b1/bin/pip install --pre -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ ViralScan==3.0.0b1
/tmp/vs-b1/bin/viralscan --version
```

Expect `3.0.0b1`. The run pushes `ghcr.io/mdmanurung/viralscan:v3.0.0b1` (never `latest` for a non-stable tag) and creates a prerelease on GitHub.

### B9. GHCR visibility

On 2026-12-02 `gh api /user/packages/container/viralscan` answers 404: the package does not exist until the first image push. After B8's `container` job: github.com, your profile, Packages, `viralscan`, Package settings, "Change visibility", Public. There is no REST call for this. Read back:

```
gh api /user/packages/container/viralscan --jq .visibility
```

Expect `public`. (The call needs the `read:packages` scope: `gh auth refresh -s read:packages`.) Undo: set it private in the same page.

### B10. MAIN-PROTECT

`main` is unprotected (`gh api repos/mdmanurung/ViralScan/branches/main/protection` answers 404). Settings, Branches, add a rule for `main`: require a pull request and the status checks of `ci.yml`. `release.yml` checks CI on the tagged SHA either way, so this is not a tag blocker. Read back with the same `gh api` call; expect a JSON body instead of 404. Undo: delete the rule on that page.

## Packet C: for `3.0.0`, later

None of this blocks `v3.0.0b1`. Every item is yours.

### C1. REF-11: panel archive and DOI

`src/viralscan/data_fetch.py` pins `VIRAL_DATA_DOI = "10.5281/zenodo.20112332"`. `PLAN.md` says that DOI is not registered. Both Zenodo and doi.org answered 404 on 2026-12-02. Re-check:

```
curl -s -o /dev/null -w '%{http_code}\n' https://zenodo.org/api/records/20112332
```

If it still prints `404`: build the archive with `scripts/make_panel_archive.py` (prepared, never run; it builds two identical zips, `PANEL_MANIFEST.json`, `SHA256SUMS` and draft Zenodo metadata after checking the GTFs against the corpus manifest), upload it to Zenodo, register the DOI, then either use that DOI in `data_fetch.py` or correct the pin. Required arguments: `--panel-dir`, `--out-dir`, `--version` (see `--help`; the script was not run for this page). Blocks REL-05, DOC-05 and G2.

### C2. REF-05: source-data licence

Working position (user, 2026-11-04, in `docs/reference_licences.md`): the ViralScan GTF archive is CC BY 4.0; derived GTFs get no per-record check, with an NCBI attribution and disclaimer; the 10x GRCh38-2024-A bundle is never redistributed; an Ensembl-derived index is redistributable. Left for you: a legal read before the Zenodo deposit, then set the manifest status from `unreviewed`.

### C3. STB-02: DOIs

Reserve two distinct Zenodo DOIs, software and benchmark/archive, both distinct from the reference-data DOI of C1. Give them to an agent session for `CITATION.cff` and metadata.

### C4. RC-04: laboratories

Name three outside laboratories covering the supported chemistries and a contact for each. The tester packet exists (`DEMO-01`). `MAINTAINER_CHECKLIST.md` has the evidence lines.

### C5. OPS-01 and OPS-02 values: a decision for the maintainer

Not recorded as accepted anywhere in the files. What the files say today:

| item | file | value |
|---|---|---|
| acknowledge a private report | `SECURITY.md`, `docs/release_policy.md` | seven days (written) |
| triage and confirm, with severity | `docs/release_policy.md` | "Not set (no value proposed)" |
| fix, patch release, advisory | `docs/release_policy.md` | "Not set (no value proposed)" |
| reference review interval | `docs/reference_maintenance.md` | "not set" |
| private security contact | `docs/release_policy.md` | placeholder until REL-15 |

Figures of 7 days, 90 days and 6 months have been floated for these slots. Only the 7 days is in a file. The 90 days and 6 months are not in any file and have no source in the repo. Choose a value for each of the four open rows, or leave them "not set" for 3.0.0. An agent then edits the two docs and the checklist.

### C6. Branch deletes

Both repos hold many merged branches. The lists below are the remote branches that GitHub shows with no open PR and that are either an ancestor of `origin/main` or the exact tip of a merged PR (155 in the package repo, 34 in the repro). Branches whose tip moved after the merge, and heads or bases of open PRs, are kept and not listed. The loop deletes a branch only if its remote tip still starts with the recorded SHA, so a branch that moved since 2026-12-02 is skipped.

Package repo, run in `PKG`:

```
while read -r b sha; do
  tip=$(git ls-remote origin "refs/heads/$b" | cut -f1)
  case "$tip" in "$sha"*) git push origin --delete "$b" ;; *) echo "SKIP $b (tip ${tip:-gone})" ;; esac
done <<'LIST'
codex/aa11-plan 5d31caa852d9
codex/allocation-science 941fff1ca96e
codex/anchore-triage da856d5f4eb1
codex/api-facade-01 37d61e9a21db
codex/api-facade-02 ee5d31829a5b
codex/aud3-02-calibration fa1e8e51db22
codex/barcode-01 85e298f80da4
codex/biomart-retry 89a2c72c58a6
codex/buildref-hostdup 2a60412b12a6
codex/cat28-regen 649802540aa4
codex/changelog-4pct 7d320f3371e5
codex/chem-r1len 65eb589eac77
codex/ci-fix-after-207 68aa14624c9a
codex/ci-tools-01 96eeff6005c6
codex/cli-errors 4e3e7ba4bd32
codex/cli-exit-codes 7d88b949ab50
codex/cli-mature b7870f87bac7
codex/cli-ref-restore ac284abea6f3
codex/cmdgroup-01 9d7d68712282
codex/colnames-01 e8deff157b4e
codex/config-keys-01 65f53f772fc0
codex/config-load-01 ba0abfa70952
codex/config-zero-and-cores ce35715f5937
codex/contract-defaults-01 4c05b393bb85
codex/contract-diag-01 1be31af368cc
codex/contract-fp-01 0c617429706c
codex/contract-versions-01 3ad68c9972f4
codex/cores-affinity 414b560c1348
codex/curation-move-01 513ef84cfe52
codex/dead-01 0c58c71edf7a
codex/def04-warn b816bc79d017
codex/demo-01 d1a012895262
codex/deps-and-pair-check 0538f6161680
codex/disc12-close f56d31200360
codex/disc12-metrics 31326a57206f
codex/disc14-run 9672e3b868a6
codex/disc15-states bf4c702ae709
codex/disc16-posthoc 4f929e732935
codex/disc17-plan 7cf7770e28ff
codex/dlist02-remove 748494848dbd
codex/doc09-coverage 7ea7a3548e21
codex/doc10-gate b9eab75a7670
codex/doc10-soften-dev-numbers 5b67709fc4c2
codex/docs-drift-02 40033ba6a91a
codex/docs-evidence-hpv16 18aaa176e2c5
codex/docs-minimal b575df7f3141
codex/docs-orphan-licences e67af2dc7b3c
codex/docs-release-01 ec18f58ee706
codex/drop-alias-layers 19c08b6456ea
codex/em-cell-af aa6ea6276d14
codex/emaf-parsimony 04f49dc8e00e
codex/emaf-small-cell a262456398a9
codex/errors-01 21fbbaa8a66b
codex/evid-00-unit-spec 75e12fd5736d
codex/evid-01-posthoc-record 5b3fefd332b7
codex/evid-02-splice 2f33f9daadb4
codex/evid-03-strand-qc d5588d2ca7d7
codex/evid-04-html 29261d317c3c
codex/evid-05-gene-track 598b67eaf915
codex/fetch-sra d03510684346
codex/firstrun-01 c6b3208ee6fe
codex/flags-01 0bbe138f890b
codex/golden-01 79a4b0a59786
codex/happypath-01 1fe1e3bb6aba
codex/host-loss 621fb6f9e332
codex/hostloss-starsolo-it 380b191d7a48
codex/hostresp-called 6ead9cf42ce4
codex/hyg-14-15 445882cd91d5
codex/image-cve-01 614958a66240
codex/integration-2026-11-09 9e082ec73b61
codex/kbparams-02 9ff208c07e70
codex/kbparams-guide fa32d6178bd9
codex/kmer-screen-speed f09942ede352
codex/kshv-markers 486416373aba
codex/lane-p1-release c57e5799cd27
codex/lane-p2-docs 1623a3214820
codex/lane-p3-reference d6c0093411ef
codex/lane-p4-truth-panel cdb77391ecbe
codex/lane-p5-homology 59cb3a5b8d94
codex/lane-p6-programmes 002dc40e18e6
codex/lane1-fixup 2d11a9411c02
codex/layers-01 5027250a4f1e
codex/layout-v3 99196fbbab9a
codex/lint-format-fix 5f272ce428b3
codex/living-2026-11-30 032b6c6dd2d3
codex/living-notes-2026-10-27 4f251e470dbe
codex/lock-refresh b9db82e4db00
codex/molecule-verdict-unaligned f33966e04ec7
codex/multimap-default-hybrid cfd542549b22
codex/onlist-01 51fa72e7ad31
codex/output-findability 0b1cd6290973
codex/phase2-interfaces d8c15eae3887
codex/phase3-packaging bb740f283133
codex/pixi-tidy 007c2f948af8
codex/pkg-gaps-01 5a3edd5338aa
codex/plan-close-consolidate 7330295ba767
codex/plan-hygiene-2026-11-04 508461b83484
codex/plan-post-batch b8d83becbb1e
codex/plan-recon 1fa399cc1267
codex/plan-rel45-flaky-disc18 5f7d1535f2df
codex/plan-split-borderline 1de90587631e
codex/plan-split-experiments 3fcf6f0bb261
codex/plan-stale-rows 202fd5ce7f09
codex/posthoc-safety 1ecb230c9d2e
codex/preflight-gtf 765974d8c1de
codex/prog-minmol 9e194941a7ff
codex/prog-mixed-veto 264dfecb1f3e
codex/prog-mixed-veto-binomial 5d7dade53099
codex/programs-empty 6bcb7073c0aa
codex/r35-reopen b4b997bc3090
codex/rc1-freeze b36ae6a4acc0
codex/ref13-build-reference e22aa7512f71
codex/rel-07-14-plumbing 65d38bf167a3
codex/rel-12-13-actions 136cfa29e559
codex/rel11-bump-sdist-docs 293c54e70e71
codex/rel11-cve-exception 37ac4830dba7
codex/rel11-image-audit-pass 5f37c02e1d9d
codex/rel11-pillow-imagecve e083872c4ebf
codex/rel12-13-ci d2f5c9b43911
codex/release-plan-2026-11-25 ea241c1c5dda
codex/release-plan-rc1-gate 046534411d88
codex/release-roadmap 57d04f0371fb
codex/report-na-01 cf81973db21b
codex/roadmap-2026-11-17 00f4fbba288e
codex/run-correctness 8950c4da502b
codex/run-lifecycle d08edd034a41
codex/rundir-01 0d43350d4db5
codex/sam-01 aaca6d51cf08
codex/scautoqc-after-calling b2c97f9e2f69
codex/scautoqc-gate-pass 57266e36566b
codex/scautoqc-obsm-keys 89e084945315
codex/sctk-warm-start-shim ec0e917e12b1
codex/seqio-01 36049dccb010
codex/shared-helpers 44f807901826
codex/sibling-unique 229e8bc135ed
codex/sigterm-group 57d2909bc8f4
codex/simpleaf-scope 3432af7da685
codex/split-4e 79b5f2b2a0be
codex/star-ci 4c66168f1118
codex/star-index-cds-exons cdbb46c9801b
codex/table-schema-01 207504d91ace
codex/table-schema-02 5e067f7af122
codex/tchem-5p 938f63eaf56f
codex/tchem-dropseq 3f8d0f30621d
codex/toolcheck-01 1479e93d6aad
codex/translated-verb 9c845516e71e
codex/validate-inventory e01ecb392d41
codex/validate-once-01 7de38124dfd4
codex/validate-once-02 e7ec61dd0492
codex/verdict-consumers 9ced7ee2d01f
codex/version-3.0.0b1 a02370dceb38
codex/whitelist-fold-01 4c58f8dd14c5
codex/whitelist-rule-01 adb5cd1cf5d2
codex/worker-shape-01 b725bb947066
codex/worker-shape-02 bfd2310a96f0
LIST
```

Repro repo, run in `REPRO`:

```
while read -r b sha; do
  tip=$(git ls-remote origin "refs/heads/$b" | cut -f1)
  case "$tip" in "$sha"*) git push origin --delete "$b" ;; *) echo "SKIP $b (tip ${tip:-gone})" ;; esac
done <<'LIST'
codex/aa11-oracle be1bc62fccdd
codex/backend-factorial 38224cb47a97
codex/cat30-retraction 85f0701de095
codex/claim-sha-51854ee 75ffbb2b7aa5
codex/covmap-review-c-run ca3478f2195c
codex/disc12-result b876c4e761d1
codex/disc17-metrics ce50c33192b4
codex/g4-reconcile-rescue e7494b3c34b1
codex/g5-explore-allocation cae72985b8c4
codex/grch38-ref b63d51c28281
codex/migration-close-out 8098e29ec691
codex/pin-1f13506 506d029f1090
codex/pin-6bfac94 c00e393af5b4
codex/pin-9a5f818 f20a08440f31
codex/pin-9e31c65 c91c42ff457b
codex/plan-split-borderline 32a957369b70
codex/plan-split-experiments 2d6de571e6e0
codex/reference-strategy-move 7f9369045518
codex/repin-5b419d4 a6d9a7c386b5
codex/repin-9221904 fdabf6a17f2f
codex/repin-b1 dabdd4f61a65
codex/repin-de55424 d426a68d7bb1
codex/repin-f6aa5c0 9c82c4962e65
codex/round-2026-11-02-cat0840 946e191c2da3
codex/round-2026-11-02-dsr0304 a131e7ea2fc1
codex/round-2026-11-02-dsr0607 6ed17f6aa849
codex/round-2026-11-02-host05 ecd9a6b4ba45
codex/round-2026-11-02-hsv1 d1acd40c52fe
codex/round-2026-11-02-kshv 3463fe5e3908
codex/round-2026-11-02-sens 86bf98f9b013
codex/split-4e-intake 785f3dc654ab
codex/stage5-script-paths 798edece3b06
codex/star-label-audit 80db5e9eec60
codex/tracker-resync-2026-10-27 b761cf68c014
LIST
```

Undo: `git push origin <sha>:refs/heads/<branch>` restores a branch while GitHub still holds the commit. Keep this page's list as the record. Branches kept on purpose in the repro: `codex/cmp-simpleaf` (earlier home of the PFR-20 evidence script, now in repro `main` through PR 50), `codex/lane-r2-veto-strand`, `codex/param-consensus`, `codex/round-2026-11-10-stage12` and the others with unmerged tips.

Local worktrees and local branches are the agent's to prune, not part of this packet.

## What changed since 2026-12-01

- Merged: package #276 (`fetch-sra`), #277 (STAR CDS exon fix), #278 (roadmap and owner steps), #279, #280 (uv.lock bumps, sdist docs), #281 (HYG-14, HYG-15), #282 (soupsieve, 3.10 exceptions), #283 (docs and CLI drift tests), #284 (micromamba 2.10 pin). Still open: #195 and #275.
- `reviewed_exceptions.yaml` has 7 entries, not 8. Five of them (3 to 7 above) are `uv.lock` leftovers on the Python 3.10 branch and below Python 3.11.5; the 3.11 and newer branch is fixed.
- Repro #35 is MERGEABLE now (the roadmap said CONFLICTING).
- Chain tip is `e20ac30e` with `DEV-051` (was `04ad7650`, `DEV-049`; `9dc54a51` before the test-only merge-down commits). `DEV-050` and `DEV-051` add `PFR-21` to `PFR-23`, move `PFR-20` evidence to location `repo` (no `work-tree` entry is left), and move `pre_freeze_runs.inventory_sha256` to `541134ab` and `frozen_inputs.contract_sha256` to `af8b77a6`. New open owner items: seed `20261104` (`PFR-21`), the `GSE351695` check for `PFR-22`, and `PFR-23` / `DEV-051` confirms (A1).
- The image audit passed on `main` `6b6ede32` (run `46705162932`). `main` moved since; dispatch again (B6).
- The `GHCR` package does not exist yet (404).
