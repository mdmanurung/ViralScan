"""CI-SKIP-01: the integration job fails when a tool-gated test skips."""

from pathlib import Path

import yaml

from scripts.check_integration_skips import missing_tool_skips

ROOT = Path(__file__).resolve().parents[1]

LOG = """\
tests/integration/test_x.py ....s
=========================== short test summary info ===========================
SKIPPED [1] tests/integration/test_tiny_end_to_end.py:108: Required binaries not on PATH: kb
SKIPPED [2] tests/integration/test_exact_lineage.py:93: Evidence-chain binaries not on PATH: STAR
SKIPPED [1] tests/integration/test_competitor_evidence.py:17: missing tools: ['x']
SKIPPED [1] tests/integration/test_golden_outputs.py:28: golden digests rewritten
SKIPPED [1] tests/integration/test_strand_replay_kallisto.py:62: kallisto not on PATH
"""


def test_tool_missing_skips_are_found() -> None:
    found = missing_tool_skips(LOG.splitlines())
    assert len(found) == 4
    assert all("golden digests" not in line for line in found)


def test_other_skips_and_clean_logs_pass() -> None:
    assert missing_tool_skips(["SKIPPED [1] a.py:1: golden digests rewritten"]) == []
    assert missing_tool_skips(["3 passed in 1.0s"]) == []


def test_ci_integration_job_runs_the_guard() -> None:
    ci = yaml.safe_load((ROOT / ".github/workflows/ci.yml").read_text())
    steps = ci["jobs"]["integration"]["steps"]
    runs = "\n".join(step.get("run", "") for step in steps)
    assert "scripts/check_integration_skips.py" in runs
    assert "command -v kb kallisto bustools" in runs
