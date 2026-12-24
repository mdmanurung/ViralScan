"""Tests for the bundled agent skill and ``ViralScan-install-skills`` entry point."""

from __future__ import annotations

from pathlib import Path

import pytest

from viralscan._skills import install as skill_install


def test_print_path_exposes_bundled_skill(capsys: pytest.CaptureFixture[str]) -> None:
    rc = skill_install.main(["--print-path"])
    assert rc == 0
    out = Path(capsys.readouterr().out.strip())
    assert (out / "SKILL.md").is_file()
    assert (out / "references" / "cli.md").is_file()
    assert (out / "references" / "python-api.md").is_file()
    assert (out / "references" / "run-outputs.md").is_file()


def test_dest_install_check_force_and_idempotency(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    dest = tmp_path / "custom" / "viralscan"
    source = skill_install.source_dir()

    assert skill_install.main(["--check", "--dest", str(dest)]) == 1

    assert skill_install.main(["--dest", str(dest)]) == 0
    assert (dest / "SKILL.md").read_bytes() == (source / "SKILL.md").read_bytes()
    assert (dest / "references" / "cli.md").read_bytes() == (
        source / "references" / "cli.md"
    ).read_bytes()

    # Re-run is idempotent and --check matches.
    assert skill_install.main(["--dest", str(dest)]) == 0
    assert skill_install.main(["--check", "--dest", str(dest)]) == 0

    # Divergent target fails without --force and is repaired with --force.
    (dest / "SKILL.md").write_text("modified", encoding="utf-8")
    assert skill_install.main(["--check", "--dest", str(dest)]) == 1
    assert skill_install.main(["--dest", str(dest)]) == 1
    assert skill_install.main(["--force", "--dest", str(dest)]) == 0
    assert (dest / "SKILL.md").read_bytes() == (source / "SKILL.md").read_bytes()
    capsys.readouterr()


def test_agent_claude_and_codex_destinations(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    claude_dir = tmp_path / "claude_cfg"
    monkeypatch.setenv("CLAUDE_CONFIG_DIR", str(claude_dir))
    assert skill_install.main(["--agent", "claude"]) == 0
    assert (claude_dir / "skills" / "viralscan" / "SKILL.md").is_file()

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    assert skill_install.main(["--agent", "codex"]) == 0
    assert (tmp_path / "home" / ".agents" / "skills" / "viralscan" / "SKILL.md").is_file()


def test_no_args_returns_nonzero() -> None:
    assert skill_install.main([]) == 1


def test_force_refuses_to_wipe_a_directory_that_is_not_a_skill(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # A skills directory holds other skills and has no SKILL.md of its own.
    skills = tmp_path / "skills"
    (skills / "other-skill").mkdir(parents=True)
    keep = skills / "other-skill" / "SKILL.md"
    keep.write_text("keep me", encoding="utf-8")

    assert skill_install.main(["--force", "--dest", str(skills)]) == 1
    assert keep.read_text(encoding="utf-8") == "keep me"
    assert "SKILL.md" in capsys.readouterr().err
