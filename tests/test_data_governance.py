from pathlib import Path

from scripts.check_data_governance import violations

ROOT = Path(__file__).resolve().parents[1]


def test_rejects_restricted_artifacts_and_ship_scope_paths(tmp_path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    (tmp_path / "src").mkdir()
    (tmp_path / "src" / "module.py").write_text('PATH = "/exports/private/data"')
    problems = violations(
        [Path("patient.fastq.gz"), Path("src/module.py")], [Path("src/module.py")]
    )
    assert any("restricted biological artifact" in item for item in problems)
    assert any("institutional absolute path" in item for item in problems)


def test_rejects_institutional_paths_in_allowlisted_docs(tmp_path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    (tmp_path / "tests").mkdir()
    (tmp_path / "tests" / "fixture.tsv").write_text("synthetic")
    (tmp_path / "docs").mkdir()
    (tmp_path / "docs" / "plan.md").write_text("/exports/example")
    problems = violations([Path("tests/fixture.tsv"), Path("docs/plan.md")], [Path("docs/plan.md")])
    assert any("institutional absolute path" in item for item in problems)


def test_rejects_private_sample_identifiers_in_ship_scope(tmp_path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    (tmp_path / "docs").mkdir()
    sample_id = "-".join(("LUM", "SJ", "x213", "g"))
    (tmp_path / "docs" / "panel.md").write_text(f"measured on {sample_id}")
    problems = violations([Path("docs/panel.md")], [Path("docs/panel.md")])
    assert any("private sample identifier" in item for item in problems)


def test_allows_only_checksum_pinned_synthetic_fastq_fixtures(monkeypatch) -> None:
    monkeypatch.chdir(ROOT)
    fixtures = [
        Path("tests/data/evidence_tiny/R1.fastq"),
        Path("tests/data/evidence_tiny/R2.fastq"),
    ]
    assert violations(fixtures, []) == []


def test_rejects_tampered_synthetic_fastq_fixture(tmp_path, monkeypatch) -> None:
    monkeypatch.chdir(tmp_path)
    fixture = tmp_path / "tests/data/evidence_tiny/R1.fastq"
    fixture.parent.mkdir(parents=True)
    fixture.write_text("not the pinned synthetic fixture\n")
    problems = violations([Path("tests/data/evidence_tiny/R1.fastq")], [])
    assert problems == [
        "restricted biological artifact is tracked: tests/data/evidence_tiny/R1.fastq"
    ]


def test_url_path_parts_are_not_institutional_paths() -> None:
    from scripts.governance_utils import institutional_path_errors

    url = "https://www.ncbi.nlm.nih.gov/home/about/policies/"
    assert institutional_path_errors(url, "doc") == []
    assert institutional_path_errors(f"see {url} and /home/someone/x", "doc") != []


def test_git_snapshot_requires_a_full_commit_sha_and_a_hex_digest() -> None:
    from scripts.governance_utils import git_snapshot_errors, relative_path_error

    digest = "0" * 64
    for rev in ("HEAD", "main", "-h", "abc1234"):
        errors = git_snapshot_errors(ROOT, rev, "README.md", digest, context="t")
        assert errors and "40" in errors[0], rev
    full = "a" * 40
    errors = git_snapshot_errors(ROOT, full, "README.md", "XYZ", context="t")
    assert errors and "sha256" in errors[0]
    for path in ("a//b", "./a", "a/./b", "a/b/"):
        assert relative_path_error(path), path
    assert relative_path_error("a/b") == ""
