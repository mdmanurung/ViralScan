"""Tests for the GTF-parsing logic in scripts/analysis.py.

``analysis.py`` now guards its Snakemake wiring behind ``run(ctx)``, so it is
importable directly. These tests exercise:

1. The real ``analysis.extract_gene_ids`` parser (via thin wrappers below).
2. The data/ GTF files bundled in the package (spot-check a few).
3. The ``_count_unique_genes`` / ``_count_lines`` helpers from menu.py.
4. The real ``obtain_gtf`` via ``runpy`` with a faked ``snakemake`` global.

Running these tests requires only the standard Python packages available in
the PYTHONPATH=src mode documented in CLAUDE.md — no Snakemake runtime.
"""

from __future__ import annotations

import runpy
import textwrap
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

# ---------------------------------------------------------------------------
# Thin wrappers over the REAL GTF-parsing core (analysis.extract_gene_ids).
# These used to be mirror re-implementations; analysis.py is now importable
# without Snakemake, so the tests exercise the production code directly.
# ---------------------------------------------------------------------------
from viralscan._internal.scripts.analysis import extract_gene_ids


def _parse_gtf_file(path: Path) -> set[str]:
    """Return the set of gene_id values from a GTF file, via the real parser."""
    with open(path) as fh:
        return extract_gene_ids(fh)


def _parse_gtf_text(text: str) -> set[str]:
    """Same as _parse_gtf_file but from a raw string, via the real parser."""
    return extract_gene_ids(text.splitlines())


# ---------------------------------------------------------------------------
# GTF text parsing — unit tests with synthetic fixtures
# ---------------------------------------------------------------------------


class TestParseGtfText:
    GTF_SINGLE = textwrap.dedent(
        """\
        # comment line — must be skipped
        NC_002021\t.\tgene\t1\t2280\t.\t+\t.\tgene_id "NC_002021"; transcript_id "NC_002021";
        NC_002021\t.\texon\t1\t2280\t.\t+\t.\tgene_id "NC_002021"; transcript_id "NC_002021";
        """
    )

    GTF_MULTI = textwrap.dedent(
        """\
        NC_001477\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_001477"; transcript_id "NC_001477";
        NC_001612\t.\tgene\t1\t200\t.\t+\t.\tgene_id "NC_001612"; transcript_id "NC_001612";
        NC_001612\t.\texon\t1\t200\t.\t+\t.\tgene_id "NC_001612"; transcript_id "NC_001612";
        """
    )

    GTF_COMMENT_ONLY = "# comment\n# another comment\n"

    GTF_EMPTY = ""

    def test_single_gene_extracted(self) -> None:
        result = _parse_gtf_text(self.GTF_SINGLE)
        assert result == {"NC_002021"}

    def test_comment_lines_skipped(self) -> None:
        result = _parse_gtf_text(self.GTF_SINGLE)
        assert len(result) == 1  # only one unique gene_id

    def test_multiple_genes_extracted(self) -> None:
        result = _parse_gtf_text(self.GTF_MULTI)
        assert result == {"NC_001477", "NC_001612"}

    def test_duplicate_gene_ids_deduplicated(self) -> None:
        # NC_001612 appears twice (gene + exon rows) — must appear once in the set
        result = _parse_gtf_text(self.GTF_MULTI)
        assert len(result) == 2

    def test_comment_only_file_returns_empty_set(self) -> None:
        assert _parse_gtf_text(self.GTF_COMMENT_ONLY) == set()

    def test_empty_file_returns_empty_set(self) -> None:
        assert _parse_gtf_text(self.GTF_EMPTY) == set()

    def test_gene_id_is_second_quoted_token(self) -> None:
        # Verify the splitting logic: gene_id "<value>"
        gtf = 'NC_TEST\t.\tgene\t1\t100\t.\t+\t.\tgene_id "MY_GENE"; transcript_id "T1";\n'
        assert _parse_gtf_text(gtf) == {"MY_GENE"}


# ---------------------------------------------------------------------------
# GTF file writing and reading round-trip via tmp_path
# ---------------------------------------------------------------------------


class TestGtfFileRoundTrip:
    def _write_gtf(self, tmp_path: Path, content: str, name: str = "test.gtf") -> Path:
        p = tmp_path / name
        p.write_text(content)
        return p

    def test_file_parse_matches_text_parse(self, tmp_path: Path) -> None:
        content = (
            'NC_001918\t.\tgene\t1\t300\t.\t+\t.\tgene_id "NC_001918"; transcript_id "NC_001918";\n'
        )
        p = self._write_gtf(tmp_path, content)
        assert _parse_gtf_file(p) == _parse_gtf_text(content)

    def test_multiple_files_union(self, tmp_path: Path) -> None:
        f1 = self._write_gtf(
            tmp_path,
            'NC_A\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_A"; transcript_id "NC_A";\n',
            "a.gtf",
        )
        f2 = self._write_gtf(
            tmp_path,
            'NC_B\t.\tgene\t1\t200\t.\t+\t.\tgene_id "NC_B"; transcript_id "NC_B";\n',
            "b.gtf",
        )
        combined: set[str] = set()
        for fp in [f1, f2]:
            combined |= _parse_gtf_file(fp)
        assert combined == {"NC_A", "NC_B"}

    def test_user_gtf_merged_with_existing(self, tmp_path: Path) -> None:
        base = self._write_gtf(
            tmp_path,
            'NC_BUILT\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_BUILT"; transcript_id "NC_BUILT";\n',
            "base.gtf",
        )
        user = self._write_gtf(
            tmp_path,
            'NC_USER\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_USER"; transcript_id "NC_USER";\n',
            "user.gtf",
        )
        result: set[str] = set()
        for fp in [base, user]:
            result |= _parse_gtf_file(fp)
        assert "NC_BUILT" in result
        assert "NC_USER" in result


# ---------------------------------------------------------------------------
# Bundled data/ GTFs — smoke-check a few known files
# ---------------------------------------------------------------------------


class TestBundledGtfs:
    @pytest.fixture
    def data_dir(self) -> Path:
        here = Path(__file__).resolve().parent.parent
        d = here / "src" / "viralscan" / "data"
        assert d.is_dir(), f"data/ directory not found at {d}"
        return d

    @pytest.mark.local_only
    def test_data_dir_has_gtf_files(self, data_dir: Path) -> None:
        gtfs = list(data_dir.glob("*.gtf"))
        if not gtfs:
            pytest.skip(
                "Viral GTFs are fetched from Zenodo (`viralscan data fetch`), not bundled; "
                "none present in this checkout."
            )
        assert len(gtfs) > 0

    def test_dengue_style_gtf_parseable(self, tmp_path: Path) -> None:
        # Stands in for the gitignored Denguevirus_NC_001477.gtf, which a clean checkout lacks.
        dengue = tmp_path / "Denguevirus_NC_001477.gtf"
        dengue.write_text(
            'NC_001477.1\t.\tgene\t95\t10273\t.\t+\t.\tgene_id "DENV_polyprotein"; '
            'transcript_id "DENV_polyprotein";\n'
        )
        result = _parse_gtf_file(dengue)
        # The Dengue GTF uses DENV_ gene_id prefixes (not the chromosome accession).
        assert any("DENV" in acc for acc in result)

    @pytest.mark.local_only
    def test_all_bundled_gtfs_parseable(self, data_dir: Path) -> None:
        """Every bundled GTF must be parseable without raising exceptions."""
        gtfs = list(data_dir.glob("*.gtf"))
        errors = []
        for p in gtfs:
            try:
                result = _parse_gtf_file(p)
                assert isinstance(result, set)
            except Exception as exc:
                errors.append(f"{p.name}: {exc}")
        assert not errors, "Errors in bundled GTFs:\n" + "\n".join(errors)

    @pytest.mark.local_only
    def test_bundled_gtfs_produce_non_empty_sets(self, data_dir: Path) -> None:
        """Each bundled GTF should yield at least one accession."""
        gtfs = list(data_dir.glob("*.gtf"))
        empty = [p.name for p in gtfs if not _parse_gtf_file(p)]
        assert not empty, f"GTFs that yielded no accessions: {empty}"


# ---------------------------------------------------------------------------
# _count_lines / _count_unique_genes from menu.py
# ---------------------------------------------------------------------------


class TestMenuHelpers:
    def test_count_lines(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _count_lines

        p = tmp_path / "f.txt"
        p.write_text("line1\nline2\nline3\n")
        assert _count_lines(str(p)) == 3

    def test_count_lines_empty_file(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _count_lines

        p = tmp_path / "empty.txt"
        p.write_text("")
        assert _count_lines(str(p)) == 0

    def test_count_unique_genes(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _count_unique_genes

        # Format: transcript\tgene\tname
        content = (
            "T1\tG1\tgene1\n"
            "T2\tG1\tgene1\n"  # same (G1, gene1) — duplicate
            "T3\tG2\tgene2\n"
        )
        p = tmp_path / "t2g.txt"
        p.write_text(content)
        assert _count_unique_genes(str(p)) == 2

    def test_count_unique_genes_empty(self, tmp_path: Path) -> None:
        from viralscan._internal.menu import _count_unique_genes

        p = tmp_path / "empty.txt"
        p.write_text("")
        assert _count_unique_genes(str(p)) == 0


# ---------------------------------------------------------------------------
# Audit §2.2 — gene_id extracted by attribute name, not position
# ---------------------------------------------------------------------------


class TestGtfGeneIdAttributeOrder:
    """Audit §2.2: gene_id must be extracted by attribute name, not first-quote position.

    Regression for: https://github.com/mdmanurung/ViralScan-reproducibility/blob/main/audits/2026-05-08-full-pipeline.md §2.2
    """

    def test_gene_id_extracted_when_preceded_by_other_attribute(self) -> None:
        """
        GIVEN: a GTF line where a quoted attribute (source "NCBI") precedes gene_id
        WHEN:  _parse_gtf_text processes the line
        THEN:  the gene_id value "NC_123" is returned, not the source value "NCBI"
        """
        gtf = 'NC_TEST\t.\tgene\t1\t100\t.\t+\t.\tsource "NCBI"; gene_id "NC_123";\n'
        result = _parse_gtf_text(gtf)
        assert result == {"NC_123"}, (
            f"Expected {{'NC_123'}} but got {result!r}. "
            "GTF parser is taking the first quoted token instead of the gene_id value."
        )

    def test_no_gene_id_attribute_yields_empty_set(self) -> None:
        """GTF lines with no gene_id attribute must not crash and must return nothing."""
        gtf = 'NC_TEST\t.\tgene\t1\t100\t.\t+\t.\tsource "NCBI"; transcript_id "T1";\n'
        result = _parse_gtf_text(gtf)
        assert result == set(), f"Expected empty set, got {result!r}"

    def test_gene_id_extracted_when_last_attribute(self) -> None:
        """gene_id as the last attribute must still be parsed correctly."""
        gtf = 'NC_TEST\t.\texon\t1\t100\t.\t+\t.\ttranscript_id "T1"; gene_id "NC_456";\n'
        result = _parse_gtf_text(gtf)
        assert result == {"NC_456"}, f"Expected NC_456, got {result!r}"

    def test_gene_id_file_parse_adversarial(self, tmp_path: Path) -> None:
        """Same adversarial line parsed from a file must yield correct gene_id."""
        p = tmp_path / "adversarial.gtf"
        p.write_text('NC_TEST\t.\tgene\t1\t100\t.\t+\t.\tsource "NCBI"; gene_id "NC_789";\n')
        result = _parse_gtf_file(p)
        assert result == {"NC_789"}, f"Expected NC_789, got {result!r}"


class TestAnalysisScriptDataCache:
    def test_custom_gtf_runs_without_zenodo_cache(self, tmp_path: Path, monkeypatch) -> None:
        """Custom GTF workflows must not require the external Zenodo panel cache."""
        from viralscan._internal import data_fetch

        def missing_cache(cache_dir=None):
            raise data_fetch.ViralScanDataError("missing test cache")

        monkeypatch.setattr(data_fetch, "ensure_viral_data", missing_cache)

        user_gtf = tmp_path / "custom.gtf"
        user_gtf.write_text('NC_USER\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_USER";\n')

        output = tmp_path / "out"
        (output / "log").mkdir(parents=True)
        config_path = tmp_path / "config.yaml"
        config_path.write_text(yaml.safe_dump({"output": f"{output}/", "gtf": str(user_gtf)}))

        snakemake = SimpleNamespace(params=SimpleNamespace(configfile=str(config_path)))
        script = (
            Path(__file__).resolve().parent.parent
            / "src"
            / "viralscan"
            / "_internal"
            / "scripts"
            / "analysis.py"
        )
        runpy.run_path(str(script), init_globals={"snakemake": snakemake})

        ids = set((output / "results" / "analysis_genes.txt").read_text().split())
        assert "NC_USER" in ids
        # The expanded anellovirus panel is always included; see obtain_gtf.
        assert any(i.endswith("_gene1") for i in ids)

    def test_string_none_gtf_is_treated_as_unset(self, tmp_path: Path, monkeypatch) -> None:
        """Snakemake string sentinels for unset GTF must not be parsed as file paths."""
        from viralscan._internal import data_fetch

        cache_dir = tmp_path / "cache"
        cache_dir.mkdir()
        (cache_dir / "panel.gtf").write_text(
            'NC_CACHE\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_CACHE";\n'
        )
        monkeypatch.setattr(data_fetch, "ensure_viral_data", lambda cache_dir_arg=None: cache_dir)

        output = tmp_path / "out"
        (output / "log").mkdir(parents=True)
        config_path = tmp_path / "config.yaml"
        config_path.write_text(yaml.safe_dump({"output": f"{output}/", "gtf": "None"}))

        snakemake = SimpleNamespace(params=SimpleNamespace(configfile=str(config_path)))
        script = (
            Path(__file__).resolve().parent.parent
            / "src"
            / "viralscan"
            / "_internal"
            / "scripts"
            / "analysis.py"
        )
        runpy.run_path(str(script), init_globals={"snakemake": snakemake})

        ids = set((output / "results" / "analysis_genes.txt").read_text().split())
        assert "NC_CACHE" in ids
        assert any(i.endswith("_gene1") for i in ids)

    def test_configured_data_cache_dir_is_used(self, tmp_path: Path, monkeypatch) -> None:
        """analysis.py must honor config['data_cache_dir'] for shared panel caches."""
        from viralscan._internal import data_fetch

        cache_root = tmp_path / "shared-cache"
        data_dir = cache_root / "data"
        data_dir.mkdir(parents=True)
        (data_dir / "panel.gtf").write_text(
            'NC_CACHE\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_SHARED";\n'
        )
        seen_cache_dirs = []

        def configured_cache(cache_dir=None):
            seen_cache_dirs.append(cache_dir)
            return data_dir

        monkeypatch.setattr(data_fetch, "ensure_viral_data", configured_cache)

        output = tmp_path / "out"
        (output / "log").mkdir(parents=True)
        config_path = tmp_path / "config.yaml"
        config_path.write_text(
            yaml.safe_dump(
                {
                    "output": f"{output}/",
                    "gtf": None,
                    "data_cache_dir": str(cache_root),
                }
            )
        )

        snakemake = SimpleNamespace(params=SimpleNamespace(configfile=str(config_path)))
        script = (
            Path(__file__).resolve().parent.parent
            / "src"
            / "viralscan"
            / "_internal"
            / "scripts"
            / "analysis.py"
        )
        runpy.run_path(str(script), init_globals={"snakemake": snakemake})

        assert seen_cache_dirs == [str(cache_root)]
        ids = set((output / "results" / "analysis_genes.txt").read_text().split())
        assert "NC_SHARED" in ids
        assert any(i.endswith("_gene1") for i in ids)

    def test_comma_separated_custom_gtfs_are_all_parsed(self, tmp_path: Path, monkeypatch) -> None:
        """All custom GTFs listed in a comma-separated config value must be parsed."""
        from viralscan._internal import data_fetch

        def missing_cache(cache_dir=None):
            raise data_fetch.ViralScanDataError("missing test cache")

        monkeypatch.setattr(data_fetch, "ensure_viral_data", missing_cache)

        user_a = tmp_path / "custom_a.gtf"
        user_b = tmp_path / "custom_b.gtf"
        user_a.write_text('NC_A\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_A";\n')
        user_b.write_text('NC_B\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_B";\n')

        output = tmp_path / "out"
        (output / "log").mkdir(parents=True)
        config_path = tmp_path / "config.yaml"
        config_path.write_text(
            yaml.safe_dump({"output": f"{output}/", "gtf": f"{user_a},{user_b}"})
        )

        snakemake = SimpleNamespace(params=SimpleNamespace(configfile=str(config_path)))
        script = (
            Path(__file__).resolve().parent.parent
            / "src"
            / "viralscan"
            / "_internal"
            / "scripts"
            / "analysis.py"
        )
        runpy.run_path(str(script), init_globals={"snakemake": snakemake})

        ids = set((output / "results" / "analysis_genes.txt").read_text().split())
        assert {"NC_A", "NC_B"} <= ids
        # Both custom GTFs are parsed, and the anellovirus panel is added too.
        assert any(i.endswith("_gene1") for i in ids)

    def test_missing_custom_gtf_raises_file_not_found(self, tmp_path: Path, monkeypatch) -> None:
        """A missing custom GTF path should fail clearly instead of being skipped."""
        from viralscan._internal import data_fetch

        def missing_cache(cache_dir=None):
            raise data_fetch.ViralScanDataError("missing test cache")

        monkeypatch.setattr(data_fetch, "ensure_viral_data", missing_cache)

        output = tmp_path / "out"
        (output / "log").mkdir(parents=True)
        missing_gtf = tmp_path / "missing.gtf"
        config_path = tmp_path / "config.yaml"
        config_path.write_text(yaml.safe_dump({"output": f"{output}/", "gtf": str(missing_gtf)}))

        snakemake = SimpleNamespace(params=SimpleNamespace(configfile=str(config_path)))
        script = (
            Path(__file__).resolve().parent.parent
            / "src"
            / "viralscan"
            / "_internal"
            / "scripts"
            / "analysis.py"
        )

        with pytest.raises(FileNotFoundError, match="missing.gtf"):
            runpy.run_path(str(script), init_globals={"snakemake": snakemake})


class TestAnalysisReadsTheBuildManifest:
    """CAT-06: the index's build manifest, not the Zenodo panel, supplies viral IDs."""

    @pytest.fixture
    def no_panel(self, monkeypatch):
        """Fail loudly if the bundled panel is touched."""
        from viralscan._internal.scripts import analysis

        def boom(cache_dir=None):
            raise AssertionError("ensure_viral_data must not run when a manifest exists")

        monkeypatch.setattr(analysis, "ensure_viral_data", boom)

    def _config(self, tmp_path: Path, gtf=None):
        from viralscan._internal.runconfig import RunConfig

        (tmp_path / "out" / "log").mkdir(parents=True, exist_ok=True)
        return RunConfig(
            output=f"{tmp_path / 'out'}/",
            index=str(tmp_path / "index.idx"),
            gtf=gtf,
            anellovirus_gene_ids=False,
        )

    def _ids(self, tmp_path: Path) -> list[str]:
        return (tmp_path / "out" / "results" / "analysis_genes.txt").read_text().split()

    def test_manifest_supplies_ids_with_versions_and_skips_the_panel(
        self, tmp_path: Path, no_panel
    ) -> None:
        from viralscan._internal.scripts import analysis
        from viralscan._internal.virus_identity import write_build_manifest

        write_build_manifest(
            tmp_path / "index.idx", ["ENSG1.1"], ["NC_007605.1_gene1", "VIRUS_G.2"]
        )
        result = analysis.obtain_gtf(self._config(tmp_path))
        # Versions are kept: `load_build_manifest` would strip the trailing ``.2``.
        assert result == {"NC_007605.1_gene1", "VIRUS_G.2"}
        assert self._ids(tmp_path) == ["NC_007605.1_gene1", "VIRUS_G.2"]

    def test_output_dir_without_trailing_separator(self, tmp_path: Path, no_panel) -> None:
        """A-13: results/analysis_genes.txt is joined with pathlib, not by string concatenation."""
        from types import SimpleNamespace

        from viralscan._internal.scripts import analysis
        from viralscan._internal.virus_identity import write_build_manifest

        write_build_manifest(tmp_path / "index.idx", ["ENSG1.1"], ["NC_A.1_gene1"])
        (tmp_path / "out" / "log").mkdir(parents=True)
        config = SimpleNamespace(
            output=str(tmp_path / "out"),  # no trailing separator
            index=str(tmp_path / "index.idx"),
            gtf=None,
            anellovirus_gene_ids=False,
        )
        assert analysis.obtain_gtf(config) == {"NC_A.1_gene1"}  # type: ignore[arg-type]
        assert self._ids(tmp_path) == ["NC_A.1_gene1"]

    def test_manifest_is_unioned_with_a_custom_gtf(self, tmp_path: Path, no_panel) -> None:
        from viralscan._internal.scripts import analysis
        from viralscan._internal.virus_identity import write_build_manifest

        write_build_manifest(tmp_path / "index.idx", ["ENSG1.1"], ["NC_A.1_gene1"])
        user_gtf = tmp_path / "custom.gtf"
        user_gtf.write_text('NC_USER\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_USER";\n')
        result = analysis.obtain_gtf(self._config(tmp_path, gtf=str(user_gtf)))
        assert result == {"NC_A.1_gene1", "NC_USER"}

    def test_gzipped_custom_gtf_is_read(self, tmp_path: Path, no_panel) -> None:
        import gzip

        from viralscan._internal.scripts import analysis
        from viralscan._internal.virus_identity import write_build_manifest

        write_build_manifest(tmp_path / "index.idx", ["ENSG1.1"], ["NC_A.1_gene1"])
        user_gtf = tmp_path / "custom.gtf.gz"
        with gzip.open(user_gtf, "wt", encoding="utf-8") as handle:
            handle.write('NC_USER\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_USER";\n')
        result = analysis.obtain_gtf(self._config(tmp_path, gtf=str(user_gtf)))
        assert result == {"NC_A.1_gene1", "NC_USER"}

    def test_no_manifest_keeps_the_panel_path(self, tmp_path: Path, monkeypatch) -> None:
        from viralscan._internal.scripts import analysis

        panel = tmp_path / "panel"
        panel.mkdir()
        (panel / "p.gtf").write_text('NC_P\t.\tgene\t1\t100\t.\t+\t.\tgene_id "NC_P";\n')
        monkeypatch.setattr(analysis, "ensure_viral_data", lambda cache_dir=None: panel)
        assert analysis.obtain_gtf(self._config(tmp_path)) == {"NC_P"}

    def test_no_manifest_and_no_panel_still_raises(self, tmp_path: Path, monkeypatch) -> None:
        from viralscan._internal import data_fetch
        from viralscan._internal.scripts import analysis

        def missing(cache_dir=None):
            raise data_fetch.ViralScanDataError("missing test cache")

        monkeypatch.setattr(analysis, "ensure_viral_data", missing)
        with pytest.raises(RuntimeError, match="missing test cache"):
            analysis.obtain_gtf(self._config(tmp_path))


class TestVirusIdentityTableIsWritten:
    """MECH-A step 3: the analysis step writes results/virus_identity.tsv."""

    def _run(self, tmp_path: Path, monkeypatch, t2g_lines: list[str]) -> Path:
        from viralscan._internal.run_context import RunContext
        from viralscan._internal.runconfig import RunConfig
        from viralscan._internal.scripts import analysis

        cache_dir = tmp_path / "cache"
        cache_dir.mkdir()
        (cache_dir / "panel.gtf").write_text(
            'NC_007605.1\t.\tgene\t1\t100\t.\t+\t.\tgene_id "EPSTEIN_HHV4_BZLF1";\n'
        )
        monkeypatch.setattr(analysis, "ensure_viral_data", lambda cache_dir_arg=None: cache_dir)
        t2g = tmp_path / "t2g.txt"
        t2g.write_text("".join(line + "\n" for line in t2g_lines))
        output = tmp_path / "out"
        (output / "log").mkdir(parents=True)
        config = RunConfig(output=f"{output}/", transcripts=str(t2g), anellovirus_gene_ids=False)
        analysis.run(RunContext.from_config(config))
        return output / "results" / "virus_identity.tsv"

    def test_table_resolves_the_index_genes(self, tmp_path: Path, monkeypatch) -> None:
        from viralscan._internal.virus_identity import VirusIdentityTable

        path = self._run(
            tmp_path,
            monkeypatch,
            [
                "ENST1.1\tENSG1.1\t\t\tENST1.1\t1\t400\t+",
                "tx1\tEPSTEIN_HHV4_BZLF1\tBZLF1\t\tNC_007605.1\t1\t100\t+",
            ],
        )
        genes = VirusIdentityTable.read_tsv(path).by_gene()
        assert genes["EPSTEIN_HHV4_BZLF1"].status == "catalogued"
        assert genes["EPSTEIN_HHV4_BZLF1"].virus_name == "Epstein-Barr virus"
        assert genes["ENSG1.1"].status == "host"

    def test_an_index_without_viral_genes_stops_the_run(self, tmp_path: Path, monkeypatch) -> None:
        with pytest.raises(ValueError, match="No viral gene"):
            self._run(tmp_path, monkeypatch, ["ENST1.1\tENSG1.1\t\t\tENST1.1\t1\t400\t+"])
