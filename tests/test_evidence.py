"""Tests for viral read-evidence tracing and extraction (pure logic)."""

from __future__ import annotations

import csv
import gzip

import pytest

from tests._fastq import write_fastq
from viralscan._internal.evidence import (
    _alignment_qc_from_text,
    _is_low_complexity,
    _parse_blast_output,
    _parse_competitive_blast_output,
    _parse_coverage_output,
    _per_cell_qc_from_text,
    _run,
    cb_umi_geometry,
    extract_exact_reads_by_number,
    have_tools,
    interpretation_flags,
    parse_flagged_target_bus,
    resolve_viral_target,
    sample_fasta_deterministic,
    write_competitive_fasta,
    write_igv_session,
)


def test_coverage_depth_points_does_not_scan_every_host_position(monkeypatch) -> None:
    # `samtools depth -a` printed every position of every host contig (~1-2 G lines,
    # >230 GB RSS) for a plot that only draws covered points (DSR-02 evidence OOM).
    import viralscan._internal.evidence as evidence

    seen: list[list[str]] = []

    def fake_run(cmd, **_kw):
        seen.append(cmd)
        return b"VIRUS|X\t5\t2\n"

    monkeypatch.setattr(evidence, "_run", fake_run)
    rows = evidence.coverage_depth_points("a.bam")
    assert "-a" not in seen[0]
    assert rows == [{"reference": "VIRUS|X", "position": 5, "depth": 2}]


class TestRunSurfacesErrors:
    def test_failing_command_raises_with_stderr(self) -> None:
        # The fail-fast contract: a non-zero exit raises RuntimeError that
        # INCLUDES the tool's stderr, never a bare swallowed CalledProcessError.
        with pytest.raises(RuntimeError) as exc:
            _run(["sh", "-c", "echo boom-message 1>&2; exit 3"])
        assert "exit 3" in str(exc.value)
        assert "boom-message" in str(exc.value)

    def test_capture_returns_stdout(self) -> None:
        assert _run(["printf", "hello"], capture=True) == b"hello"

    def test_have_tools_reports_missing(self) -> None:
        assert have_tools(["definitely-not-a-real-binary-xyz"]) == [
            "definitely-not-a-real-binary-xyz"
        ]
        assert have_tools(["sh"]) == []


class TestGeometry:
    def test_named_chemistries(self) -> None:
        assert cb_umi_geometry("10xv2") == (16, 10)
        assert cb_umi_geometry("10xv3") == (16, 12)
        # Drop-seq is case-insensitive and returns the correct (12, 8) geometry.
        # Regression guard: the old _cb_umi_lengths() silently returned (16,12)
        # for any non-10x chemistry.
        assert cb_umi_geometry("DROPSEQ") == (12, 8)
        assert cb_umi_geometry("dropseq") == (12, 8)
        assert cb_umi_geometry("DropSeq") == (12, 8)

    def test_explicit_geometry_string(self) -> None:
        # Explicit kallisto "bc:umi:seq" triplets bypass the named-chemistry table.
        assert cb_umi_geometry("0,0,16:0,16,28:1,0,0") == (16, 12)  # 10xv3 layout
        assert cb_umi_geometry("0,0,12:0,12,20:1,0,0") == (12, 8)  # Drop-seq layout

    def test_unknown_raises(self) -> None:
        with pytest.raises(ValueError, match="Unknown technology"):
            cb_umi_geometry("nanopore-bonkers")


class TestResolveViralTarget:
    _GENES = ["EPSTEIN_BNRF1", "EPSTEIN_EBNA1", "HUM_HERP6B_U90"]

    def test_resolves_exact_gene(self) -> None:
        label, genes = resolve_viral_target("EPSTEIN_EBNA1", self._GENES)
        assert label == "EPSTEIN_EBNA1"
        assert genes == ["EPSTEIN_EBNA1"]

    def test_resolves_registered_alias_without_substring_matching(self) -> None:
        label, genes = resolve_viral_target("EBV", self._GENES)
        assert label == "Epstein-Barr virus"
        assert genes == ["EPSTEIN_BNRF1", "EPSTEIN_EBNA1"]

    def test_resolves_detected_canonical_call(self) -> None:
        label, genes = resolve_viral_target(
            "Epstein-Barr virus",
            self._GENES,
            detected_virus_names=["Epstein-Barr virus"],
        )
        assert label == "Epstein-Barr virus"
        assert len(genes) == 2

    def test_ttv_selector_covers_every_anellovirus_genus(self) -> None:
        """``ttv`` names the family; the literal "Anelloviridae" group is only the
        genomes with no assigned genus (185 of 2,042), so resolving to that group
        alone traced a tenth of the panel and missed every Alpha/Betatorquevirus."""
        genes = ["NC_002076.2_TTVgp1", "NC_038345.1_gene1", "AB303555.1_ORF1", "EPSTEIN_EBNA1"]
        label, resolved = resolve_viral_target("ttv", genes)
        assert label == "Anelloviridae"
        assert sorted(resolved) == sorted(genes[:3])

    @pytest.mark.parametrize(
        ("selector", "gene", "label"),
        [
            ("hhv6b", "HUM_HERP6B_U67", "Human herpesvirus 6b"),
            ("HHV6B", "HUM_HERP6B_U67", "Human herpesvirus 6b"),
            ("hhv6a", "NC_001664.4_gene1", "Human betaherpesvirus 6A"),
            ("kshv", "HUM_HERP8_K1", "Human herpesvirus 8"),
            ("hhv8", "NC_009333.1_gene1", "Human gammaherpesvirus 8"),
        ],
    )
    def test_herpesvirus_aliases_resolve_to_the_labels_the_maps_produce(
        self, selector, gene, label
    ) -> None:
        """SW-17: each alias named one label no map produces, so these raised."""
        resolved_label, genes = resolve_viral_target(selector, [gene, "EPSTEIN_EBNA1"])
        assert resolved_label == label
        assert genes == [gene]

    def test_rejects_substring_and_empty_selector(self) -> None:
        with pytest.raises(ValueError, match="No exact viral target"):
            resolve_viral_target("EBNA", self._GENES)
        with pytest.raises(ValueError, match="exact --virus selector is required"):
            resolve_viral_target("", self._GENES)


class TestExactReadLineage:
    def test_parses_flagged_bus_and_host_conservative_weight(self) -> None:
        rows = parse_flagged_target_bus(
            ["AAAA\tUUUU\t2\t1\t1\n", "CCCC\tUUU2\t1\t1\t3\n"],
            {1: [1], 2: [0, 1]},
            target_gene_indices={1},
            viral_gene_indices={1},
            method="host-conservative",
        )
        assert set(rows) == {1, 3}
        assert rows[1]["ambiguity_class"] == "host_virus_ambiguous"
        assert rows[1]["assigned_weight"] == 0.0
        assert rows[3]["assigned_weight"] == 1.0

    def test_extracts_exact_flagged_read_and_writes_lineage(self, tmp_path) -> None:
        r1, r2 = tmp_path / "R1.fastq", tmp_path / "R2.fastq"
        write_fastq(r1, [("a/1", "A" * 28), ("b/1", "C" * 28)])
        write_fastq(r2, [("a/2", "AAAA"), ("b/2", "TTTT")])
        metadata = {
            1: {
                "cb": "C" * 16,
                "ub": "C" * 12,
                "ecs": "2",
                "compatible_genes": "0,1",
                "ambiguity_class": "host_virus_ambiguous",
                "assigned_weight": 0.0,
                "method": "host-conservative",
                "evidence_tier": "candidate_host_virus_ambiguous",
                "exclusion_reason": "",
            }
        }
        fasta = tmp_path / "target.fasta"
        lineage = tmp_path / "read_lineage.tsv.gz"
        stats = extract_exact_reads_by_number(str(r1), str(r2), metadata, str(fasta), str(lineage))
        assert stats.total_reads == 2 and stats.viral_reads == 1
        assert "TTTT" in fasta.read_text() and "AAAA" not in fasta.read_text()
        with gzip.open(lineage, "rt") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        assert rows[0]["read_number"] == "1"
        assert rows[0]["read_id"] == "b"

    def test_rejects_out_of_range_bus_read_number(self, tmp_path) -> None:
        r1, r2 = tmp_path / "R1.fastq", tmp_path / "R2.fastq"
        write_fastq(r1, [("a", "AAAA")])
        write_fastq(r2, [("a", "TTTT")])
        with pytest.raises(ValueError, match="exact lineage failed"):
            extract_exact_reads_by_number(
                str(r1),
                str(r2),
                {2: {}},
                str(tmp_path / "target.fasta"),
                str(tmp_path / "lineage.tsv.gz"),
            )


class TestReplayChain:
    """B1/B2 regression: replay must mirror the primary kb count chain — the
    same barcode correction (bustools correct with the primary on-list) and the
    same strand flag — before capture."""

    def _run_replay(self, tmp_path, monkeypatch, **overrides):
        from viralscan._internal import evidence

        commands: list[list[str]] = []

        def fake_run(cmd, **kwargs):
            commands.append(list(cmd))
            return b""

        monkeypatch.setattr(evidence, "have_tools", lambda tools: [])
        monkeypatch.setattr(evidence, "tool_path", lambda name: name)
        monkeypatch.setattr(evidence, "_run", fake_run)

        kwargs = {
            "index": "index.idx",
            "technology": "10xv3",
            "r1_path": "R1.fastq.gz",
            "r2_path": "R2.fastq.gz",
            "target_transcripts": ["tx1"],
            "workdir": str(tmp_path),
            "threads": 1,
        }
        kwargs.update(overrides)
        evidence.replay_exact_target_bus(**kwargs)
        return commands

    @staticmethod
    def _kallisto_cmd(commands):
        return next(cmd for cmd in commands if cmd[0] == "kallisto")

    @staticmethod
    def _capture_input(commands):
        capture = next(cmd for cmd in commands if cmd[:2] == ["bustools", "capture"])
        return capture[-1]

    def test_no_whitelist_no_strand_matches_legacy_chain(self, tmp_path, monkeypatch) -> None:
        commands = self._run_replay(tmp_path, monkeypatch)
        assert not any("correct" in cmd for cmd in commands)
        assert self._capture_input(commands).endswith("output.bus")
        kallisto = self._kallisto_cmd(commands)
        assert not any(f.startswith("--fr") or f.startswith("--rf") for f in kallisto)
        assert "--unstranded" not in kallisto

    def test_capture_uses_the_replays_own_ec_and_transcripts_files(
        self, tmp_path, monkeypatch
    ) -> None:
        """kallisto numbers ECs in discovery order, so the primary run's matrix.ec is wrong here."""
        commands = self._run_replay(tmp_path, monkeypatch)
        capture = next(cmd for cmd in commands if cmd[:2] == ["bustools", "capture"])
        assert capture[capture.index("-e") + 1] == str(tmp_path / "lineage_bus" / "matrix.ec")
        assert capture[capture.index("-t") + 1] == str(tmp_path / "lineage_bus" / "transcripts.txt")

    def test_whitelist_inserts_sort_correct_sort_before_capture(
        self, tmp_path, monkeypatch
    ) -> None:
        whitelist = tmp_path / "whitelist.txt"
        whitelist.write_text("AAAA\n")
        commands = self._run_replay(tmp_path, monkeypatch, whitelist=str(whitelist))
        verbs = [cmd[1] for cmd in commands if cmd[0] == "bustools"]
        assert verbs == ["sort", "correct", "sort", "capture", "sort", "text"]
        correct = next(cmd for cmd in commands if cmd[1] == "correct")
        assert str(whitelist) in correct
        assert self._capture_input(commands).endswith("output.corrected.sorted.bus")

    def test_gzipped_whitelist_is_decompressed_before_correct(self, tmp_path, monkeypatch) -> None:
        gz = tmp_path / "onlist.txt.gz"
        with gzip.open(gz, "wt") as handle:
            handle.write("AAAA\n")
        commands = self._run_replay(tmp_path, monkeypatch, whitelist=str(gz))
        correct = next(cmd for cmd in commands if cmd[1] == "correct")
        w_arg = correct[correct.index("-w") + 1]
        assert not w_arg.endswith(".gz"), "bustools cannot read a gzipped on-list"
        assert (tmp_path / "replay_whitelist.txt").read_text() == "AAAA\n"

    @pytest.mark.parametrize(
        "strand,flag",
        [
            ("forward", "--fr-stranded"),
            ("reverse", "--rf-stranded"),
            ("unstranded", "--unstranded"),
        ],
    )
    def test_strand_flag_reaches_kallisto_bus(self, tmp_path, monkeypatch, strand, flag) -> None:
        commands = self._run_replay(tmp_path, monkeypatch, strand=strand)
        assert flag in self._kallisto_cmd(commands)

    def test_unknown_strand_raises(self, tmp_path, monkeypatch) -> None:
        with pytest.raises(ValueError, match="Unknown strand mode"):
            self._run_replay(tmp_path, monkeypatch, strand="sideways")

    @pytest.mark.parametrize(
        "technology,expected",
        [
            ("10xv4", "10XV3"),
            ("10XV4", "10XV3"),
            ("10xv3", "10xv3"),
            ("0,0,16:0,16,28:1,0,0", None),
        ],
    )
    def test_replay_hands_kallisto_the_technology_kb_count_used(
        self, tmp_path, monkeypatch, technology, expected
    ) -> None:
        """kb-python rewrites 10XV4 to 10XV3 (count.py); kallisto 0.52.0 rejects "10XV4"."""
        kallisto = self._kallisto_cmd(
            self._run_replay(tmp_path, monkeypatch, technology=technology)
        )
        assert kallisto[kallisto.index("-x") + 1] == (expected or technology)


class TestParseCoverageOutput:
    """_parse_coverage_output parses samtools coverage TSV without the binary."""

    _HEADER = "#rname\tstart\tend\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq"
    _ROW_HIT = "virus_A\t0\t29903\t412\t27100\t90.6\t4.1\t37\t60"
    _ROW_ZERO = "virus_B\t0\t2000\t0\t0\t0.0\t0.0\t0\t0"

    def test_parses_covered_references(self) -> None:
        text = "\n".join([self._HEADER, self._ROW_HIT, self._ROW_ZERO])
        rows = _parse_coverage_output(text)
        assert len(rows) == 1
        assert rows[0]["rname"] == "virus_A"
        assert rows[0]["numreads"] == "412"

    def test_excludes_zero_read_references(self) -> None:
        text = "\n".join([self._HEADER, self._ROW_ZERO])
        assert _parse_coverage_output(text) == []

    def test_empty_output(self) -> None:
        assert _parse_coverage_output("") == []

    def test_header_hash_stripped(self) -> None:
        text = "\n".join([self._HEADER, self._ROW_HIT])
        rows = _parse_coverage_output(text)
        # Column key must be "rname" not "#rname"
        assert "rname" in rows[0]
        assert "#rname" not in rows[0]


def test_alignment_qc_reports_depth_hotspots_cells_and_host_competition() -> None:
    header = "@SQ\tSN:VIRUS|v\tLN:10\n@SQ\tSN:HOST|h\tLN:10\n"
    sam = (
        "CB1_U1_0\t0\tVIRUS|v\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n"
        "CB2_U2_1\t16\tVIRUS|v\t2\t40\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:1\n"
        "CB3_U3_2\t0\tHOST|h\t1\t50\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n"
    )
    depth = "VIRUS|v\t1\t1\nVIRUS|v\t2\t3\nVIRUS|v\t3\t10\nHOST|h\t1\t1\n"
    rows = _alignment_qc_from_text(header, sam, depth)
    virus = next(row for row in rows if row["reference"] == "VIRUS|v")
    assert virus["reads"] == 2 and virus["cells"] == 2 and virus["molecules"] == 2
    assert virus["breadth_1x"] == pytest.approx(0.3)
    assert virus["breadth_3x"] == pytest.approx(0.2)
    assert virus["breadth_10x"] == pytest.approx(0.1)
    assert virus["median_depth"] == 0.0
    assert virus["host_competitive_fraction"] == pytest.approx(1 / 3)


def test_per_cell_qc_separates_host_and_virus_support() -> None:
    sam = (
        "CB1_U1_0\t0\tVIRUS|v\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n"
        "CB1_U2_1\t16\tHOST|h\t2\t40\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:1\n"
    )
    rows = _per_cell_qc_from_text(sam)
    assert {(row["cell_barcode"], row["reference_class"]) for row in rows} == {
        ("CB1", "host"),
        ("CB1", "virus"),
    }
    assert all(row["molecules"] == 1 for row in rows)


def test_low_complexity_and_interpretation_flags_are_explicit() -> None:
    assert _is_low_complexity("AAAAAAAAAAC") is True
    assert _is_low_complexity("ACGTACGTACGT") is False
    rows = interpretation_flags(
        [
            {
                "reference_class": "virus",
                "host_competitive_fraction": 0.4,
                "reads": 5,
                "max_50bp_window_fraction": 0.8,
                "breadth_1x": 0.05,
            }
        ],
        [{"viral_minus_host_bitscore": "-1", "low_complexity": "true"}],
        [{"ambiguity_class": "host_virus_ambiguous"}],
    )
    status = {row["flag"]: row["status"] for row in rows}
    assert status["host_homology"] == "flagged"
    assert status["low_complexity"] == "flagged"
    assert status["eve_or_integration_like_hotspot"] == "flagged"
    assert status["contamination"] == "not_assessed"


def test_gini_counts_unoccupied_positions_b21() -> None:
    """B-21: a single-position pile-up is concentrated, not 'even'."""
    from viralscan._internal.evidence import _gini

    assert _gini([100], 1000) == pytest.approx(0.999)
    assert _gini([50, 50], 1000) == pytest.approx(0.998)
    assert _gini([1] * 1000, 1000) == pytest.approx(0.0)
    assert _gini([], 1000) == 0.0


def test_alignment_qc_gini_uses_reference_length_b21() -> None:
    header = "@SQ\tSN:VIRUS|v\tLN:1000\n"
    sam = "".join(
        f"CB{i}_U{i}_{i}\t0\tVIRUS|v\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n" for i in range(5)
    )
    (row,) = _alignment_qc_from_text(header, sam, "")
    assert row["read_start_gini"] == pytest.approx(0.999)


def test_blank_bitscore_is_not_host_preferred_b34() -> None:
    qc = [
        {
            "reference_class": "virus",
            "host_competitive_fraction": 0.0,
            "max_50bp_window_fraction": 0.1,
            "breadth_1x": 0.5,
        }
    ]
    for blank in ({"viral_minus_host_bitscore": ""}, {}):
        flags = {r["flag"]: r for r in interpretation_flags(qc, [blank], [])}
        assert flags["host_homology"]["status"] == "not_flagged"
        assert flags["host_homology"]["metric"] == 0
    # blank rows are excluded from the denominator, not counted as host-preferred
    flags = {
        r["flag"]: r
        for r in interpretation_flags(
            qc, [{"viral_minus_host_bitscore": ""}, {"viral_minus_host_bitscore": "5"}], []
        )
    }
    assert flags["host_homology"]["metric"] == 0
    # no QC and nothing assessable: not assessed
    only_blank = {r["flag"]: r for r in interpretation_flags([], [{}], [])}
    assert only_blank["host_homology"]["status"] == "not_assessed"
    # a genuine host-preferred hit still flags
    hit = {r["flag"]: r for r in interpretation_flags(qc, [{"viral_minus_host_bitscore": "0"}], [])}
    assert hit["host_homology"]["status"] == "flagged"


class TestParseBlastOutput:
    """_parse_blast_output parses blastn -outfmt 6 text without the binary."""

    _BLAST_TEXT = (
        "read1\tNC_045512.2\t98.5\t150\t1e-80\n"
        "read1\tNC_002549.1\t72.0\t130\t1e-20\n"  # second hit for read1 — ignored
        "read2\tNC_045512.2\t95.0\t148\t1e-75\n"
        "read3\tNC_002549.1\t60.0\t100\t1e-10\n"
    )

    def test_best_hit_per_read(self) -> None:
        rows = _parse_blast_output(self._BLAST_TEXT)
        # read1 appears twice; only the first (best) hit must be returned
        read_ids = [r["read"] for r in rows]
        assert read_ids.count("read1") == 1

    def test_all_reads_present(self) -> None:
        rows = _parse_blast_output(self._BLAST_TEXT)
        assert {r["read"] for r in rows} == {"read1", "read2", "read3"}

    def test_fields_populated(self) -> None:
        rows = _parse_blast_output(self._BLAST_TEXT)
        r1 = next(r for r in rows if r["read"] == "read1")
        assert r1["subject"] == "NC_045512.2"
        assert r1["pident"] == "98.5"
        assert r1["length"] == "150"

    def test_empty_output(self) -> None:
        assert _parse_blast_output("") == []

    def test_short_lines_skipped(self) -> None:
        # Lines with fewer than 4 columns are silently ignored
        text = "only\ttwo\n" + "read1\tNC_045512.2\t98.5\t150\t1e-80\n"
        rows = _parse_blast_output(text)
        assert len(rows) == 1
        assert rows[0]["read"] == "read1"

    def test_competitive_parser_reports_host_viral_score_difference(self) -> None:
        rows = _parse_competitive_blast_output(
            "r1\tVIRUS|v\t99\t50\t100\t1e-20\t80\nr1\tHOST|h\t97\t48\t96\t1e-18\t70\n"
        )
        assert rows[0]["top_viral_hit"] == "VIRUS|v"
        assert rows[0]["top_host_hit"] == "HOST|h"
        assert rows[0]["viral_minus_host_bitscore"] == "10"


def test_competitive_fasta_and_igv_session(tmp_path) -> None:
    host, virus = tmp_path / "host.fa", tmp_path / "virus.fa"
    host.write_text(">chr1 host\nAAAA\n")
    virus.write_text(">NC_1 virus\nCCCC\n")
    combined = tmp_path / "competitive.fa"
    write_competitive_fasta(str(host), str(virus), str(combined))
    assert ">HOST|chr1 host" in combined.read_text()
    assert ">VIRUS|NC_1 virus" in combined.read_text()
    bam = tmp_path / "raw.bam"
    bam.write_bytes(b"bam")
    session = tmp_path / "session.xml"
    write_igv_session(str(combined), [str(bam)], str(session))
    assert str(bam.resolve()) in session.read_text()


class TestDeterministicFastaSampling:
    def test_sampling_is_seeded_and_order_invariant(self, tmp_path) -> None:
        records = [f">read{i}\n{'ACGT' * (i + 1)}\n" for i in range(10)]
        source_a = tmp_path / "a.fasta"
        source_b = tmp_path / "b.fasta"
        source_a.write_text("".join(records))
        source_b.write_text("".join(reversed(records)))
        out_a, out_b = tmp_path / "sample_a.fasta", tmp_path / "sample_b.fasta"
        assert sample_fasta_deterministic(str(source_a), out_a, 4, 17) == (4, 10)
        assert sample_fasta_deterministic(str(source_b), out_b, 4, 17) == (4, 10)
        assert set(out_a.read_text().splitlines()[::2]) == set(out_b.read_text().splitlines()[::2])

    def test_sampling_rejects_zero_cap(self, tmp_path) -> None:
        source = tmp_path / "source.fasta"
        source.write_text(">r\nACGT\n")
        with pytest.raises(ValueError, match="max_records"):
            sample_fasta_deterministic(str(source), tmp_path / "out.fasta", 0, 1)


def _qc_sam_line(name: str, seq: str, *, reverse: bool, ref: str = "VIRUS|v") -> str:
    """Primary SAM record; a reverse record stores revcomp(SEQ), as minimap2 does."""
    from viralscan._internal.anello_align import _revcomp

    stored = _revcomp(seq) if reverse else seq
    flag = 16 if reverse else 0
    return f"{name}\t{flag}\t{ref}\t1\t60\t{len(seq)}M\t*\t0\t0\t{stored}\t*\tNM:i:0\n"


def _read_side_fractions(reads: list[str], *, reverse: bool) -> dict[str, object]:
    sam = "".join(
        _qc_sam_line(f"CB{i}_U{i}_{i}", seq, reverse=reverse) for i, seq in enumerate(reads)
    )
    rows = _alignment_qc_from_text("@SQ\tSN:VIRUS|v\tLN:200\n", sam, "")
    return rows[0]


def test_alignment_qc_read_side_artefact_fractions_ignore_strand() -> None:
    from tests.test_anello_align import _EDGE_TSO, _TRUSEQ_LED, _viral_body

    genuine = _viral_body(60, seed=9) + "A" * 40  # [random body][polyA]
    reads = [genuine, genuine, _EDGE_TSO, _TRUSEQ_LED]
    fwd = _read_side_fractions(reads, reverse=False)
    rev = _read_side_fractions(reads, reverse=True)
    # 2 genuine reads have a complex body; 2 reagent-led reads have none.
    assert fwd["complex_body_fraction"] == pytest.approx(0.5)
    assert fwd["reagent_fraction"] == pytest.approx(0.5)
    assert rev["complex_body_fraction"] == fwd["complex_body_fraction"]
    assert rev["reagent_fraction"] == fwd["reagent_fraction"]


class TestReplayEcMap:
    """The EC map used to parse the replay BUS must come from the replay, not the primary run."""

    @staticmethod
    def _setup(tmp_path, replay_ec, replay_transcripts="t0\nt1\n"):
        from types import SimpleNamespace

        (tmp_path / "lineage_bus").mkdir()
        (tmp_path / "lineage_bus" / "matrix.ec").write_text(replay_ec)
        (tmp_path / "lineage_bus" / "transcripts.txt").write_text(replay_transcripts)
        primary_tx = tmp_path / "primary_transcripts.txt"
        primary_tx.write_text("t0\nt1\n")
        return SimpleNamespace(transcripts_txt=primary_tx)

    def test_uses_replay_numbering_when_it_differs_from_the_primary(self, tmp_path) -> None:
        from viralscan._internal.scripts.evidence_run import _replay_ec_map

        # primary run: EC 0 -> t0, EC 1 -> t1. replay met them in the other order.
        kb = self._setup(tmp_path, "0\t1\n1\t0\n")
        ec_map = _replay_ec_map(tmp_path, kb, ["t0", "t1"], {"t0": "g0", "t1": "g1"}, ["g0", "g1"])
        assert ec_map == {0: [1], 1: [0]}

    def test_different_transcript_order_is_refused(self, tmp_path) -> None:
        from viralscan._internal.scripts.evidence_run import _replay_ec_map

        kb = self._setup(tmp_path, "0\t0\n", replay_transcripts="t1\nt0\n")
        with pytest.raises(ValueError, match="transcripts.txt differs"):
            _replay_ec_map(tmp_path, kb, ["t0", "t1"], {"t0": "g0", "t1": "g1"}, ["g0", "g1"])

    def test_missing_replay_ec_is_refused(self, tmp_path) -> None:
        from types import SimpleNamespace

        from viralscan._internal.scripts.evidence_run import _replay_ec_map

        with pytest.raises(ValueError, match="did not write"):
            _replay_ec_map(tmp_path, SimpleNamespace(transcripts_txt=tmp_path / "x"), [], {}, [])


def test_same_target_multi_gene_read_is_unique_target_b33() -> None:
    """B-33: overlapping ORFs of the target virus are not sibling/host ambiguity."""
    rows = parse_flagged_target_bus(
        ["AAAA\tUUUU\t5\t1\t1\n", "CCCC\tUUU2\t6\t1\t2\n"],
        {5: [1, 2], 6: [1, 9]},  # gene 9 is a sibling virus
        target_gene_indices={1, 2},
        viral_gene_indices={1, 2, 9},
        method="host-conservative",
    )
    assert rows[1]["ambiguity_class"] == "unique_target"
    assert rows[1]["assigned_weight"] == 1.0
    assert rows[2]["ambiguity_class"] == "virus_virus_ambiguous"
    assert rows[2]["assigned_weight"] == 0.5
    flags = {r["flag"]: r for r in interpretation_flags([], [], [rows[1]])}
    assert flags["sibling_or_host_ambiguity"]["status"] == "not_flagged"


@pytest.mark.parametrize("reads", [0, 1, 2, None])
def test_hotspot_flags_not_assessed_at_degenerate_depth_b32(reads) -> None:
    def flags(reads) -> dict[str, dict[str, object]]:
        qc = [
            {
                "reference_class": "virus",
                "reads": reads,
                "host_competitive_fraction": 0.0,
                "max_50bp_window_fraction": 1.0,
                "breadth_1x": 0.01,
            }
        ]
        return {r["flag"]: r for r in interpretation_flags(qc, [], [])}

    low = flags(reads)
    assert low["coverage_hotspot"]["status"] == "not_assessed"
    assert low["eve_or_integration_like_hotspot"]["status"] == "not_assessed"
    assert low["host_homology"]["status"] == "not_flagged"
    high = flags(3)
    assert high["coverage_hotspot"]["status"] == "flagged"
    assert high["eve_or_integration_like_hotspot"]["status"] == "flagged"


@pytest.mark.parametrize(
    "starts, expected",
    [([49, 50], 1.0), ([1, 50], 1.0), ([1, 51], 0.5), ([1, 51, 52], 2 / 3), ([1, 100, 200], 1 / 3)],
)
def test_hotspot_uses_sliding_50bp_window_b32(starts, expected) -> None:
    header = "@SQ\tSN:VIRUS|v\tLN:1000\n"
    sam = "".join(
        f"CB{i}_U{i}_{i}\t0\tVIRUS|v\t{position}\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n"
        for i, position in enumerate(starts)
    )
    (row,) = _alignment_qc_from_text(header, sam, "")
    assert row["max_50bp_window_fraction"] == pytest.approx(expected)
    if len(starts) > 2:
        flags = {r["flag"]: r for r in interpretation_flags([row], [], [])}
        assert flags["coverage_hotspot"]["status"] == (
            "flagged" if expected >= 0.5 else "not_flagged"
        )


class TestVirusOptionalForReview:
    """E2E-REVIEWCAND-01: `evidence run --review-candidates` demanded --virus, which it never reads."""

    @staticmethod
    def _args(*extra: str):
        from viralscan._internal.cli.parsers import build_parser

        return build_parser().parse_args(["evidence", "run", "--run-dir", "RUN", *extra])

    def test_review_candidates_parses_without_virus(self) -> None:
        args = self._args("--review-candidates")
        assert args.review_candidates and args.virus is None

    def test_a_target_run_without_virus_is_a_usage_error(self, caplog) -> None:
        from viralscan._internal.scripts.evidence_run import run_evidence

        with pytest.raises(SystemExit) as stop:
            run_evidence(self._args())
        assert stop.value.code == 2
        assert "--virus is required" in caplog.text


class TestGenomeAccessionSelector:
    """E2E-VIRUSACC-01: --virus NC_007605.1 is documented but named no target."""

    @staticmethod
    def _table():
        from viralscan._internal.virus_identity import GeneIdentity, VirusIdentityTable

        def gene(gene_id, accession, key, name):
            return GeneIdentity(
                gene_id=gene_id,
                genome_accession=accession,
                status="catalogued",
                viral=True,
                virus_key=key,
                virus_name=name,
            )

        return VirusIdentityTable(
            (
                gene("NC_007605.1_HHV4_BZLF1", "NC_007605.1", "taxid:10376", "Epstein-Barr virus"),
                gene("NC_007605.1_HHV4_BRLF1", "NC_007605.1", "taxid:10376", "Epstein-Barr virus"),
                gene(
                    "NC_009334.1_HHV4tp2_gp01",
                    "NC_009334.1",
                    "taxid:12509",
                    "Human gammaherpesvirus 4 type 2",
                ),
            )
        )

    def test_versioned_and_bare_accession_resolve_to_that_genome(self) -> None:
        table = self._table()
        genes = table.viral_gene_ids()
        for query in ("NC_007605.1", "nc_007605.1", "NC_007605"):
            label, resolved = resolve_viral_target(query, genes, identity=table)
            assert label == "Epstein-Barr virus"
            assert sorted(resolved) == ["NC_007605.1_HHV4_BRLF1", "NC_007605.1_HHV4_BZLF1"]

    def test_one_segment_accession_selects_the_whole_virus(self) -> None:
        from viralscan._internal.virus_identity import GeneIdentity, VirusIdentityTable

        def gene(gene_id, accession, key="taxid:211044", name="Influenza A virus"):
            return GeneIdentity(
                gene_id=gene_id,
                genome_accession=accession,
                status="catalogued",
                viral=True,
                virus_key=key,
                virus_name=name,
            )

        table = VirusIdentityTable(
            (
                gene("s1", "NC_002023.1"),
                gene("s7", "NC_002016.1"),
                gene("c", "TTV.consensus", "taxid:1", "Custom virus"),
            )
        )
        genes = table.viral_gene_ids()
        for query in ("NC_002016.1", "NC_002023"):
            label, resolved = resolve_viral_target(query, genes, identity=table)
            assert (label, sorted(resolved)) == ("Influenza A virus", ["s1", "s7"])
        # Only a trailing ".N" is a version: a dotted custom seqname has no bare form.
        with pytest.raises(ValueError, match="No exact viral target"):
            resolve_viral_target("TTV", genes, identity=table)

    def test_an_unknown_accession_is_still_refused(self) -> None:
        table = self._table()
        with pytest.raises(ValueError, match="No exact viral target"):
            resolve_viral_target("NC_000000.1", table.viral_gene_ids(), identity=table)


class TestCompetitiveFastaBinaryGuard:
    """Audit Finding #2: reject .mmi and binary files before reading as FASTA text."""

    def test_rejects_mmi_suffix_and_leaves_no_output(self, tmp_path) -> None:
        host = tmp_path / "GRCh38.mmi"
        host.write_bytes(b"MMI\x02\x00\xff\xfe" + b"\x00" * 32)
        virus = tmp_path / "virus.fa"
        virus.write_text(">V1\nACGTACGT\n")
        out = tmp_path / "competitive.fa"
        with pytest.raises(
            ValueError, match=r"\.mmi.*plain or gzipped FASTA|plain or gzipped FASTA.*\.mmi"
        ):
            write_competitive_fasta(str(host), str(virus), str(out))
        assert not out.exists()

    def test_rejects_mmi_magic_even_with_fa_suffix(self, tmp_path) -> None:
        host = tmp_path / "host_disguised.fa"
        host.write_bytes(b"MMI\x02\x01\x00\x80\xff")
        virus = tmp_path / "virus.fa"
        virus.write_text(">V1\nACGT\n")
        with pytest.raises(ValueError, match=r"minimap2 index|\.mmi"):
            write_competitive_fasta(str(host), str(virus), str(tmp_path / "out.fa"))

    def test_rejects_binary_nul_and_non_utf8_bytes(self, tmp_path) -> None:
        virus = tmp_path / "virus.fa"
        virus.write_text(">V1\nACGT\n")

        nul_host = tmp_path / "binary.fa"
        nul_host.write_bytes(b">chr1\nACGT\x00ACGT\n")
        with pytest.raises(ValueError, match="binary"):
            write_competitive_fasta(str(nul_host), str(virus), str(tmp_path / "out1.fa"))

        bad_utf8 = tmp_path / "bad_utf8.fa"
        bad_utf8.write_bytes(b"\xff\xfe\x80\x81not-utf8")
        with pytest.raises(ValueError, match="UTF-8"):
            write_competitive_fasta(str(bad_utf8), str(virus), str(tmp_path / "out2.fa"))

    def test_accepts_gzipped_host_and_viral_fasta(self, tmp_path) -> None:
        import gzip

        host = tmp_path / "host.fa.gz"
        host.write_bytes(gzip.compress(b">chr1 host\nACGTACGT\n"))
        virus = tmp_path / "virus.fa.gz"
        virus.write_bytes(gzip.compress(b">NC_1 virus\nTTTTGGGG\n"))
        out = tmp_path / "combined.fa"
        write_competitive_fasta(str(host), str(virus), str(out))
        text = out.read_text()
        assert ">HOST|chr1 host\nACGTACGT\n" in text
        assert ">VIRUS|NC_1 virus\nTTTTGGGG\n" in text
