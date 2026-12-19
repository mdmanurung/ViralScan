"""Tests for viralscan._internal.kbparams (PLAN KBPARAMS-01): signals combine into advice, never silently."""

import pytest

from viralscan._internal import kbparams
from viralscan._internal.chemistry import Detection
from viralscan._internal.tchem import Opinion, TchemCall


def _detect(name):
    det = Detection(name, "bundled on-list", "test", 26, None, 10, 1000)
    return lambda paths: [det]


def _opinion(status, strand=None, layout="10x 3' v2"):
    call = TchemCall("match", "high", layout, "error_under_3pct", None, None, strand, "test")
    return lambda tech, r1, r2, **kw: Opinion(status, f"tchem {status}", call)


PILOT_FWD = {"forward": 0.72, "reverse": 0.03, "unstranded": 0.74}
PILOT_REV = {"forward": 0.10, "reverse": 0.52, "unstranded": 0.59}


def rec(name="10xv2", op=None, pilot=None):
    return kbparams.recommend_kb_parameters(
        "r1.fq.gz",
        "r2.fq.gz",
        pilot_rates=pilot,
        detect=_detect(name),
        second_opinion=op or _opinion("agree", "forward"),
    )


def test_three_prime_with_agreeing_signals_is_accepted_and_gives_kb_args():
    r = rec(pilot=PILOT_FWD)
    assert r.status == kbparams.ACCEPTED
    assert r.kb_args() == ["-x", "10xv2", "-w", "", "--strand", "forward"]


def test_unavailable_tchem_leaves_the_technology_for_review():
    r = rec(op=lambda *a, **k: Opinion("unavailable", "tchem is not installed"), pilot=PILOT_FWD)
    assert r.technology.status == kbparams.REVIEW
    assert r.technology.value == "10xv2"


def test_ambiguous_detector_needs_a_flag_and_gives_no_args_for_x_or_w():
    r = rec(name=None, pilot=PILOT_FWD)
    assert r.technology.status == r.whitelist.status == kbparams.NEEDS_FLAG
    assert "-x" not in r.kb_args() and "-w" not in r.kb_args()


def test_tchem_disagreement_is_a_conflict_and_its_strand_is_ignored():
    r = rec(op=_opinion("disagree", "reverse"), pilot=None)
    assert r.technology.status == kbparams.CONFLICT
    assert r.technology.value is None
    assert r.strand.status == kbparams.NEEDS_FLAG  # tchem's strand is for another chemistry


def test_reverse_agreed_by_both_signals_is_accepted():
    r = rec(name="10xv2", op=_opinion("agree", "reverse"), pilot=PILOT_REV)
    assert r.strand.value == "reverse"
    assert r.strand.status == kbparams.ACCEPTED


def test_strand_conflict_falls_back_to_unstranded():
    r = rec(op=_opinion("agree", "forward"), pilot=PILOT_REV)
    assert r.strand.value == "unstranded"
    assert r.strand.status == kbparams.CONFLICT


def test_single_strand_signal_is_review():
    r = rec(op=_opinion("agree", "forward"), pilot=None)
    assert (r.strand.value, r.strand.status) == ("forward", kbparams.REVIEW)


def test_no_strand_signal_needs_a_flag():
    r = rec(op=lambda *a, **k: Opinion("unavailable", "off"), pilot=None)
    assert (r.strand.value, r.strand.status) == (None, kbparams.NEEDS_FLAG)


def test_dropseq_whitelist_is_none_so_kb_builds_no_hidden_cell_caller():
    r = rec(name="dropseq", op=_opinion("agree", "forward", "Drop-seq"), pilot=PILOT_FWD)
    assert r.whitelist.value == "None"
    assert "None" in r.kb_args()


def test_overall_status_is_the_worst_parameter():
    r = rec(op=_opinion("agree", "forward"), pilot=PILOT_REV)
    assert r.status == kbparams.CONFLICT
    assert r.as_block()["status"] == kbparams.CONFLICT


@pytest.mark.parametrize("tau", [0.5, 0.8])
def test_tau_is_passed_to_the_pilot_inference(tau):
    r = kbparams.recommend_kb_parameters(
        "r1",
        "r2",
        pilot_rates={"forward": 0.6, "reverse": 0.1, "unstranded": 0.8},
        tau=tau,
        detect=_detect("10xv2"),
        second_opinion=_opinion("agree", "forward"),
    )
    assert r.evidence["strand_pilot"]["tau"] == tau


def test_run_helper_stops_on_anything_but_accepted():
    from viralscan._internal import menu

    r = rec(op=_opinion("agree", "forward"), pilot=None)  # strand is review: one signal
    menu._kb_params_require(r, ("technology", "whitelist"), "s")
    with pytest.raises(SystemExit):
        menu._kb_params_require(r, ("strand",), "s")


def test_auto_strand_returns_the_pilot_rates_without_a_manifest_lookup(monkeypatch, tmp_path):
    """--kb-params auto leaves options.strand empty, so the rates must come from the pilot itself."""
    import argparse

    from viralscan._internal import menu, strand

    monkeypatch.setattr(strand, "run_pilot", lambda *a, **k: PILOT_FWD)
    monkeypatch.setattr(menu, "record_strand_inference", lambda *a, **k: None)
    args = argparse.Namespace(resume=False, technology="10xv2", whitelist=None, cores=1)
    choice, rates = menu._resolve_auto_strand(args, tmp_path, "s", "r1", "r2", "idx", "t2g")
    assert (choice, rates) == ("forward", PILOT_FWD)


def test_explicit_strand_gate_defers_to_kb_params_auto(tmp_path):
    import argparse

    from viralscan._internal import menu

    args = argparse.Namespace(
        strand=None,
        kb_params="auto",
        sample1="a_R1.fq",
        sample2="a_R2.fq",
        resume=False,
        technology="10xv2",
    )
    menu._require_explicit_strand(args, tmp_path, {})  # no SystemExit
    args.kb_params = "off"
    with pytest.raises(SystemExit):
        menu._require_explicit_strand(args, tmp_path, {})


# KBPARAMS-02: the per-sample strand step reuses the run's detection and tchem call,
# records its advice, and the recorded pilot pins the strand on --resume.


def _chemistry_block(strand="forward"):
    det = Detection("10xv2", "bundled on-list", "test", 26, None, 10, 1000)
    call = TchemCall("match", "high", "10x 3' v2", "error_under_3pct", None, None, strand, "test")
    return {**det.as_block(), "tchem": Opinion("agree", "tchem agree", call).as_block()}


def _no_rerun(monkeypatch):
    from viralscan._internal import chemistry, tchem

    def boom(*_a, **_k):
        raise AssertionError("detector or tchem ran again")

    monkeypatch.setattr(chemistry, "detect", boom)
    monkeypatch.setattr(tchem, "second_opinion", boom)


def _args():
    import argparse

    return argparse.Namespace(tchem="auto", tchem_bin=None, tchem_whitelists=None)


def _manifest(tmp_path, options, strand_inference=None):
    import json

    from viralscan._internal.run_safety import RUN_MANIFEST

    body = {"options": options}
    if strand_inference is not None:
        body["strand_inference"] = strand_inference
    (tmp_path / RUN_MANIFEST).write_text(json.dumps(body))


def _read_manifest(tmp_path):
    import json

    from viralscan._internal.run_safety import RUN_MANIFEST

    return json.loads((tmp_path / RUN_MANIFEST).read_text())


def test_kb_params_strand_reuses_the_detection_and_records_the_advice(monkeypatch, tmp_path):
    from viralscan._internal import menu

    _no_rerun(monkeypatch)
    _manifest(tmp_path, {"kb_params": "auto"})
    chosen = menu._kb_params_strand(
        _args(), tmp_path, "s", "r1", "r2", PILOT_FWD, _chemistry_block("forward")
    )
    assert chosen == "forward"
    block = _read_manifest(tmp_path)["kb_params"]["s"]
    assert block["status"] == "accepted"
    assert block["strand"]["value"] == "forward"
    assert block["evidence"]["strand_pilot"]["rates"] == PILOT_FWD


def test_a_refused_strand_still_records_why(monkeypatch, tmp_path):
    from viralscan._internal import menu

    _no_rerun(monkeypatch)
    _manifest(tmp_path, {"kb_params": "auto"})
    with pytest.raises(SystemExit):  # tchem says forward, the pilot says reverse
        menu._kb_params_strand(
            _args(), tmp_path, "s", "r1", "r2", PILOT_REV, _chemistry_block("forward")
        )
    assert _read_manifest(tmp_path)["kb_params"]["s"]["strand"]["status"] == "conflict"


@pytest.mark.parametrize(
    "options, reused",
    [
        ({"kb_params": "auto", "strand": None}, True),
        ({"kb_params": "auto"}, True),
        ({"strand": "auto"}, True),
        ({"kb_params": "auto", "strand": "reverse"}, False),
        ({"kb_params": "off", "strand": None}, False),
    ],
)
def test_recorded_pilot_pins_the_strand_on_resume(tmp_path, options, reused):
    from viralscan._internal.run_safety import recorded_strand_inference

    block = {"choice": "forward", "rates": PILOT_FWD}
    _manifest(tmp_path, options, {"s": block})
    assert recorded_strand_inference(tmp_path, "s") == (block if reused else None)
