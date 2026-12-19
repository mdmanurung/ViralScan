"""CONFIG-LOAD-01: one loader (`RunConfig.load`) and a validated `with_overrides`."""

import pytest
import yaml

from viralscan._internal.runconfig import RunConfig


@pytest.fixture
def config_yaml(tmp_path):
    # RunConfig() holds the defaults; from_snakemake_config(to_dict()) is the validated twin.
    cfg = RunConfig.from_snakemake_config(RunConfig(output=str(tmp_path / "out") + "/").to_dict())
    path = tmp_path / "config.yaml"
    cfg.to_yaml(path)
    return cfg, path


def test_load_reads_what_to_yaml_wrote(config_yaml):
    cfg, path = config_yaml
    assert RunConfig.load(path) == cfg
    assert RunConfig.from_yaml(path) == cfg


def test_with_overrides_round_trips_without_changes(config_yaml):
    cfg, _ = config_yaml
    assert cfg.with_overrides() == cfg


def test_with_overrides_sets_values_and_leaves_the_source_alone(config_yaml):
    cfg, _ = config_yaml
    new = cfg.with_overrides(multimap_method="em-global", cores=3)
    assert (new.multimap_method, new.cores) == ("em-global", 3)
    assert (cfg.multimap_method, cfg.cores) != ("em-global", 3)


def test_with_overrides_coerces_legacy_string_booleans(config_yaml):
    cfg, _ = config_yaml
    assert cfg.with_overrides(gene_programs="True").gene_programs is True
    assert cfg.with_overrides(gene_programs="False").gene_programs is False


def test_with_overrides_runs_the_constructor_checks(config_yaml):
    cfg, _ = config_yaml
    with pytest.raises(ValueError, match="cores must be >= 1"):
        cfg.with_overrides(cores=0)
    with pytest.raises(ValueError, match="multimap_pseudocount must be > 0"):
        cfg.with_overrides(multimap_pseudocount=0)


def test_with_overrides_rejects_an_unknown_field(config_yaml):
    cfg, _ = config_yaml
    with pytest.raises(TypeError):
        cfg.with_overrides(not_a_field=1)


def test_load_keeps_refusing_virus_key(config_yaml, tmp_path):
    _, path = config_yaml
    path.write_text(path.read_text() + "positive_control_scope: virus_key\n")
    with pytest.raises(ValueError, match="virus_key|VAL-RA-CAL"):
        RunConfig.load(path)


def test_load_here_follows_a_copied_run(tmp_path):
    """E2E-MOVEDRUN-01: a copied run kept its old absolute output path, so reruns read the original."""
    old = tmp_path / "old" / "S1"
    old.mkdir(parents=True)
    cfg = RunConfig.from_snakemake_config(RunConfig(output=str(old) + "/").to_dict())
    cfg.to_yaml(old / "config.yaml")
    new = tmp_path / "copy" / "S1"
    new.mkdir(parents=True)
    (new / "config.yaml").write_bytes((old / "config.yaml").read_bytes())
    assert RunConfig.load(new / "config.yaml").output == str(old) + "/"  # the file as written
    assert RunConfig.load_here(new / "config.yaml").output == str(new) + "/"
    assert RunConfig.load_here(old / "config.yaml") == cfg  # an unmoved run is unchanged


def test_load_here_moves_replay_reads_and_keeps_an_old_run_readable(tmp_path):
    """Review of PR 302: kb_r1 stayed in the old place, and an old run stopped loading."""
    old, new = tmp_path / "old" / "S1", tmp_path / "new" / "S1"
    new.mkdir(parents=True)
    (new / "config.yaml").write_text(
        yaml.safe_dump(
            {
                "output": f"{old}/",
                "kb_r1": f"{old}/host_filtered/R1.fastq.gz",
                "kb_r2": "/elsewhere/R2.fastq.gz",
                "multimap_primary_call": "legacy-mode",
            }
        )
    )
    config = RunConfig.load_here(new / "config.yaml")
    assert config.output == f"{new}/"
    assert config.kb_r1 == f"{new}/host_filtered/R1.fastq.gz"
    assert config.kb_r2 == "/elsewhere/R2.fastq.gz"
    assert config.multimap_primary_call == "legacy-mode"


def test_load_here_follows_the_run_level_index_and_a_reruns_filtered_reads(tmp_path):
    """Review of PR 302: <run>/index/ and a rerun copy's host_filtered/ stayed in the old place."""
    old, new = tmp_path / "old" / "run", tmp_path / "new" / "run"
    for made in ("index/index.idx", "S1/host_filtered/R1.fastq.gz"):
        (new / made).parent.mkdir(parents=True, exist_ok=True)
        (new / made).write_text("x")
    saved = {
        "index": f"{old}/index/index.idx",
        "kb_r1": f"{old}/S1/host_filtered/R1.fastq.gz",
        "kb_r2": f"{old}/S1/host_filtered/R2.fastq.gz",
    }
    for output in (f"{old}/S1/", f"{new}/S1/"):  # a moved run; a rerun's copy
        (new / "S1" / "config.yaml").write_text(yaml.safe_dump({"output": output, **saved}))
        config = RunConfig.load_here(new / "S1" / "config.yaml")
        assert config.kb_r1 == f"{new}/S1/host_filtered/R1.fastq.gz"
        if output.startswith(str(old)):
            assert config.index == f"{new}/index/index.idx"
