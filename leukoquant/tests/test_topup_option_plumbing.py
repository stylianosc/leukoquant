"""The --topup option (none|auto) must reach DWI selection and the dmrirc writer in both TRACULA entry points."""
import re
from pathlib import Path

import pytest
from click.testing import CliRunner

from leukoquant.cli import commands
from leukoquant.cli.main import main
from leukoquant.core import tracula_processor
from leukoquant.utils.duplicate_dwi import Selection

WORKFLOW = Path(__file__).resolve().parents[1] / "workflow" / "workflows" / "tracula_workflow.smk"


@pytest.mark.parametrize("command", ["process-tracula", "process-all"])
def test_cli_lists_topup_option_with_both_choices(command):
    result = CliRunner().invoke(main, [command, "--help"])
    assert result.exit_code == 0
    assert "--topup" in result.output and "none" in result.output and "auto" in result.output


@pytest.mark.parametrize("command", ["process-tracula", "process-all"])
def test_cli_rejects_unknown_topup_value(command):
    result = CliRunner().invoke(main, [command, "--topup", "sometimes"])
    assert result.exit_code != 0


def test_discovery_forwards_topup_to_the_selection(monkeypatch):
    seen = {}

    def fake_select(candidates, *args, **kw):
        seen.update(kw)
        return Selection([])

    monkeypatch.setattr(tracula_processor, "resolve_subject_pattern", lambda *a, **k: ["x.zip"])
    monkeypatch.setattr(tracula_processor, "select_scans", fake_select)
    with pytest.raises(FileNotFoundError):
        tracula_processor._discover_dwi_with_sidecars("*.zip", ["s1"], None, None, topup="auto")
    assert seen["topup"] == "auto"


def test_process_tracula_passes_topup_on(monkeypatch):
    seen = {}
    monkeypatch.setattr(commands, "apply_tracula", lambda **kw: seen.update(kw) or {"success": True})
    commands.process_tracula(subject="s", dwi="d", output_dir="o", topup="auto")
    assert seen["topup"] == "auto"


def test_process_all_passes_topup_on(monkeypatch):
    seen = {}
    monkeypatch.setattr(commands, "apply_process_all", lambda **kw: seen.update(kw) or {"success": True})
    commands.process_all(subject="s", t1="t", flair="f", dwi="d", output_dir="o", topup="auto")
    assert seen["topup"] == "auto"


def test_workflow_hands_topup_to_the_dmrirc_writer_instead_of_a_fixed_dob0():
    text = WORKFLOW.read_text()
    assert "--topup {params.topup}" in text
    assert "--dob0 0" not in text
    assert 'config.get("topup", "none")' in text


def test_workflow_lets_the_dwi_preparation_accept_b0_only_scans_only_with_topup_auto():
    text = WORKFLOW.read_text()
    assert '[ "{params.topup}" = "auto" ]' in text
    assert '--allow-b0-only' in text
    # the flag is handed to the per-scan preparation call of dwi_utils
    prep_call = text[text.index("/leukoquant/leukoquant/utils/dwi_utils.py"):][:400]
    assert "$b0_only_flag" in prep_call


def test_workflow_points_trac_preproc_at_this_containers_topup_config():
    # The container keeps b02b0.cnf in $FSLDIR/etc/flirtsch; trac-preproc looks in $FSLDIR/src/topup/flirtsch.
    text = WORKFLOW.read_text()
    assert "src/topup/flirtsch/b02b0.cnf" in text and "etc/flirtsch/b02b0.cnf" in text
    assert text.index("etc/flirtsch/b02b0.cnf") > text.index('cp "$trac_preproc_file" "$local_bin/trac-preproc"')


# --------------------------------------------------------------------------
# process-all builds its own config for the TRACULA module (config_tracula in process_all_workflow.smk). A setting the
# CLI accepts but that is left out of that dict silently falls back to the module default, which is how --topup auto
# once selected the reversed-b0 pair but still ran TRACULA without distortion correction.
# --------------------------------------------------------------------------
PROCESS_ALL = WORKFLOW.parent / "process_all_workflow.smk"

# Keys tracula_workflow.smk reads that process-all deliberately does not set: single-subject / single-parcellation
# fallbacks of the list keys it does set, the embedded recon inputs (process-all runs recon itself, needs_recon is
# empty), the scratch path whose module default is the one process-all uses, and the plain brain_parcellation that
# process-all replaces with per-subject maps.
NOT_SET_BY_PROCESS_ALL = {"subject", "parcellation", "t1_files", "t1_files_singularity", "fs_done_file",
                          "scratch_dir_singularity", "brain_parcellation"}


def _top_level_keys(text: str, name: str) -> set:
    """Top-level string keys of the dict literal assigned to `name` in a Snakefile."""
    start = text.index("{", text.index(f"{name} = {{"))
    keys, depth = set(), 0
    for line in text[start:].splitlines():
        if depth == 1:
            m = re.match(r'\s*"(\w+)"\s*:', line)
            if m:
                keys.add(m.group(1))
        depth += sum(line.count(c) for c in "{([") - sum(line.count(c) for c in "})]")
        if depth == 0:
            return keys
    raise AssertionError(f"unterminated dict {name}")


def _keys_read_by_tracula() -> set:
    text = WORKFLOW.read_text()
    return set(re.findall(r'config\.get\(\s*"(\w+)"', text)) | set(re.findall(r'config\[\s*"(\w+)"\s*\]', text))


def test_process_all_hands_topup_to_the_tracula_module():
    text = PROCESS_ALL.read_text()
    assert "topup" in _top_level_keys(text, "config_tracula")
    assert re.search(r'"topup"\s*:\s*config\.get\("topup",\s*"none"\)', text)


def test_every_tracula_setting_is_either_passed_by_process_all_or_a_known_fallback():
    passed = _top_level_keys(PROCESS_ALL.read_text(), "config_tracula")
    missing = _keys_read_by_tracula() - passed - NOT_SET_BY_PROCESS_ALL
    assert not missing, f"tracula_workflow.smk reads {sorted(missing)} but process-all never sets them"
