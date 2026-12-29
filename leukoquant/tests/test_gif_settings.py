"""The settings of GIF as arguments (utils/gif_settings.py): the same defaults everywhere, checked values, handed on to seg_GIF, recorded next to
the results, and results that were made with other settings are never taken for finished ones."""
import json
import os
import re
import stat
import subprocess
from pathlib import Path

import pytest
from click.testing import CliRunner

from leukoquant.cli import commands
from leukoquant.cli.main import main
from leukoquant.core import bamos_processor, gif_processor, process_all_processor
from leukoquant.utils.gif_settings import RECORD_NAME, GifSettings, check_existing_results

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / "workflow" / "workflows"
SCRIPT = ROOT / "external" / "gif" / "GIF_200826.sh"
PROGRAM = ROOT / "external" / "gif" / "gif_source" / "Code" / "Applications" / "seg_GIF.cpp"
COMMANDS = ["process-gif", "process-all", "process-bamos"]
FLAGS = ["--gif-similarity", "--gif-regbe", "--gif-regjl", "--gif-temper", "--gif-lncc-ker", "--gif-segpt", "--gif-segmask"]


# ---- values ----------------------------------------------------------------------------------------------------------------------------

def test_defaults_are_those_of_kings_program_with_the_corrected_mask():
    assert GifSettings() == GifSettings(similarity="lncc", regbe=0.005, regjl=0.0001, temper=0.15, lncc_ker=-2.5, segpt=0.2, segmask=1)


def test_defaults_agree_with_the_program_itself():
    text = PROGRAM.read_text()
    value = lambda name: float(re.search(rf"\b{name}=(-?[0-9.]+)f?;", text).group(1))
    d = GifSettings()
    assert (value("nrrBE"), value("nrrJL"), value("temperature"), value("ncc_ker"), value("probthresh"), value("segMask"), value("nrrNMI")) == \
           (d.regbe, d.regjl, d.temper, d.lncc_ker, d.segpt, d.segmask, 0)


@pytest.mark.parametrize("bad", [
    {"similarity": "ssd"}, {"regbe": -0.1}, {"regbe": "abc"}, {"regbe": float("nan")}, {"regjl": float("inf")}, {"regbe": 0.6, "regjl": 0.5},
    {"temper": 0}, {"temper": -1}, {"lncc_ker": 0}, {"segpt": -0.1}, {"segpt": 1}, {"segmask": 2}, {"segmask": 0.5}, {"segmask": "yes"},
])
def test_bad_values_are_refused_and_named(bad):
    with pytest.raises(ValueError, match="--gif-" + list(bad)[0].replace("_", "-")):
        GifSettings.resolve(bad)


def test_command_line_wins_over_the_config_file_and_zero_counts_as_a_value():
    config = {"gif_regbe": 0.01, "gif_temper": "0.05", "gif_segmask": 1}
    s = GifSettings.resolve({"regbe": 0.0, "segmask": 0, "temper": None}, config)
    assert (s.regbe, s.temper, s.segmask, s.segpt) == (0.0, 0.05, 0, 0.2)


def test_misspelt_setting_in_the_config_file_is_refused():
    with pytest.raises(ValueError, match="gif_segPT"):
        GifSettings.resolve({}, {"gif_segPT": 0.1})


def test_other_gif_keys_of_the_config_files_are_left_alone():
    assert GifSettings.resolve({}, {"gif_results_pattern": "x"}) == GifSettings()


# ---- from the command line to the workflow ---------------------------------------------------------------------------------------------

@pytest.mark.parametrize("command", COMMANDS)
def test_every_command_lists_every_setting(command):
    result = CliRunner().invoke(main, [command, "--help"])
    assert result.exit_code == 0
    assert all(flag in result.output for flag in FLAGS)


@pytest.mark.parametrize("command", COMMANDS)
def test_bad_value_on_the_command_line_stops_the_command(command, tmp_path):
    result = CliRunner().invoke(main, [command, "-i", "s", "-t", "t", "-f", "f", "-o", str(tmp_path)] + (["-d", "d"] if command == "process-all" else [])
                                + ["--gif-segpt", "3"])
    assert result.exit_code != 0 and "--gif-segpt" in result.output


@pytest.mark.parametrize("command,module,processor,method", [
    ("process-gif", gif_processor, "GIFProcessor", "run_gif"),
    ("process-all", process_all_processor, "ProcessAllProcessor", "run_process_all"),
    ("process-bamos", bamos_processor, "BaMoSProcessor", "run_bamos"),
])
def test_values_reach_the_processor(command, module, processor, method, monkeypatch, tmp_path):
    seen = {}
    monkeypatch.setattr(getattr(module, processor), "__init__", lambda self, *a, **k: None)
    monkeypatch.setattr(getattr(module, processor), method, lambda self, **kw: seen.update(kw) or ("0", str(tmp_path)))
    config = tmp_path / "c.yaml"
    config.write_text("gif_temper: 0.05\ngif_segpt: 0.3\n")
    result = CliRunner().invoke(main, [command, "-i", "s", "-t", "t", "-f", "f", "-o", str(tmp_path), "--config-yaml", str(config), "--gif-segpt", "0.1",
                                       "--gif-similarity", "nmi"] + (["-d", "d"] if command == "process-all" else []))
    assert result.exit_code == 0, result.output
    assert seen["gif_settings"] == GifSettings(similarity="nmi", temper=0.05, segpt=0.1)


def test_workflows_hand_the_settings_down_to_the_gif_script():
    gif = (WORKFLOWS / "gif_workflow.smk").read_text()
    assert 'GifSettings.resolve(config.get("gif_settings"))' in gif and "{params.gif_settings}" in gif
    for outer in ("process_all_workflow.smk", "bamos_workflow.smk"):
        text = (WORKFLOWS / outer).read_text()
        block = text[text.index("config_gif = {"):]
        assert '"gif_settings": config.get("gif_settings")' in block[:block.index("\n}")]
    text = (WORKFLOWS / "process_all_workflow.smk").read_text()
    block = text[text.index("config_bamos = {"):]                  # its own copy of the GIF rule, which must not differ
    assert '"gif_settings": config.get("gif_settings")' in block[:block.index("\n}")]


def test_record_is_moved_before_the_results():
    """A job that stops half-way must not leave new results next to the record of old ones."""
    text = (WORKFLOWS / "gif_workflow.smk").read_text()
    assert text.index("/gif_settings.json") < text.index('for pattern in "*_NeuroMorph_Parcellation')


# ---- the script ------------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def run_script(tmp_path):
    """Runs GIF_200826.sh with a stand-in for seg_GIF that writes down its arguments."""
    def make(name, text):
        path = tmp_path / name
        path.write_text(text)
        path.chmod(path.stat().st_mode | stat.S_IXUSR)
        return path
    (tmp_path / "bin").mkdir()
    make("bin/seg_GIF", f'#!/bin/bash\nprintf "%s\\n" "$@" > "{tmp_path}/args"\n')
    clock = make("time", '#!/bin/bash\nshift 3\n"$@"\n')             # /usr/bin/time -v -o FILE; macOS has another one
    script = SCRIPT.read_text().replace("/leukoquant/leukoquant/external/gif/bin_cpu", str(tmp_path / "bin")).replace("/usr/bin/time", str(clock))
    make("gif.sh", script)
    (tmp_path / "t1.nii.gz").touch()

    def run(*args):
        result = subprocess.run(["bash", str(tmp_path / "gif.sh"), "-f", str(tmp_path / "t1.nii.gz"), "-o", str(tmp_path / "out"), *args],
                                capture_output=True, text=True, env={**os.environ, "TMPDIR": str(tmp_path)})
        arguments = (tmp_path / "args").read_text().splitlines() if (tmp_path / "args").exists() else None
        return result, arguments, tmp_path / "out" / RECORD_NAME
    return run


def _given(arguments):
    return {a: arguments[i + 1] for i, a in enumerate(arguments[:-1]) if a.startswith("-") and a != "-regNMI"}


def test_script_defaults_are_the_defaults_of_the_module(run_script):
    result, arguments, record = run_script()
    assert result.returncode == 0, result.stderr
    assert GifSettings.from_record(record) == GifSettings()
    given = _given(arguments)
    assert "-regNMI" not in arguments and float(given["-regBE"]) == 0.005 and given["-segmask"] == "1" and float(given["-segPT"]) == 0.2


def test_script_hands_the_settings_on_records_and_logs_them(run_script):
    s = GifSettings(similarity="nmi", regbe=0.001, regjl=0.00005, temper=0.05, lncc_ker=-4, segpt=0.1, segmask=0)
    result, arguments, record = run_script(*s.script_arguments().split())
    assert result.returncode == 0, result.stderr
    given = _given(arguments)
    assert "-regNMI" in arguments
    assert [float(given[k]) for k in ("-regBE", "-regJL", "-temper", "-lncc_ker", "-segPT", "-segmask")] == [0.001, 0.00005, 0.05, -4, 0.1, 0]
    assert GifSettings.from_record(record) == s
    assert re.search(r"GIF settings: .*nmi.*0\.001.*5e-05.*0\.05.*-4.*0\.1.*0", result.stdout)
    assert len(json.loads(record.read_text())["program_sha256"]) == 64


@pytest.mark.parametrize("args", [("--gif-regbe", "abc"), ("--gif-regbe", "0.1; ls"), ("--gif-similarity", "ssd"), ("--gif-segmask", "2")])
def test_script_refuses_bad_values_before_it_starts_the_program(run_script, args):
    result, arguments, _ = run_script(*args)
    assert result.returncode != 0 and args[0] in result.stderr and arguments is None


# ---- results that exist already --------------------------------------------------------------------------------------------------------

def _finished(out, subject, settings=None):
    d = out / subject / "gif" / "outputs"
    d.mkdir(parents=True)
    (d / "I1_NeuroMorph_Parcellation.nii.gz").touch()
    if settings:
        (d / RECORD_NAME).write_text(json.dumps(settings.as_dict()))


def test_results_with_the_same_settings_are_accepted(tmp_path):
    _finished(tmp_path, "a", GifSettings())
    check_existing_results(tmp_path, ["a", "not_run_yet"], GifSettings())


@pytest.mark.parametrize("made,asked", [(GifSettings(segpt=0.1), GifSettings()), (GifSettings(), GifSettings(segpt=0.1))])
def test_results_with_other_settings_stop_the_run(tmp_path, made, asked):
    _finished(tmp_path, "a", asked)
    _finished(tmp_path, "b", made)
    with pytest.raises(ValueError, match=r"(?s)1 .*b.*segpt.*--force"):
        check_existing_results(tmp_path, ["a", "b"], asked)


def test_results_without_a_record_are_reported_and_only_accepted_for_the_defaults(tmp_path, capsys):
    _finished(tmp_path, "old")
    check_existing_results(tmp_path, ["old"], GifSettings())
    assert "1 " in capsys.readouterr().err
    with pytest.raises(ValueError, match="old"):
        check_existing_results(tmp_path, ["old"], GifSettings(similarity="nmi"))


def test_unreadable_record_counts_as_other_settings(tmp_path):
    _finished(tmp_path, "a", GifSettings())
    (tmp_path / "a" / "gif" / "outputs" / RECORD_NAME).write_text("{")
    with pytest.raises(ValueError, match="a"):
        check_existing_results(tmp_path, ["a"], GifSettings())


@pytest.mark.parametrize("module", ["gif_processor", "bamos_processor", "process_all_processor"])
def test_every_processor_checks_existing_results(module):
    text = (ROOT / "core" / f"{module}.py").read_text()
    assert "check_existing_results(" in text and '"gif_settings": gif_settings.as_dict()' in text


def test_forced_run_does_not_check(tmp_path):
    _finished(tmp_path, "a", GifSettings(segpt=0.1))
    check_existing_results(tmp_path, ["a"], GifSettings(), force_rules=["run_gif"])
    check_existing_results(tmp_path, ["a"], GifSettings(), force_rules=["gif_run_gif"])
    with pytest.raises(ValueError):
        check_existing_results(tmp_path, ["a"], GifSettings(), force_rules=["metrics_extract_metrics_gif"])
