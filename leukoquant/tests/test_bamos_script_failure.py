"""BaMoS_WMH_200826_local.sh must stop with an error when one of its programs crashes.

The script writes the commands of a subject to a second script and runs that. The tests run the real script with stand-in
programs that only record their calls; one of them can be told to crash. Without a check, the commands after a crash
went on with missing or half-written files and the job could end as a success.
"""
import os
import re
import subprocess
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "external" / "bamos" / "scripts"
CONTAINER_EXTERNAL = "/leukoquant/leukoquant/external"
PROGRAMS = {
    "bamos/bin": ["Seg_BiASM", "Seg_Analysis"],
    "niftyreg/cpu/bin": ["reg_aladin", "reg_f3d", "reg_resample"],
    "niftyseg/bin": ["seg_maths"],
}
# Records the call; crashes at call number CRASH_CALL of program CRASH as after a segmentation fault (128 + 11).
# Otherwise creates its last argument if that is an image, as seg_maths does. "seg_maths -batch" does so for every command
# of its input. CALLS.arguments gets every call with its arguments, COMMANDS gets the commands of seg_maths, one per line, however they were given.
STAND_IN = """#!/bin/bash
name=$(basename "$0")
echo "$name" >> "$CALLS"
echo "$name $*" >> "$CALLS.arguments"
echo "$0" >> "$CALLS.paths"
[ "$name" = seg_maths ] && [ "$1" != -batch ] && echo "$*" >> "$COMMANDS"
if [ "$name" = "$CRASH" ] && [ "$(grep -cx "$name" "$CALLS")" = "$CRASH_CALL" ]; then exit 139; fi
if [ "$1" = -batch ]; then
    while read -r -a words; do echo "${words[*]}" >> "$COMMANDS"; touch "${words[${#words[@]}-1]}"; done
    exit 0
fi
case "${!#}" in *.nii.gz) touch "${!#}" ;; esac
exit 0
"""


def run_script(tmp_path, crash="", crash_call=1, batched=True):
    """Run the script for one made-up subject. Returns the finished process and the list of programs called."""
    external = tmp_path / "external"
    for folder, names in PROGRAMS.items():
        (external / folder).mkdir(parents=True)
        for name in names:
            program = external / folder / name
            program.write_text(STAND_IN)
            program.chmod(0o755)
    script = tmp_path / "bamos.sh"
    script.write_text((SCRIPTS / "BaMoS_WMH_200826_local.sh").read_text().replace(CONTAINER_EXTERNAL, str(external)))
    if batched:   # without this file the script runs the commands one by one
        (tmp_path / "batch_seg_maths.awk").write_text((SCRIPTS / "batch_seg_maths.awk").read_text())
    gif = tmp_path / "gif"
    gif.mkdir()
    for name in ("TIV", "prior", "Parcellation", "Segmentation"):
        (gif / f"s_{name}.nii.gz").touch()
    for name in ("flair.nii.gz", "t1.nii.gz"):
        (tmp_path / name).touch()
    calls = tmp_path / "calls.txt"
    calls.touch()
    env = {**os.environ, "CALLS": str(calls), "COMMANDS": str(tmp_path / "commands.txt"), "CRASH": crash, "CRASH_CALL": str(crash_call)}
    done = subprocess.run(
        ["bash", str(script), "subject", str(tmp_path / "flair.nii.gz"), str(tmp_path / "t1.nii.gz"), str(gif),
         str(tmp_path / "results"), "0", "TA", "1", str(tmp_path / "scratch")],
        env=env, capture_output=True, text=True, timeout=120)
    return done, calls.read_text().split()


def test_script_succeeds_when_every_program_does(tmp_path):
    done, calls = run_script(tmp_path)
    assert done.returncode == 0, done.stderr
    assert calls.count("Seg_BiASM") == 1
    assert calls.count("Seg_Analysis") == 3


@pytest.mark.parametrize("program, call", [
    ("reg_aladin", 1), ("reg_aladin", 2), ("reg_f3d", 1), ("reg_resample", 1),
    ("seg_maths", 1), ("seg_maths", 5), ("Seg_BiASM", 1), ("Seg_Analysis", 1), ("Seg_Analysis", 2), ("Seg_Analysis", 3),
])
def test_script_stops_at_a_crash(tmp_path, program, call):
    done, calls = run_script(tmp_path, program, call)
    assert done.returncode == 139
    assert calls[-1] == program and calls.count(program) == call, "commands ran after the crash"
    assert f"{program} failed with exit code 139" in done.stderr


def test_batches_hold_the_same_commands_in_the_same_order(tmp_path):
    """Running seg_maths in batches must not change, drop or reorder a command."""
    commands = {}
    for batched in (False, True):
        folder = tmp_path / str(batched)
        folder.mkdir()
        done, calls = run_script(folder, batched=batched)
        assert done.returncode == 0, done.stderr
        text = (folder / "commands.txt").read_text().replace(str(folder), "ROOT")
        # The separate runs got their wildcards from the shell; the batch replaces them itself
        commands[batched] = [line.split() for line in text.splitlines()], calls.count("seg_maths")
    single, batch = commands[False], commands[True]
    assert len(single[0]) == single[1] > 50
    assert batch[1] < 15
    assert len(single[0]) == len(batch[0])
    for one, other in zip(single[0], batch[0]):
        if not any(set("*?[") & set(word) for word in other):
            assert one == other
        else:
            assert one[-1] == other[-1] and one[1:2] == other[1:2]


def arguments_of(tmp_path, program):
    """The arguments of every call of one program in a run of run_script."""
    lines = (tmp_path / "calls.txt.arguments").read_text().splitlines()
    return [line.split()[1:] for line in lines if line.split()[0] == program]


def test_images_that_nothing_reads_are_not_written_or_compressed(tmp_path):
    done, _ = run_script(tmp_path)
    assert done.returncode == 0, done.stderr
    [biasm] = arguments_of(tmp_path, "Seg_BiASM")
    assert biasm[biasm.index("-tempOutputs") + 1] == "BG"
    batches = [call for call in arguments_of(tmp_path, "seg_maths") if call[0] == "-batch"]
    assert batches and all(call[call.index("-kept") + 1] == "-" for call in batches)


def test_images_that_the_workflow_keeps_are_compressed(tmp_path):
    """Every image that bamos_workflow.smk copies to intermediate/essential must be among -keptOutputs."""
    done, _ = run_script(tmp_path)
    assert done.returncode == 0, done.stderr
    workflow = (SCRIPTS.parents[2] / "workflow" / "workflows" / "bamos_workflow.smk").read_text()
    images = re.findall(r'\["([^"]+\.nii\.gz)"\]=', workflow)
    assert len(images) == 3
    calls = arguments_of(tmp_path, "Seg_Analysis")
    assert len(calls) == 3
    for call in calls:
        kept = tuple(call[call.index("-keptOutputs") + 1].split(","))
        temporary = tuple(call[call.index("-tempOutputs") + 1].split(","))
        assert all(image.startswith(kept) and not image.startswith(temporary) for image in images)


def test_distances_are_limited_to_the_largest_one_used(tmp_path):
    """The script only uses distances up to 5 ("-uthr 5"), so none is calculated further than that."""
    done, _ = run_script(tmp_path)
    assert done.returncode == 0, done.stderr
    commands = [line.split() for line in (tmp_path / "commands.txt").read_text().splitlines()]
    assert not any("-euc" in words for words in commands)
    limits = [words[i + 1] for words in commands for i, word in enumerate(words) if word == "-euclim"]
    assert len(limits) == 6 and set(limits) == {"5"}


def test_registrations_use_the_programs_of_the_repository(tmp_path):
    done, _ = run_script(tmp_path)
    assert done.returncode == 0, done.stderr
    paths = [Path(line) for line in (tmp_path / "calls.txt.paths").read_text().splitlines()]
    folders = {str(path.parent.relative_to(tmp_path / "external")) for path in paths if path.name.startswith("reg_")}
    assert folders == {"niftyreg/cpu/bin"}
