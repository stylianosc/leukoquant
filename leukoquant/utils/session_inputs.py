"""The inputs of process-metrics and process-tract-qc: from the path the user wrote to the folder of one session.

An input is written ``base:pattern[:space]``. The job of a session searches the whole ``base`` for the pattern, so ``base`` has to be the
folder of that session and never the folder that holds the results of all of them. Users write it in several ways:

    ./results/dti/{subject}:fa.nii.gz:dwi     {subject} in the folder (process-all writes its paths like this)
    ./results/dti:fa.nii.gz:dwi               the folder of all sessions; the session's folder in it is used
    ./results/dti:{subject}/fa.nii.gz:dwi     {subject} in the pattern
    ./results/dti/{subject}/fa.nii.gz         a plain path with {subject}
    ./results/dti/sub-01:fa.nii.gz:dwi        the folder of the session itself, in a run of that one session

``prepare_input`` turns each of them into the first one before the run starts, when the folders can be looked at. ``session_spec`` puts
a session into the path when Snakemake reads the workflow. It does not look at the disk, because in process-all the folders do not
exist yet at that moment.
"""
import fnmatch
import glob
import os
import re
from pathlib import Path
from typing import Dict, List, NamedTuple, Sequence, Tuple

SUBJECT = "{subject}"
PARCELLATION = "{parcellation}"
SPACES = ("dwi", "t1", "atlas")

_WILDCARD = re.compile(r"[*?\[]")


class PreparedInput(NamedTuple):
    spec: str                        # base:pattern:space, base absolute and with {subject} unless it is the folder of the only session
    mount: str                       # existing folder to mount in the container: the part of base before the first placeholder
    folders: List[Tuple[str, Path]]  # (session, folder that its job searches)


def _names_session(folder: str, subject: str) -> bool:
    """Whether *subject* is a folder in the path *folder*. IDs can have two levels ("sub-01/sub-01-ses-01").

    Whole folder names are compared: "sub-1" is not in "/data/sub-10" and "1" is not in "/data/2011"."""
    parts, wanted = Path(folder).parts, Path(subject).parts
    return any(parts[i:i + len(wanted)] == wanted for i in range(len(parts) - len(wanted) + 1))


def session_spec(spec: str, subject: str) -> str:
    """The path *spec* (``base`` or ``base:pattern[:space]``) for one session.

    {subject} is replaced where there is one. Otherwise the session's folder is added to base, unless base is in that folder already."""
    if SUBJECT in spec:
        return spec.replace(SUBJECT, subject)
    base, colon, rest = spec.partition(":")
    if _names_session(base, subject):
        return spec
    return f"{base}/{subject}{colon}{rest}"


def _split(label: str, spec: str, default_space: str) -> Tuple[str, str, str]:
    """(base, pattern, space) of an input as the user wrote it."""
    parts = [p.strip() for p in spec.split(":")]
    base, pattern, space = (parts + ["", ""])[:3]
    space = space or default_space
    if not base or len(parts) > 3:
        raise ValueError(f"{label}: '{spec}' must have the form base:pattern[:space]")
    if space not in SPACES:
        raise ValueError(f"{label}: invalid space '{space}' in '{spec}'. Must be one of: {', '.join(SPACES)}")
    if not pattern:
        # A plain path: the folders before the first wildcard are the base, and the last part is always the file.
        if SUBJECT not in base:
            raise ValueError(f"{label}: '{spec}' must have the form base:pattern[:space], or be a path with {SUBJECT}")
        parts = Path(base).parts
        split_at = next((i for i, part in enumerate(parts) if _WILDCARD.search(part)), len(parts) - 1)
        split_at = min(split_at, len(parts) - 1)
        base, pattern = str(Path(*parts[:split_at])), "/".join(parts[split_at:])
    return base, pattern, space


def _move_session_folder_to_base(base: str, pattern: str) -> Tuple[str, str]:
    """``base:a/{subject}/b/*.nii`` -> ``base/a/{subject}:b/*.nii``. Unchanged if {subject} is in the file name or after a wildcard."""
    parts = pattern.strip("/").split("/")
    last = max((i for i, part in enumerate(parts) if SUBJECT in part), default=None)
    if last is None or last == len(parts) - 1 or _WILDCARD.search("/".join(parts[:last + 1])):
        return base, pattern
    return "/".join([base, *parts[:last + 1]]), "/".join(parts[last + 1:])


def prepare_input(label: str, spec: str, subjects: Sequence[str], default_space: str = "dwi",
                  parcellations: Sequence[str] = ()) -> PreparedInput:
    """Bring an input to the form with {subject} in the folder. *label* names it in errors.

    *parcellations*: values of {parcellation}, for the inputs whose path may have that placeholder."""
    base, pattern, space = _split(label, spec, default_space)
    base, pattern = _move_session_folder_to_base(base, pattern)
    base = str(Path(base).resolve())

    if SUBJECT not in base:
        with_session = f"{base}/{SUBJECT}"
        if any(Path(session_spec(with_session, s)).is_dir() for s in subjects):
            base = with_session
        elif SUBJECT in pattern:
            # No session folders: the files of all sessions lie in one folder and the ID in the file name selects them. The search
            # puts a wildcard before the pattern; the slash keeps "{subject}_fa" from matching "old-sub-01_fa".
            if not pattern.startswith(("/", "*")):
                pattern = f"/{pattern}"
        elif not (len(subjects) == 1 and _names_session(base, subjects[0])):
            base = with_session  # it does not exist, which check_session_folders reports

    # Without {parcellation} in the path every parcellation gives the same folder; dict.fromkeys drops the repeats.
    folders = list(dict.fromkeys((s, Path(base.replace(SUBJECT, s).replace(PARCELLATION, p)))
                                 for s in subjects for p in (parcellations or [PARCELLATION])))
    for session, folder in folders:
        if (folder / pattern.strip("/").replace(SUBJECT, session)).is_dir():
            raise ValueError(f"{label}: '{spec}' names a folder. Add the files in it, as in folder:*.nii.gz[:space]")
    return PreparedInput(f"{base}:{pattern}:{space}", _mount(base), folders)


def _mount(base: str) -> str:
    """The part of *base* before the first folder with a placeholder; that is the part that exists."""
    parts = Path(base).parts
    fixed = next((i for i, part in enumerate(parts) if SUBJECT in part or PARCELLATION in part), len(parts))
    return str(Path(*parts[:fixed]))


def find_files(spec: str, subject: str) -> List[str]:
    """The files of one session for a prepared path (``base:pattern:space``), as metrics_calc.sh finds them.

    The job looks for the pattern at any depth (``find base -path "*pattern"``). Most paths name the file directly below base, so that place
    is looked at first; it saves the walk through a folder with thousands of results."""
    base, pattern = session_spec(spec, subject).split(":")[:2]
    direct = sorted(glob.glob(f"{glob.escape(base)}/{pattern.lstrip('/')}"))
    if direct:
        return direct
    # In both ``find -path`` and fnmatch a "*" also stands for slashes
    return sorted(path for folder, _, names in os.walk(base) for path in (f"{folder}/{name}" for name in names)
                  if fnmatch.fnmatchcase(path, f"*{pattern}"))


def check_session_folders(inputs: Dict[str, PreparedInput], mounts: Sequence[str]) -> None:
    """Stop before the run if a session has no folder for one of its inputs, or one that the container cannot see.

    *mounts*: the host folders that are mounted. A session folder that is a link to a place outside them does not exist in the container."""
    missing, unseen = [], []
    for label, prepared in inputs.items():
        for session, folder in prepared.folders:
            if not folder.is_dir():
                missing.append(f"  {label}, {session}: {folder}")
            elif not any(folder.resolve().is_relative_to(m) for m in mounts):
                unseen.append(f"  {label}, {session}: {folder} -> {folder.resolve()}")
    problems = []
    if missing:
        problems.append("These sessions have no folder for an input (remove them from the list, or correct the path):\n" + "\n".join(missing))
    if unseen:
        problems.append("These folders are links to a place outside the given path (give the path of the real folder):\n" + "\n".join(unseen))
    if problems:
        raise ValueError("\n".join(problems))
