"""The settings of GIF that change its result, for every command that can start it (process-gif, process-bamos, process-all).

One place for their names, defaults, limits and help texts. A run hands them to GIF_200826.sh, which writes them to the log and to
gif_settings.json next to the results. Snakemake only looks at the times of files, so it would take a parcellation made with other settings for a
finished one; check_existing_results() stops the run instead.
"""
import dataclasses
import json
import math
import sys
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional

import click

RECORD_NAME = "gif_settings.json"
GIF_RULES = {"run_gif", "gif_run_gif"}       # the rule of gif_workflow.smk, alone and inside other workflows


def _setting(default, help_text, valid=None, limits=""):
    return dataclasses.field(default=default, metadata={"help": help_text, "valid": valid, "limits": limits})


@dataclasses.dataclass(frozen=True)
class GifSettings:
    """Defaults: those of the GIF of King's College London (KCL-BMEIS/gif), and segmask 1, the correction of its segmentation mask.
    GIF_200826.sh and seg_GIF.cpp have the same ones; test_gif_settings.py compares them."""
    similarity: str = _setting("lncc", "Similarity of the non-linear registration: lncc (local correlation) or nmi (seg_GIF -regNMI).")
    regbe: float = _setting(0.005, "Weight of the bending energy in the non-linear registration (-regBE).", lambda v: 0 <= v < 1, "from 0 to below 1")
    regjl: float = _setting(0.0001, "Weight of the log of the Jacobian in the non-linear registration (-regJL).", lambda v: 0 <= v < 1, "from 0 to below 1")
    temper: float = _setting(0.15, "Temperature of the label fusion: a smaller value favours the most similar atlases more (-temper).",
                             lambda v: v > 0, "above 0")
    lncc_ker: float = _setting(-2.5, "Standard deviation of the local correlation kernel of the label fusion, in voxels, or in mm if negative (-lncc_ker).",
                               lambda v: v != 0, "not 0")
    segpt: float = _setting(0.2, "A voxel is part of the tissue segmentation if the atlases give it more than this probability of tissue (-segPT). Only this "
                                 "mask depends on it: the tissue priors have a limit of their own, which stays at 0.01.",
                            lambda v: 0 <= v < 1, "from 0 to below 1")
    segmask: int = _setting(1, "Tissues that count for that mask: 1 every tissue of the atlas, 0 only the classes above 4, as in "
                               "the original program (-segmask).", lambda v: v in (0, 1), "0 or 1")

    def __post_init__(self):
        if self.similarity not in ("lncc", "nmi"):
            raise ValueError(f"--gif-similarity must be lncc or nmi, not {self.similarity!r}")
        for field in dataclasses.fields(self):
            if field.type in (str, "str"):
                continue
            value = getattr(self, field.name)
            if not math.isfinite(value) or not field.metadata["valid"](value):
                raise ValueError(f"{_flag(field.name)} must be {field.metadata['limits']}, not {value}")
        if self.regbe + self.regjl >= 1:                # the similarity gets the rest of the weight
            raise ValueError(f"--gif-regbe and --gif-regjl must add up to less than 1, not {self.regbe + self.regjl}")

    @classmethod
    def resolve(cls, given: Optional[Mapping] = None, config: Optional[Mapping] = None) -> "GifSettings":
        """The settings of a run. given: from the command line, None where nothing was given. config: the --config-yaml file, with the
        names gif_similarity, gif_regbe, ..., for what the command line leaves open."""
        given, config = given or {}, config or {}
        names = {field.name: field for field in dataclasses.fields(cls)}
        for key in config:                              # gif_segPT, for example, would otherwise be ignored without a word
            name = str(key).lower().replace("-", "_")
            if name.startswith("gif_") and name[4:] in names and key != name:
                raise ValueError(f"unknown setting {key} in the config file; it is called {name}")
        values = {}
        for name, field in names.items():
            value = given.get(name)
            value = config.get(f"gif_{name}") if value is None else value
            if value is None:
                continue
            if isinstance(field.default, str):
                values[name] = str(value).lower()
                continue
            try:
                number = float(value)
                values[name] = type(field.default)(number)
                if math.isfinite(number) and values[name] != number:
                    raise ValueError
            except (TypeError, ValueError, OverflowError):
                raise ValueError(f"{_flag(name)} must be {field.metadata['limits']}, not {value!r}") from None
        return cls(**values)

    @classmethod
    def from_record(cls, path) -> "GifSettings":
        record = json.loads(Path(path).read_text())
        return cls(**{field.name: record[field.name] for field in dataclasses.fields(cls)})

    def as_dict(self) -> Dict[str, object]:
        return dataclasses.asdict(self)

    def script_arguments(self) -> str:
        """For GIF_200826.sh. Only checked numbers and words, so nothing in it needs quotes."""
        return " ".join(f"{_flag(name)} {value}" for name, value in self.as_dict().items())


def _flag(name: str) -> str:
    return "--gif-" + name.replace("_", "-")


def gif_settings_options(command):
    """Decorator: adds the options --gif-... to a click command. They arrive as gif_similarity, gif_regbe, ..., None if not given."""
    for field in reversed(dataclasses.fields(GifSettings)):
        kind = click.Choice(["lncc", "nmi"], case_sensitive=False) if field.name == "similarity" else type(field.default)
        command = click.option(_flag(field.name), type=kind, default=None, help=f"GIF: {field.metadata['help']} Default: {field.default}.")(command)
    return command


def given_settings(options: Mapping) -> Dict[str, object]:
    """The options of gif_settings_options() by the names of GifSettings"""
    return {name[len("gif_"):]: value for name, value in options.items()}


def check_existing_results(output_dir, subjects: Iterable[str], settings: GifSettings, force_rules: Optional[List[str]] = None) -> None:
    """Stops the run if a subject has a GIF result that was made with other settings.

    Results from before the settings were recorded: accepted, with a message, for a run with the defaults, so that existing output folders can
    still be used; not for a run that asks for something else. Nothing to check if GIF is forced to run again.
    """
    if GIF_RULES & set(force_rules or []):
        return
    other, unknown = [], []
    for subject in subjects:
        folder = Path(output_dir) / subject / "gif" / "outputs"
        if not any(folder.glob("*_NeuroMorph_Parcellation.nii.gz")):
            continue
        record = folder / RECORD_NAME
        if not record.exists():
            unknown.append(subject)
            continue
        try:
            made = GifSettings.from_record(record)
        except (ValueError, KeyError, TypeError) as error:
            other.append(f"{subject}: {RECORD_NAME} cannot be read ({error})")
            continue
        if made != settings:
            asked = settings.as_dict()
            other.append(f"{subject}: " + ", ".join(f"{k} {v} instead of {asked[k]}" for k, v in made.as_dict().items() if v != asked[k]))
    if unknown and settings != GifSettings():
        other += [f"{subject}: made before the settings were recorded" for subject in unknown]
    elif unknown:
        print(f"WARNING: {len(unknown)} GIF result(s) in {output_dir} were made before the settings were recorded, so by an earlier program and possibly "
              f"with other settings. They are used as they are. First: {unknown[0]}", file=sys.stderr)
    if other:
        shown = "\n  ".join(other[:10] + ([f"... and {len(other) - 10} more"] if len(other) > 10 else []))
        raise ValueError(f"{len(other)} GIF result(s) in {output_dir} were made with other settings than this run asks for:\n  {shown}\n"
                         "Use another --output-dir, give the same --gif-... settings, or replace them with --force (process-all: --force gif).")
