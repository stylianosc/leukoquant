"""The lesion corrections must not depend on how the GIF labels are stored.

The correction script combines the lesion map (RAS) with the GIF labels voxel by voxel. GIF run on a scan stored as LAS gives
LAS labels; the script used them mirrored, and the choroid and sheet corrections then removed real lesions."""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "external" / "bamos" / "scripts"
sys.path.insert(0, str(SCRIPTS))
import correction_lesions_101126 as cl  # noqa: E402

LEFT_VENTRICLE = 53
AFFINE = np.diag([1.0, 1.0, 1.0, 1.0])


def write_case(folder, axes, shape=(20, 20, 20)):
    """A lesion inside the ventricle on one side (choroid plexus) and one at the mirrored place, outside it."""
    labels = np.zeros((20, 20, 20), np.float32)
    labels[2:9, 5:15, 5:15] = LEFT_VENTRICLE
    lesion = np.zeros((20, 20, 20), np.float32)
    lesion[4:6, 9:11, 9:11] = 1      # in the ventricle: removed
    lesion[14:16, 9:11, 9:11] = 1    # the same place on the other side: a real lesion, stays
    image = nib.Nifti1Image(labels[:shape[0]], AFFINE)
    change = nib.orientations.ornt_transform(nib.io_orientation(AFFINE), nib.orientations.axcodes2ornt(axes))
    folder.mkdir()
    nib.save(image.as_reoriented(change), str(folder / "labels.nii.gz"))
    nib.save(nib.Nifti1Image(lesion, AFFINE), str(folder / "lesion.nii.gz"))
    return lesion


def correct(folder, monkeypatch):
    monkeypatch.setattr(sys, "argv", ["correction", "-les", str(folder / "lesion.nii.gz"), "-parc",
                                      str(folder / "labels.nii.gz"), "-corr", "choroid"])
    cl.main(sys.argv[1:])
    return np.asarray(nib.load(str(folder / "CorrectLesion.nii.gz")).dataobj)


@pytest.mark.parametrize("axes", ["RAS", "LAS", "LPS"])
def test_choroid_correction_with_labels_stored_in_any_direction(tmp_path, monkeypatch, axes):
    lesion = write_case(tmp_path / axes, axes)
    result = correct(tmp_path / axes, monkeypatch)
    expected = lesion.copy()
    expected[4:6] = 0
    assert np.array_equal(result, expected)


def test_labels_of_another_grid_stop_the_script(tmp_path, monkeypatch):
    write_case(tmp_path / "case", "RAS", shape=(19, 20, 20))
    with pytest.raises(ValueError, match="voxel grid"):
        correct(tmp_path / "case", monkeypatch)
    assert not (tmp_path / "case" / "CorrectLesion.nii.gz").exists()
