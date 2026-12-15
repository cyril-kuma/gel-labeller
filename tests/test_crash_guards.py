"""Regression tests for crashes on tightly cropped gel pictures.

Synthetic images only, so these run without GEL_FIXTURES:

    python3 tests/test_crash_guards.py
"""
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))

from gel_labeller import imaging, ladders, qc  # noqa: E402
from gel_labeller.ladder_fit import call_ladder  # noqa: E402


def _cropped_bands(h=240, w=300):
    """Dark gel cropped to its edges, with short bright bands in a few lanes:
    no bright region covers 30 % of any row or column."""
    a = np.full((h, w), 20.0)
    for x in (30, 90, 150, 210):
        for y in (40, 90, 140, 190):
            a[y:y + 6, x:x + 40] = 230.0
    return a


def test_gel_box_cropped_bands_falls_back_to_whole_image():
    a = _cropped_bands()
    assert imaging.gel_box(a) == (0, 0, a.shape[1], a.shape[0])


def test_gel_box_small_region_falls_back_to_whole_image():
    # one bright block that passes the row and column tests but is 25 % of the image
    a = np.full((300, 400), 20.0)
    a[75:225, 100:300] = 230.0
    assert imaging.gel_box(a) == (0, 0, 400, 300)


def test_gel_box_gel_on_dark_surround_unchanged():
    # a gel filling most of the picture keeps its own box
    a = np.full((300, 400), 5.0)
    a[30:270, 40:360] = 120.0
    x0, y0, x1, y1 = imaging.gel_box(a)
    assert abs(x0 - 40) <= 8 and abs(x1 - 360) <= 8
    assert abs(y0 - 30) <= 8 and abs(y1 - 270) <= 8


def _empty_row(d=40.0):
    # the run region ends above where the lanes start: nothing to read
    lane = dict(index=1, well=1, type="ladder", ladder_like=True, use_as_ladder=True,
                well_x=60.0, well_y=100.0, x0=60.0, y0=100.0, slant=0.0)
    return dict(index=1, spacing=d, y_start=132.0, y_end=70.0, lanes=[lane], ladders={})


def test_call_ladder_empty_run_region():
    a = _cropped_bands()
    row = _empty_row()
    lad = ladders.load("hyperladder-50bp")
    call = call_ladder(a, row["lanes"][0], lad, row["spacing"], row["y_start"], row["y_end"])
    assert all(b["y"] is None for b in call["bands"].values())
    assert any("No run region" in f for f in call["flags"])


def test_lane_strips_empty_run_region():
    a = _cropped_bands()
    row = _empty_row()
    with tempfile.TemporaryDirectory() as tmp:
        img = os.path.join(tmp, "gel.png")
        from PIL import Image
        Image.fromarray(a.astype(np.uint8)).save(img)
        g = dict(name="Gel 1", image=img, invert=False, box=[0, 0, a.shape[1], a.shape[0]], rows=[row])
        out = qc.lane_strips(g, row, os.path.join(tmp, "lanes.png"))
        assert os.path.exists(out)


def run():
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    fails = 0
    for t in tests:
        try:
            t()
            print(f"ok   {t.__name__}")
        except Exception as e:  # noqa: BLE001
            fails += 1
            print(f"FAIL {t.__name__}: {type(e).__name__}: {e}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(run())
