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

from gel_labeller import imaging, ladders, pipeline, qc, render, report  # noqa: E402
from gel_labeller.ladder_fit import call_ladder, has_run_region  # noqa: E402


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


def test_gel_box_small_gel_in_large_frame_keeps_its_box():
    # a 700x600 gel on a dark surround in a 1600x1200 frame (about 22 % of the
    # image) is the gel: only an empty selection falls back to the whole image
    a = np.full((1200, 1600), 5.0)
    a[300:900, 450:1150] = 120.0
    x0, y0, x1, y1 = imaging.gel_box(a)
    assert abs(x0 - 450) <= 12 and abs(x1 - 1150) <= 12
    assert abs(y0 - 300) <= 12 and abs(y1 - 900) <= 12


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
    assert any("not read" in f for f in call["flags"])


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


def _gel_with_unread_row():
    """A layout whose only comb row has no run region: one ladder lane and two
    sample lanes."""
    row = _empty_row()
    row["lanes"] += [
        dict(index=2, well=2, type="sample", sample="S1", label="S1", target="T", replicate="1",
             well_x=100.0, well_y=100.0, x0=100.0, y0=100.0, slant=0.0),
        dict(index=3, well=3, type="nc", sample="NC", label="NC", target="T", replicate="1",
             well_x=140.0, well_y=100.0, x0=140.0, y0=100.0, slant=0.0)]
    return row


def test_shared_run_region_condition():
    assert not has_run_region(132.0, 70.0)
    assert not has_run_region(100.0, 102.9)
    assert has_run_region(100.0, 103.0)
    assert not has_run_region(_empty_row())


def test_analyse_unread_row_is_not_read_not_no_band():
    import json
    a = _cropped_bands()
    row = _gel_with_unread_row()
    with tempfile.TemporaryDirectory() as tmp:
        img = os.path.join(tmp, "gel.png")
        from PIL import Image
        Image.fromarray(a.astype(np.uint8)).save(img)
        g = dict(name="Gel 1", image=img, invert=False, box=[0, 0, a.shape[1], a.shape[0]], rows=[row])
        layout = dict(ladder=dict(id="hyperladder-50bp"), gels=[g])
        res = pipeline.analyse(layout)
        assert [r["lane"] for r in res["lanes"]] == [2, 3]
        for r in res["lanes"]:
            assert r["call"] == "Not read" and r["call"] != "No band"
            assert r["noise"] is None and r["snr"] is None and r["size_bp"] == ""
            assert "not read" in r["flags"].lower()
        json.dumps(res, allow_nan=False)      # no NaN anywhere
        df = report.lanes_frame(res)
        assert set(df["Call"]) == {"Not read"}
        summ = report.samples_frame(res)
        assert set(summ["Summary"]) == {"Not read"}


def test_check_ladders_does_not_judge_unread_row():
    # a plate-map ladder in a row that was never looked at is not a failed ladder
    row = _gel_with_unread_row()
    for ln in row["lanes"]:
        ln["ladder_like"] = False
        ln.setdefault("label", ln["type"])
    g = dict(name="Gel 1", rows=[row])
    assert pipeline.check_ladders([g]) == []
    lane = row["lanes"][0]
    assert lane["label"] != "Ladder*" and lane["mismatch"] is None and not lane["use_as_ladder"]


def test_unread_row_does_not_shift_well_alignment():
    # an unread row has no ladder-like lanes; that must not push the running
    # well numbers past a leading NA to dodge the plate-map ladder
    from gel_labeller import platemap
    E = platemap.Entry
    entries = [E(sample="", type="empty", well=1), E(sample="L", type="ladder", well=2),
               E(sample="S1", type="sample", replicate="1", target="T", well=3)]
    row = _gel_with_unread_row()
    for ln in row["lanes"]:
        ln["ladder_like"] = False
    g = dict(name="Gel 1", rows=[row])
    pipeline.map_lanes([g], entries, "running")
    assert [ln["well"] for ln in row["lanes"]] == [1, 2, 3]


def test_unread_row_skips_empty_and_unloaded_lanes():
    a = _cropped_bands()
    row = _gel_with_unread_row()
    row["lanes"][0].update(type="unloaded", use_as_ladder=False)
    row["lanes"][1]["type"] = "empty"
    with tempfile.TemporaryDirectory() as tmp:
        img = os.path.join(tmp, "gel.png")
        from PIL import Image
        Image.fromarray(a.astype(np.uint8)).save(img)
        g = dict(name="Gel 1", image=img, invert=False, box=[0, 0, a.shape[1], a.shape[0]], rows=[row])
        res = pipeline.analyse(dict(ladder=dict(id="hyperladder-50bp"), gels=[g]))
        assert [r["lane"] for r in res["lanes"]] == [3]


def test_detect_notes_name_unread_rows():
    row = _gel_with_unread_row()
    ok = dict(_empty_row(), index=2, y_start=100.0, y_end=160.0)
    g = dict(name="Gel 1", image="x", box=[0, 0, 300, 240], rows=[row, ok])
    review = pipeline._flag_unread_rows([g])
    assert g["notes"] == ["Row 1 not read: under 3 px of run region below the wells."]
    assert len(review) == 1 and "Gel 1 row 1 not read" in review[0]
    # and the figure prints them
    notes = render._figure_notes(g, dict(), ladders.load("hyperladder-50bp"), False)
    assert g["notes"][0] in notes


def test_detect_end_to_end_cropped_panel():
    # a synthetic tight crop: no crash, and any unread row is reported twice
    # (review list and figure notes) and drawn on the QC strip
    from PIL import Image
    a = _cropped_bands(300, 400)
    with tempfile.TemporaryDirectory() as tmp:
        img = os.path.join(tmp, "gel.png")
        Image.fromarray(a.astype(np.uint8)).save(img)
        pm = os.path.join(tmp, "map.csv")
        with open(pm, "w") as fh:
            fh.write("Gel,Row,Well,Sample,Replicate,Target,Type\n1,1,1,L,,,ladder\n")
        lay = pipeline.detect([img], pm, "hyperladder-50bp")
        g = lay["gels"][0]
        unread = [r for r in g["rows"] if not has_run_region(r)]
        assert len(g["notes"]) == len(unread)
        assert sum("not read" in m for m in lay["review"]) == len(unread)
        for r in g["rows"]:
            qc.lane_strips(g, r, os.path.join(tmp, f"s{r['index']}.png"))


def test_lane_strip_marks_unread_lanes():
    a = _cropped_bands()
    row = _gel_with_unread_row()
    row["y_start"], row["y_end"] = 100.0, 101.0     # strip is drawable, run region is not
    with tempfile.TemporaryDirectory() as tmp:
        img = os.path.join(tmp, "gel.png")
        from PIL import Image
        Image.fromarray(a.astype(np.uint8)).save(img)
        g = dict(name="Gel 1", image=img, invert=False, box=[0, 0, a.shape[1], a.shape[0]], rows=[row])
        unread = np.array(Image.open(qc.lane_strips(g, row, os.path.join(tmp, "u.png"))).convert("RGB"))
        row["y_end"] = 160.0
        read = np.array(Image.open(qc.lane_strips(g, row, os.path.join(tmp, "r.png"))).convert("RGB"))
    red = lambda im: int(((im[..., 0] > 150) & (im[..., 1] < 60) & (im[..., 2] < 60)).sum())  # noqa: E731
    assert red(unread) > 50 and red(read) == 0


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
