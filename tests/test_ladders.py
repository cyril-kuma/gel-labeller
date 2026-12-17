"""Ladder definitions and band assignment, without gel images.

    python tests/test_ladders.py        (or pytest tests/test_ladders.py)
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))

from gel_labeller import ladders  # noqa: E402
from gel_labeller.ladder_fit import Calibration, call_ladder  # noqa: E402
from gel_labeller.pipeline import _call_all_ladders, _fmt_bp, _set_merge, size_at  # noqa: E402

HL100_IDS = ["hyperladder-100bp", "HyperLadder 100bp", "hyperladder 100", "hl100",
             "BIO-33056", "BIO-33029", "BIO-33030", "bio-33056", "hyperladder_100bp"]
HL100_SIZES = [1013, 900, 800, 700, 600, 500, 400, 300, 200, 100]


def test_hyperladder_100bp_resolves_by_every_identifier():
    for spec in HL100_IDS:
        lad = ladders.load(spec)
        assert lad.id == "hyperladder-100bp", spec
    assert ladders.load("BIO-33029").catalogue == "BIO-33029"
    assert ladders.load("hl100", catalogue="BIO-33030", lot="X1").describe() == \
        "HyperLadder 100bp, cat. BIO-33030, lot X1"


def test_hyperladder_100bp_bands_and_anchors():
    lad = ladders.load("hyperladder-100bp")
    assert lad.sizes == HL100_SIZES
    assert lad.ng == {1013: 100, 900: 90, 800: 80, 700: 70, 600: 60, 500: 50, 400: 40,
                      300: 60, 200: 20, 100: 40}
    assert lad.reference == [1013, 300]
    assert lad.primary == [1013, 300]
    assert lad.doublets == {300}


def test_hyperladder_50bp_anchors_unchanged():
    lad = ladders.load("BIO-33040")
    assert lad.id == "hyperladder-50bp"
    assert lad.anchors == []
    assert lad.doublets == set()
    assert lad.primary == [1000, 300]
    assert lad.anchor_pool == 4              # need + 2, as before anchor_bands existed


HL1KB_IDS = ["hyperladder-1kb", "HyperLadder 1kb", "hyperladder 1 kb", "hl1kb", "BIO-33053",
             "BIO-33025", "BIO-33026", "bio-33053", "hyperladder_1kb"]
HL1KB_SIZES = [10037, 8000, 6000, 5000, 4000, 3000, 2500, 2000, 1500, 1000, 800, 600, 400, 200]


def test_hyperladder_1kb_resolves_by_every_identifier():
    for spec in HL1KB_IDS:
        assert ladders.load(spec).id == "hyperladder-1kb", spec
    assert ladders.load("BIO-33026").catalogue == "BIO-33026"
    assert ladders.load("hl1kb", catalogue="BIO-33053", lot="L7").describe() == \
        "HyperLadder 1kb, cat. BIO-33053, lot L7"


def test_hyperladder_1kb_bands_and_anchors():
    """Insert PI-50092 V5: 14 bands, 10037 and 1000 bp at 100 ng, the
    1500/1517 bp doublet 15 + 15 ng. The two 100 ng bands anchor the call with
    the default rule; no anchor_bands."""
    lad = ladders.load("hyperladder-1kb")
    assert lad.sizes == HL1KB_SIZES
    assert lad.ng == {10037: 100, 8000: 80, 6000: 60, 5000: 50, 4000: 40, 3000: 30, 2500: 25,
                      2000: 20, 1500: 30, 1000: 100, 800: 80, 600: 60, 400: 40, 200: 20}
    assert lad.reference == [10037, 1000]
    assert lad.anchors == []
    assert lad.primary == [10037, 1000]
    assert lad.anchor_pool == 4
    assert lad.doublets == {1500}
    # 80 ng beside each 100 ng anchor: brightness cannot tell a call one band off
    assert not lad.anchors_outweigh_neighbours
    assert ladders.load("hyperladder-50bp").anchors_outweigh_neighbours


def test_ladders_listed():
    ids = [l.id for l in ladders.available()]
    assert {"hyperladder-50bp", "hyperladder-100bp", "hyperladder-1kb"} <= set(ids)


def test_bad_anchor_bands_rejected():
    import json
    import tempfile
    d = {"id": "x", "name": "X", "bands": [{"bp": 500, "ng": 10}, {"bp": 100, "ng": 10}],
         "reference_bands": [500, 100], "anchor_bands": [500, 250]}
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump(d, fh)
    try:
        ladders.load(fh.name)
    except SystemExit as e:
        assert "anchor_bands" in str(e)
    else:
        raise AssertionError("anchor_bands outside the band list was accepted")
    finally:
        os.unlink(fh.name)


# ---- synthetic lane profiles

D = 40.0          # lane spacing, px
Y0 = 20.0         # well
X0 = 60.0         # lane centre


def _mig(bp, top_bp, bottom_bp, m_top=80.0, m_bottom=420.0):
    """Migration from the well: smooth and slightly curved in log bp."""
    t = (np.log10(top_bp) - np.log10(bp)) / (np.log10(top_bp) - np.log10(bottom_bp))
    return m_top + (m_bottom - m_top) * (0.85 * t + 0.15 * t * t)


def _lane(bands, top_bp, bottom_bp, seed=0, sd0=3.0, sd_grow=1.0):
    """Image with one ladder lane; bands = [(bp, ng)]. Each band has a fixed
    mass, so smaller (more diffuse) bands are lower and broader."""
    h, w = 520, 120
    ys = np.arange(h)[:, None]
    xs = np.arange(w)[None, :]
    across = 1 / (1 + np.exp((np.abs(xs - X0) - 0.35 * D) / 1.0))
    img = np.full((h, w), 20.0)
    for bp, ng in bands:
        y = Y0 + _mig(bp, top_bp, bottom_bp)
        sd = sd0 + sd_grow * (np.log10(top_bp) - np.log10(bp))
        img += across * (5.0 * ng / sd) * np.exp(-0.5 * ((ys - y) / sd) ** 2)
    img += np.random.default_rng(seed).normal(0, 1.0, img.shape)
    return np.clip(img, 0, 255)


def _call(img, lad):
    lane = dict(x0=X0, y0=Y0, slant=0.0)
    return call_ladder(img, lane, lad, D, Y0 + 0.8 * D, img.shape[0] - 6)


def _check(call, expect, tol):
    for s, y in expect.items():
        b = call["bands"][s]
        assert b["y"] is not None, f"{s} bp not placed"
        assert b["status"] in ("anchor", "detected"), f"{s} bp {b['status']}"
        assert abs(b["y"] - y) <= tol, f"{s} bp at {b['y']:.1f}, expected {y:.1f}"


def test_hyperladder_100bp_synthetic_lane():
    """Anchors and 900-400 bp are placed. 200 and 100 bp may be missed (the
    outward walk is tuned on HyperLadder 50bp), but they are never reported as
    merged into the 300/311 doublet."""
    lad = ladders.load("hyperladder-100bp")
    # the doublet is drawn as two bands that run together
    bands = [(s, n) for s, n in lad.ng.items() if s != 300] + [(300, 30), (311, 30)]
    for sd0, grow in [(3.0, 1.0), (3.5, 1.5), (4.0, 1.0)]:
        for seed in range(3):
            call = _call(_lane(bands, 1013, 100, seed, sd0, grow), lad)
            where = f"sd {sd0}+{grow}, seed {seed}"
            assert call["bands"][1013]["status"] == "anchor", where
            assert call["bands"][300]["status"] == "anchor", where
            _check(call, {s: Y0 + _mig(s, 1013, 100) for s in (1013, 900, 800, 700, 600, 500, 400)}, 2.0)
            y300 = call["bands"][300]["y"]
            assert Y0 + _mig(311, 1013, 100) - 1.5 <= y300 <= Y0 + _mig(300, 1013, 100) + 1.5, where
            assert call["merged"] == [], where
            for s in (200, 100):
                b = call["bands"][s]
                assert b["status"] in ("detected", "missing"), f"{where}: {s} bp {b['status']}"
                if b["status"] == "detected":
                    assert abs(b["y"] - Y0 - _mig(s, 1013, 100)) <= 3.0, where
            assert not [f for f in call["flags"] if f.startswith(("No ladder", "Reference", "Band order"))]


WRONG_BANDS = "Reference bands may be on the wrong bands"


def _review(img, lad):
    """Review list from the pipeline's ladder step, for one ladder lane."""
    import tempfile
    from PIL import Image
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "gel.tif")
        Image.fromarray(img.astype(np.float32)).save(path)
        lane = dict(index=1, use_as_ladder=True, x0=X0, y0=Y0, slant=0.0)
        row = dict(index=1, spacing=D, y_start=Y0 + 0.8 * D, y_end=img.shape[0] - 6, lanes=[lane])
        gels = [dict(name="gel", image=path, invert=False, rows=[row])]
        review = _call_all_ladders(gels, lad)
    return row["ladders"]["1"], review


def test_hyperladder_100bp_sharp_bands_flagged_when_shifted():
    """With bands narrow compared with their spacing, a shifted anchor pair can
    match the band count (in this lane geometry, 100 bp band 420 px from the
    well, at band sd 2.0 to 2.5 px). In these sharp-band cases the ladder must
    be in the review list unless 1013 to 300 bp sit on their own bands. This is
    not a guarantee for other geometries: the check misses some shifts, such as
    short runs with broad bands, which is why the ladder image is checked by eye."""
    lad = ladders.load("hyperladder-100bp")
    bands = [(s, n) for s, n in lad.ng.items() if s != 300] + [(300, 30), (311, 30)]
    flagged = 0
    for sd0 in (2.0, 2.2, 2.5):
        for seed in range(4):
            call, review = _review(_lane(bands, 1013, 100, seed, sd0, 0.8), lad)
            where = f"sd {sd0}, seed {seed}"
            if any(WRONG_BANDS in m for m in review):
                flagged += 1
                continue
            _check(call, {s: Y0 + _mig(s, 1013, 100) for s in (1013, 900, 800, 700, 600, 500, 400)}, 2.0)
            y300 = call["bands"][300]["y"]
            assert Y0 + _mig(311, 1013, 100) - 1.5 <= y300 <= Y0 + _mig(300, 1013, 100) + 1.5, where
    assert flagged, "no sharp lane was flagged; the test no longer reaches a shifted anchor pair"


def test_doublet_never_takes_merged_bands():
    """The per-gel merge vote cannot fold 200/100 bp into the doublet."""
    lad = ladders.load("hyperladder-100bp")
    bands = {s: dict(y=float(i), status="detected") for i, s in enumerate(lad.sizes)}
    bands[200] = dict(y=None, status="missing")
    bands[100] = dict(y=None, status="missing")
    call = dict(bands=bands, flags=[], merged=[])
    _set_merge(call, lad, True)
    assert call["merged"] == []
    assert bands[200]["status"] == bands[100]["status"] == "missing"
    # HyperLadder 50bp still merges its smallest bands when the gel votes so
    lad50 = ladders.load("hyperladder-50bp")
    b50 = {s: dict(y=float(i), status="detected") for i, s in enumerate(lad50.sizes)}
    b50[50] = dict(y=None, status="missing")
    call50 = dict(bands=b50, flags=[], merged=[])
    _set_merge(call50, lad50, True)
    assert call50["merged"] == [100, 50] and b50[50]["status"] == "merged"


def test_hyperladder_50bp_synthetic_lane():
    lad = ladders.load("hyperladder-50bp")
    for sd0, grow in [(2.2, 0.8), (3.0, 1.0), (3.5, 1.5)]:
        call = _call(_lane(list(lad.ng.items()), 2000, 50, 0, sd0, grow), lad)
        assert call["bands"][1000]["status"] == "anchor" and call["bands"][300]["status"] == "anchor"
        _check(call, {s: Y0 + _mig(s, 2000, 50) for s in lad.sizes}, 2.0)
        assert not [f for f in call["flags"] if f.startswith(WRONG_BANDS)]


def _hl1kb_bands():
    """HyperLadder 1kb with the doublet drawn as two bands that run together."""
    lad = ladders.load("hyperladder-1kb")
    return lad, [(s, n) for s, n in lad.ng.items() if s != 1500] + [(1500, 15), (1517, 15)]


def test_hyperladder_1kb_synthetic_lane():
    """Anchors and 8000 to 400 bp are placed, the doublet between 1517 and
    1500 bp. 200 bp (20 ng, after the widest gap) may be missed by the outward
    walk, but it is never reported as merged into 400 bp."""
    lad, bands = _hl1kb_bands()
    for sd0, grow in [(2.2, 0.8), (3.0, 1.0), (3.5, 1.5), (4.0, 1.0)]:
        for seed in range(3):
            call = _call(_lane(bands, 10037, 200, seed, sd0, grow), lad)
            where = f"sd {sd0}+{grow}, seed {seed}"
            assert call["bands"][10037]["status"] == "anchor", where
            assert call["bands"][1000]["status"] == "anchor", where
            _check(call, {s: Y0 + _mig(s, 10037, 200) for s in HL1KB_SIZES if s not in (1500, 200)}, 2.0)
            y1500 = call["bands"][1500]["y"]
            assert Y0 + _mig(1517, 10037, 200) - 1.5 <= y1500 <= Y0 + _mig(1500, 10037, 200) + 1.5, where
            assert call["merged"] == [], where
            assert call["bands"][200]["status"] in ("detected", "missing"), where
            assert not [f for f in call["flags"] if f.startswith(("No ladder", "Reference", "Band order"))], where


def test_hyperladder_1kb_saturated_flagged_when_shifted():
    """Published 1kb ladders are often over-exposed: the 10-4 kb bands and
    1000/800/600 bp saturate to the same height and the anchors can land one
    or more bands off. Every such lane must reach the review list."""
    lad, bands = _hl1kb_bands()
    shifted = 0
    for sat in (60, 80, 100, 140):
        for sd0, grow in [(2.2, 0.8), (3.0, 1.0), (3.5, 1.5)]:
            for seed in range(2):
                img = np.clip(_lane(bands, 10037, 200, seed, sd0, grow), 0, sat)
                call, review = _review(img, lad)
                ok = all(abs(call["bands"][s]["y"] - Y0 - _mig(s, 10037, 200)) <= 2.0 for s in (10037, 1000))
                if not ok:
                    shifted += 1
                    assert any(WRONG_BANDS in m for m in review), f"saturation {sat}, sd {sd0}, seed {seed}"
    assert shifted, "no saturated lane shifted; the test no longer reaches a shifted anchor pair"


# ---- sample size labels

def _ladder_call(lad, top, bottom, missing=()):
    """Ladder call with every band on its true position except `missing`."""
    bands = {s: (dict(y=None, status="missing") if s in missing
                 else dict(y=Y0 + _mig(s, top, bottom), status="detected")) for s in lad.sizes}
    return dict(bands=bands, flags=[], merged=[])


def _size_label(lad, calls, top, bottom, bp, lane_index=1):
    """Size label and estimate for a sample band of `bp` sized from `calls`."""
    cals = [(k, Calibration(c, Y0)) for k, c in calls]
    est, inr, low = size_at(cals, lane_index, _mig(bp, top, bottom))
    return _fmt_bp(dict(bp=est, in_range=inr, bottom_bp=low), lad), est


def test_hyperladder_100bp_below_doublet_labelled_lt300():
    """With 200 and 100 bp not found, sizing stops at the 300/311 doublet, so a
    250 bp band must read "<300", not "<100" (the chart's smallest band)."""
    lad = ladders.load("hyperladder-100bp")
    call = _ladder_call(lad, 1013, 100, missing=(200, 100))
    label, est = _size_label(lad, [(1, call)], 1013, 100, 250)
    assert label == "<300" and est < 300
    label, _ = _size_label(lad, [(1, call), (5, call)], 1013, 100, 250, lane_index=3)
    assert label == "<300"
    full = _ladder_call(lad, 1013, 100)
    assert _size_label(lad, [(1, full)], 1013, 100, 200)[0] == "200"
    assert _size_label(lad, [(1, full)], 1013, 100, 80)[0] == "<100"


def test_hyperladder_1kb_size_labels():
    """200 bp is often not found (see the synthetic lane test); sizing then
    stops at 400 bp, so a 300 bp band reads "<400", not "<200"."""
    lad = ladders.load("hyperladder-1kb")
    call = _ladder_call(lad, 10037, 200, missing=(200,))
    label, est = _size_label(lad, [(1, call)], 10037, 200, 300)
    assert label == "<400" and est < 400
    full = _ladder_call(lad, 10037, 200)
    assert _size_label(lad, [(1, full)], 10037, 200, 200)[0] == "200"
    assert _size_label(lad, [(1, full)], 10037, 200, 2000)[0] == "2000"
    assert _size_label(lad, [(1, full)], 10037, 200, 150)[0] == "<200"


def test_hyperladder_50bp_size_labels():
    """Fully detected: the labels are as before this change. With the 50 bp band
    merged into 100 bp, a band below 100 bp reads "<100" instead of "<50"."""
    lad = ladders.load("hyperladder-50bp")
    full = _ladder_call(lad, 2000, 50)
    assert _size_label(lad, [(1, full)], 2000, 50, 40)[0] == "<50"
    assert _size_label(lad, [(1, full)], 2000, 50, 3000)[0] == ">2000"
    assert _size_label(lad, [(1, full)], 2000, 50, 100)[0] == "100"
    assert _size_label(lad, [(1, full)], 2000, 50, 50)[0] == "50"
    merged = _ladder_call(lad, 2000, 50, missing=(50,))
    _set_merge(merged, lad, True)
    assert merged["bands"][50]["status"] == "merged"
    assert _size_label(lad, [(1, merged)], 2000, 50, 70)[0] == "<100"


if __name__ == "__main__":
    fails = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"ok    {name}")
            except Exception as e:  # noqa: BLE001
                fails += 1
                print(f"FAIL  {name}: {e}")
    sys.exit(1 if fails else 0)
