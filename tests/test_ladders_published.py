"""HyperLadder 1kb ladder calls on published gel figures (ladder level, no detect).

The figures are not kept in this repository. They are open-access figures
under CC BY (attribution below). Put them in one folder under their file
names and point LADDER_FIXTURES at it:

    LADDER_FIXTURES=/path/to/figures python tests/test_ladders_published.py

Without LADDER_FIXTURES the test is skipped. With it, a missing figure is a
failure, so a partial folder cannot pass by accident.

Each lane was placed by hand (x centre, lane pitch d, profile start and end, in
the figure's own pixels; invert for dark-on-light figures), and the 10037 and
1000 bp bands were located by eye before the tool was run, from the authors'
size labels where present and otherwise by counting bands with the insert's
mass pattern. Ranges are the hand position plus or minus 0.4 x the gap to the
next band (at least 2 px), or a saturated blob the authors label as one band.

A lane marked "right" must keep both anchors in range. A lane marked
"flagged" is called on the wrong bands today (saturated or compressed top,
inverted image with a bright upper ladder); it must then carry a review flag
("Reference bands ..."), so a wrong call never goes silent. Getting such a lane
right also passes.

Known silent failures, not asserted here (see references/method.md):
PMC4173931 Fig. 1 B and D (saturated, cut at the figure edge) and PMC6082906
Fig. 1 B (top bands 3 to 4 px apart): wrong anchors with no flag.

Figures (all CC BY, per the PMC Open Access licence code):
  PMC7380007_fig2.jpg, _fig5.jpg   10.1111/1755-0998.12938, Figs 2 and 5
  PMC7212698_fig3.jpg              10.1016/j.micpath.2020.103999, Fig. 3
  PMC6639071_fig3.jpg              10.7554/eLife.45292, Fig. 3
  PMC6474608_fig7.jpg              10.1371/journal.pone.0215592, Fig. 7B
  PMC5099930_fig2.jpg              10.3389/fmicb.2016.01773, Fig. 2
  PMC10278932_fig2.jpg             10.1002/aps3.11524, Fig. 2A
  PMC9504438_fig1.jpg              10.3390/microorganisms10091736, Fig. 1
  PMC11902108_fig1.jpg             10.3390/plants14050809, Fig. 1 (gel 2)
  PMC12174137_fig2.jpg             10.3389/fgeed.2025.1582097, Fig. 2
  PMC9850709_fig2.jpg              10.1186/s13104-023-06272-8, Fig. 2d,e
  PMC4173931_fig1.jpg              10.3389/fnana.2014.00102, Fig. 1
  PMC6082906_fig1.jpg              10.1038/s41598-018-30322-y, Fig. 1
  PMC6067884_fig4s1.jpg            10.7554/eLife.34414, Fig. 4-figure supplement 1
Downloaded from the PMC Open Access subset (pmc-oa-opendata.s3.amazonaws.com).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))

from gel_labeller import ladders  # noqa: E402
from gel_labeller.imaging import load_gray  # noqa: E402
from gel_labeller.ladder_fit import call_ladder  # noqa: E402

FIX = os.environ.get("LADDER_FIXTURES")

# figure, lane, x, d, y_start, y_end, invert, 10037 bp range, 1000 bp range, expect
LANES = [
    ["PMC7380007_fig2", "L", 215, 178, 60, 900, 0, [198.2, 211.8], [513.2, 546.8], "right"],
    ["PMC7380007_fig5", "L0-left", 96, 56, 40, 400, 0, [55.8, 62.2], [226.2, 247.8], "flagged"],
    ["PMC7380007_fig5", "L0-right", 657, 56, 40, 400, 0, [49.6, 58.4], [225.0, 245.0], "flagged"],
    ["PMC7212698_fig3", "L-left", 101, 110, 165, 560, 0, [189.0, 195.0], [331.0, 347.0], "right"],
    ["PMC7212698_fig3", "L-right", 433, 110, 170, 560, 0, [200.0, 206.0], [347.0, 359.0], "right"],
    ["PMC6639071_fig3", "L", 223, 110, 95, 900, 0, [167.4, 178.6], [464.6, 493.4], "flagged"],
    ["PMC6474608_fig7", "B-L", 92, 65, 305, 530, 0, [320, 349], [408.4, 419.6], "flagged"],
    ["PMC5099930_fig2", "A-M1", 33, 28.8, 150, 420, 1, [215.2, 220.8], [319.0, 327.0], "right"],
    ["PMC5099930_fig2", "A-M14", 404, 28.8, 150, 420, 1, [210.2, 215.8], [317.6, 326.4], "flagged"],
    ["PMC5099930_fig2", "B-M1", 40, 47, 615, 870, 1, [672.6, 677.4], [770.0, 778.0], "right"],
    ["PMC5099930_fig2", "B-M10", 473, 47, 615, 870, 1, [664.0, 670.0], [764.2, 773.8], "flagged"],
    ["PMC10278932_fig2", "A-L", 80, 25, 95, 275, 1, [109.2, 114.8], [160.0, 168.0], "flagged"],
    ["PMC9504438_fig1", "A-MW", 68, 27.8, 32, 240, 0, [40.6, 45.4], [151.8, 162.2], "flagged"],
    ["PMC9504438_fig1", "B-MW", 648, 24, 32, 240, 0, [38.0, 42.0], [148.0, 160.0], "flagged"],
    ["PMC11902108_fig1", "g2-L1", 53, 47.6, 347, 575, 0, [358.0, 364.0], [466.8, 481.2], "right"],
    ["PMC11902108_fig1", "g2-L15", 659, 47.6, 347, 575, 0, [357.0, 363.0], [467.4, 482.6], "right"],
    ["PMC12174137_fig2", "b-L1", 70, 24, 428, 520, 1, [437.0, 443.0], [472.0, 478.0], "right"],
    ["PMC12174137_fig2", "b-L7", 213, 24, 428, 520, 1, [436.0, 442.0], [472.0, 478.0], "right"],
    ["PMC12174137_fig2", "c-L1", 65, 24, 680, 765, 1, [697.0, 703.0], [737.0, 743.0], "right"],
    ["PMC12174137_fig2", "c-L7", 209, 24, 680, 765, 1, [697.0, 703.0], [737.0, 743.0], "right"],
    ["PMC12174137_fig2", "e-L", 365, 27, 412, 565, 1, [417.0, 423.0], [491.8, 502.2], "right"],
    ["PMC12174137_fig2", "f-L", 363, 27, 692, 835, 1, [705.0, 711.0], [762.4, 769.6], "right"],
    ["PMC12174137_fig2", "h-L", 576, 26, 412, 570, 1, [420.0, 426.0], [479.4, 486.6], "right"],
    ["PMC12174137_fig2", "i-L", 580, 26, 692, 830, 1, [709.0, 715.0], [769.4, 776.6], "right"],
    ["PMC9850709_fig2", "d-L1", 9, 23, 125, 260, 0, [140.0, 146.0], [201.2, 206.8], "flagged"],
    ["PMC9850709_fig2", "e-L1", 214, 23, 125, 260, 0, [141.0, 145.0], [200.8, 207.2], "flagged"],
    ["PMC4173931_fig1", "A-L", 9, 27, 25, 135, 0, [37.0, 43.0], [87.6, 96.4], "flagged"],
    ["PMC4173931_fig1", "C-L", 14, 27, 185, 300, 0, [198.0, 204.0], [247.6, 256.4], "flagged"],
    ["PMC6082906_fig1", "A-M", 35, 19, 95, 205, 0, [106.0, 110.0], [151.2, 156.8], "right"],
    ["PMC6067884_fig4s1", "L-left", 9, 20, 25, 168, 0, [26, 55], [80.0, 88.0], "flagged"],
    ["PMC6067884_fig4s1", "L-right", 489, 20, 25, 168, 0, [26, 55], [81.4, 88.6], "flagged"],
]


def _in(y, rng):
    return y is not None and rng[0] <= y <= rng[1]


def test_hyperladder_1kb_published_lanes():
    if not FIX or not os.path.isdir(FIX):
        print("LADDER_FIXTURES not set; skipping.")
        return
    lad = ladders.load("hyperladder-1kb")
    fails = []
    for fig, tag, x, d, y0, y1, inv, r10037, r1000, expect in LANES:
        path = os.path.join(FIX, fig + ".jpg")
        if not os.path.isfile(path):
            fails.append(f"{fig}: figure missing from LADDER_FIXTURES")
            continue
        a = load_gray(path, bool(inv))
        call = call_ladder(a, dict(x0=float(x), y0=float(y0), slant=0.0), lad, float(d), float(y0),
                           min(float(y1), a.shape[0] - 1))
        right = _in(call["bands"][10037]["y"], r10037) and _in(call["bands"][1000]["y"], r1000)
        flagged = any(f.startswith(("No ladder", "Reference")) for f in call["flags"])
        if expect == "right" and not right:
            fails.append(f"{fig} {tag}: anchors left their bands "
                         f"(10037 at {call['bands'][10037]['y']}, 1000 at {call['bands'][1000]['y']})")
        if expect == "flagged" and not (right or flagged):
            fails.append(f"{fig} {tag}: anchors on the wrong bands and no review flag")
    assert not fails, "\n".join(fails)


if __name__ == "__main__":
    try:
        test_hyperladder_1kb_published_lanes()
    except AssertionError as e:
        print(f"FAIL\n{e}")
        sys.exit(1)
    print("ok    test_hyperladder_1kb_published_lanes")
