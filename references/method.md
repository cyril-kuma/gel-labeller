# How the tool works

This is the reasoning behind each step, so a result that looks wrong can be traced to the step that produced it.

## 1. Gel, combs and wells (`detect.py`)

The gel is the largest bright region of the image (Otsu threshold on a smoothed copy). If no row or column of that region passes the test (a picture cropped so tight that nothing is left to select), the whole image is used; a gel with a dark surround keeps its own box however small it is in the frame. Comb rows are found by projecting horizontal-gradient energy along slightly tilted lines (−6° to +6°): a comb is the only feature that gives a strong, sharply periodic signal across the gel. A candidate row is kept only if the intensity profile along it repeats with an autocorrelation of at least 0.7.

Along each comb, the well spacing comes from the autocorrelation peak, and a regular grid is fitted to the dark wells. The wells kept are the longest unbroken run of grid points where the well is darker than the gaps either side. Their x positions are refitted as a straight line, since a comb is rigid. A well's vertical centre is the darkness-weighted centroid, because wells often show as two dark bars.

## 2. Lane lines

A single shear per row is chosen to make the lanes as vertical as possible (the sharpest column projection). Each lane is scored for how ladder-like it looks: the number of sharp bands and the contrast relative to the other lanes in the row. Ladder-like lanes are tracked down the gel by intensity centroids, and the fit uses only rows with strong signal. Their offset from the well and their slant are then interpolated across the row for every other lane. On a gel whose lanes bow sideways, lanes do not start exactly under their wells, which is why each lane stores its own `x0`.

## 3. Plate map to lanes (`pipeline.map_lanes`)

With the full layout (Gel, Row, Lane), each lane is looked up directly.

With running well numbers, wells are dealt out across rows in order. A row may start a few wells later than the running count suggests, but only by skipping wells the plate map lists as NA, and only when that lines the plate-map ladders up with the ladder-like lanes. Any skip is reported for review. Then every lane is checked:

- the plate map says ladder but the lane has no ladder pattern: the lane is labelled `Ladder*` and not used for sizing
- the lane looks like a ladder and the plate map says NA: it is used as a ladder and labelled `Ladder*`
- the lane looks like a ladder and the plate map names a sample: the sample keeps its label with an asterisk, and the lane is not used for sizing

All three go to the review list.

## 4. Ladder bands (`ladder_fit.py`)

Candidates are peaks of the negative second derivative of the lane profile, which separates faint bands sitting on the shoulder of a bright one. Two anchor bands start the assignment. By default they are the ladder's primary reference bands (equal top load in the ladder JSON), and the two brightest peaks are taken for them, allowing a band count between them that is off by up to two. A ladder without two equally loaded bands names its anchors in `anchor_bands` (HyperLadder 100bp: 1013 bp and the 300/311 bp doublet). The anchors are then looked for among every peak at least as bright as the lighter anchor's load, and the pair with the right number of bands between them wins before brightness counts. Further reference bands (2000 bp on HyperLadder 50bp) are placed from the strongest candidates in the window where they must fall.

Between two anchors, every order-preserving assignment of candidates to the expected bands is tried. The winner is the one giving the smoothest curve (a quadratic in log bp, also fitted through bands already placed on the next segment) while using clear peaks and leaving few strong peaks unexplained. This beats assuming bands are evenly spaced in log bp, which on these gels was off by up to 10 px between 1000 and 300 bp. Beyond the outer anchors, the tool walks outward one band at a time.

Smallest bands: if they are not found, the tool checks whether the last band found is broader than the one above it. If it is, the missing bands are reported as merged with it. The decision is made once per gel by majority over its ladders, so every ladder on a gel is labelled the same way. A band marked `"doublet": true` is broad by nature, so missing bands are never merged into it.

HyperLadder 100bp: the outward walk was tuned on HyperLadder 50bp. The 200 bp band (20 ng, the faintest) after the large gap below the 300/311 doublet may not pass it, and then 200 and 100 bp are reported missing. Sample bands below 300 bp then show as "<300" (see below), with an extrapolated estimate stored and the lane flagged; read them from the gel. This stays so until the ladder is checked on a real HyperLadder 100bp gel. The doublet is calibrated as 300 bp, so sizes read there are about 1 to 2% low.

HyperLadder 100bp with bands that are narrow compared with the gaps between them (sharp bands, or a long, well-resolved run): the 100 bp steps are so regular that a shifted anchor pair can have the right number of candidates between it, counting small side lobes between sharp bands. The whole ladder is then labelled on the wrong bands. What matters is the ratio of band width to spacing, not the band width alone: on synthetic lanes, bands that were assigned correctly on a short run were assigned to the wrong bands once the same gel ran further. Anchor scoring is left as it is until the ladder is tuned on a real gel. Instead, for a ladder with `anchor_bands`, the call is checked against the profile: every clear peak down to the lower anchor must carry a size, and every detected band must sit where the profile is concave (on a band or a shoulder, not in the dip between two bands). If either fails, the ladder gets "Reference bands may be on the wrong bands" in the review list. A good 2% gel may well be in this range, so expect this flag on many gels until the ladder is tuned. HyperLadder 50bp is not checked this way and is unchanged.

This check catches many shifted ladders, but not all. Interpolated bands are not tested for sitting between two bands, and peaks below the lower anchor are not counted. Shifts also happen on short runs with broad bands, where 1013 and 900 bp run together into one peak: the "300" anchor can then land on the real 200 bp band with every peak above it sized, so nothing is flagged and a 200 bp product is sized as about 300 bp. Whenever HyperLadder 100bp is used, `qc/ladders_<gel>.png` must therefore be checked by eye before any sizes are trusted, even when the review list is empty.

HyperLadder 1kb (insert PI-50092 V5): 14 bands from 200 to 10037 bp, 5 ul per lane. 10037 and 1000 bp carry the most DNA (100 ng each), so they are the anchors under the default rule, with no `anchor_bands`. The 1500/1517 bp doublet (15 + 15 ng) never separates on a 0.8 to 1.5% gel; it is listed once as 1500 bp, 30 ng, `"doublet": true`, so sizes read right at that band are up to about 1% low. Each anchor sits next to an 80 ng band (8000 and 800 bp), so a call one band off is nearly as bright as the right one. For a ladder like this (an anchor carrying less than twice the DNA of a neighbouring band, `Ladder.anchors_outweigh_neighbours`), the call is checked against the lane profile exactly as for an `anchor_bands` ladder (unsized clear peaks between the anchors, detected bands between two peaks), and gets "Reference bands may be on the wrong bands" when the check fails. HyperLadder 50bp anchors carry 2.5 to 5 times their neighbours' DNA, so it is not checked this way and its output is unchanged.

Measured on 38 HyperLadder 1kb ladder lanes from 16 published figures (open-access papers, 0.8 to 1.5% gels where stated), with lanes placed by hand and each lane's bands located by eye before the tool was run:
- Anchors right on 20, wrong on 18. Nearly all wrong ones are over-exposed: the 10 to 4 kb bands, or 1000, 800 and 600 bp, saturate to the same height, and the anchors land one to three bands off (1000 bp on 800 or 600 bp, 10037 on 8000 or 6000 bp). Inverted figures with a bright upper ladder also put 1000 bp too high.
- The warning was on 15 of the 18 wrong ladders. The 3 it missed are saturated ladders cut at the figure edge and a figure where the top bands are 3 to 4 px apart. It was also on 6 of the 20 right ones.
- On right ladders: 200 bp (20 ng, after the widest gap) found on 2 of 13 lanes, 400 bp on 7 of 17, 800 and 600 bp on 10 of 16. Sample bands below the lowest band found then show as "<400" or "<600" with an extrapolated estimate. 2000 bp (20 ng) and the doublet were on the wrong peak on 6 and 5 of the 20, so sizes between 1.5 and 2.5 kb are the least reliable.
- On a short run the 10 kb band can sit within 0.8 lane widths of the wells, above where the ladder profile starts (step 2), and the ladder is then called on the wrong bands. This happened on both ladders of one figure (they were flagged).

Two changes were tried on half of these figures and checked on the other half, set aside beforehand: choosing the anchors by band count first and penalising a pair whose band above the 1000 bp anchor is not much fainter (the doublet has 30% of its DNA). It helped on the tuning half (11 against 7 right) but was worse on the held-out half (10 against 13), so it was not kept. Only the profile check above was kept: it changes no call, and on the held-out half it cut wrong ladders without the warning from 3 to 1.

Whenever HyperLadder 1kb is used, check `qc/ladders_<gel>.png` by eye before trusting any sizes, and prefer an exposure where no ladder band saturates.

## 5. Sizes

Each ladder becomes a calibration from migration distance (band y minus that lane's well y) to log bp, by monotone (PCHIP) interpolation. A sample lane is sized by blending the ladders on either side of it in proportion to its position between them, which absorbs gel tilt and smiling. Sizes outside the ladder range are extrapolated and flagged. Below the range the size shows as "<N", where N is the smallest ladder band actually detected and used for that lane (not the smallest band on the ladder chart), so with HyperLadder 100bp and 200/100 bp missing it is "<300", and with HyperLadder 50bp and its 50 bp band merged into 100 bp it is "<100". The number stored for that band (`size_value` in `calls.json`) is only an extrapolated estimate; read such bands from the gel.

## 6. Sample bands (`bands.py`, `pipeline.analyse`)

Each lane profile has the gap beside the lane subtracted (removes horizontal shading), then a rolling-minimum baseline (removes smear). In a lane next to a ladder, the gap on the ladder side is not used, and a scaled copy of the ladder profile is removed. The scale is the median ratio at the ladder's band positions. Peaks are scored against the noise of all non-ladder lanes in the row (median absolute deviation, scaled to an SD).

A peak becomes a band only if it spans the lane: left, centre and right must all be brighter than just above and below it, with the sides balanced. This drops dust, streaks from damaged wells and ladder bleed. It is also dropped if it is weak and level with a band of the neighbouring ladder, which is glare from that band.

| Call | Rule (defaults) |
|---|---|
| Band | signal/noise ≥ 8 and no taller than 0.6 lane widths |
| Faint | signal/noise ≥ 5, or a strong but diffuse peak |
| No band | nothing that passes the checks above the size cutoff |
| Not read | the row has under 3 px of run region below the wells, so nothing was looked at; not the same as No band |

Features taller than one lane width are treated as smear, not bands. Bands below the size cutoff (default 200 bp, or half the smallest expected size) are listed separately as possible primer dimer and do not count as amplification.

These thresholds were set on two HyperLadder 50bp gels (Ig heavy/light chain PCR, November 2026) where every lane was checked by eye. Expect to revisit them for very different images, such as a much brighter imager or a different stain.

## 7. Output

- `<gel>_labelled.png`: the figure. Gels whose lanes slant by more than about 2° are straightened with a horizontal shear, and a note says so.
- `results.xlsx`: Samples (replicates side by side), Lanes, Ladders, Review, Settings. `results.csv` is the Lanes sheet.
- `qc/`: overlay, ladder sheet and lane strips for the checkpoint.
- `calls.json`, `layout.json`: everything needed to redraw the figure.

## Adding a ladder

Copy `ladders/hyperladder-50bp.json`, list the bands (bp and ng for the standard load) and set `reference_bands` with the brightest first. Two that share the highest ng anchor the assignment. If no two bands share the highest load, name two well-separated, easy-to-recognise bands in `anchor_bands` instead (as in `ladders/hyperladder-100bp.json`). A band that is two fragments running together, such as the 300/311 bp doublet of HyperLadder 100bp or the 1500/1517 bp doublet of HyperLadder 1kb, is listed once with the combined ng and `"doublet": true`. If an anchor carries less than twice the DNA of a band next to it (as on HyperLadder 1kb), its calls are checked against the lane profile and flagged when they look shifted (section 4). Add catalogue numbers and aliases so `--ladder` can find it, and cite the manufacturer's band chart in `source`.
