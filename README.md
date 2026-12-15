# gel-labeller

Labels agarose gel images with sample IDs from a plate map, draws ladder size scales, and calls bands (with estimated sizes) into a results table.

`SKILL.md` is the workflow Claude follows. This file is for running the tool by hand.

## Install

Python 3.10 or later.

```bash
pip install -r requirements.txt
export PYTHONPATH=$PWD/scripts
```

## Use

```bash
# 1. find combs, wells, lanes and ladder bands; write checkpoint images
python3 -m gel_labeller detect --images gel1.jpeg gel2.jpeg --plate-map wells.xlsx \
    --ladder BIO-33040 --ladder-lot MW426-B097860 --targets IgGH IgMH IgKK IgLL --out run1

# 2. look at run1/qc/*.png and the printed review list; fix run1/layout.json if needed

# 3. draw the figures and write the results table
python3 -m gel_labeller render --layout run1/layout.json --expected IgKK=650
```

Other commands:

```bash
python3 -m gel_labeller template --out plate_map.xlsx   # empty plate map in the recommended layout
python3 -m gel_labeller ladders                          # ladders the tool knows
python3 -m gel_labeller run ...                          # detect and render without stopping
```

Ladders: HyperLadder 50bp (the default) and HyperLadder 100bp (`--ladder hyperladder-100bp` or a BIO-33056/33029/33030 catalogue number). HyperLadder 100bp has not been checked on a real gel yet: its 200 and 100 bp bands may be reported missing, and sample bands below 300 bp then show as "<300": a size below the smallest detected ladder band shows as "<N", where N is that band. The number stored for it (`size_value` in `calls.json`) is only an extrapolated estimate, so read those bands from the gel. It can also put the whole ladder on the wrong bands: when its bands are narrow compared with the gaps between them (sharp bands, or a long, well-resolved run such as a good 2% gel), and on short runs with broad bands, where 1013 and 900 bp run together. The review list warning "Reference bands may be on the wrong bands" catches many of these shifts, but not all, so whenever HyperLadder 100bp is used, check `qc/ladders_<gel>.png` by eye before trusting any sizes. Expect the warning on many gels until the ladder is tuned on a real one.

HyperLadder 1kb (`--ladder hyperladder-1kb` or a BIO-33053/33025/33026 catalogue number) is anchored on its two 100 ng bands, 10037 and 1000 bp. It was checked on 38 ladder lanes from published figures, not yet on a raw imager photo. Its anchors were right on 20 lanes and wrong on 18, nearly all over-exposed ladders where 10 to 4 kb, or 1000, 800 and 600 bp, saturate to the same height and the anchors land one or more bands off. 15 of the 18 got the warning "Reference bands may be on the wrong bands"; 3 did not, and 6 correct ladders got it anyway. On correct ladders, 200 bp was found on 2 of 13 lanes and 400 bp on 7 of 17, so sample bands below the lowest band found show as "<400" (or "<600"). 2000 bp and the 1500/1517 bp doublet were on the wrong peak on about a third of them, so sizes between 1.5 and 2.5 kb are the least reliable. Expose for the ladder (no saturated bands) where you can, and whenever HyperLadder 1kb is used, check `qc/ladders_<gel>.png` by eye before trusting any sizes.

## Plate map

The recommended layout has one row per lane:

| Gel | Row | Lane | Sample | Replicate | Target | Type |
|---|---|---|---|---|---|---|
| 1 | 1 | 1 | Ladder | | | ladder |
| 1 | 1 | 2 | B1 | 1 | IgGH | |

Type is optional (sample, ladder, nc, pc, empty) and is worked out from the sample name when left blank. A sheet with only Sample, Replicate and a running Well number also works. The tool then has to infer where each comb row starts and reports every guess for review.

## Outputs

| File | Contents |
|---|---|
| `<gel>_labelled.png` | labelled figure with size scales and notes |
| `results.xlsx` | Samples, Lanes, Ladders, Review and Settings sheets |
| `results.csv` | the Lanes sheet |
| `qc/overlay_<gel>.png` | detected combs, wells, lane lines and ladder bands |
| `qc/ladders_<gel>.png` | each ladder magnified with its size calls |
| `qc/lanes_<gel>_row<N>.png` | lanes cut out along their own lines, with calls marked |
| `layout.json`, `calls.json` | everything needed to redraw the figure |

## Docs

- `references/method.md`: how each step works, the thresholds, adding a ladder
- `references/layout.md`: the fields in `layout.json` and how to correct them

## Test

The test gels are research data and are not in this repository. With a local folder of images, plate map and truth files:

```bash
GEL_FIXTURES=/path/to/fixtures python3 tests/test_gels.py
```

The ladder definitions and band assignment (synthetic lanes) are tested without images:

```bash
python3 tests/test_ladders.py
```

HyperLadder 1kb calls on published CC BY figures (ladder level, without `detect`) are tested against hand-placed band positions when the figures are in a local folder; the file names and sources are listed in the test:

```bash
LADDER_FIXTURES=/path/to/figures python3 tests/test_ladders_published.py
```

The crash-guard tests use synthetic images and need no fixtures:

```bash
python3 tests/test_crash_guards.py
```
