# -*- coding: utf-8 -*-
"""23_revision_figure_rearrangement.py
Splits the original six-panel Figure 1 into
  Figure 1               (panels a-d, unchanged pixels) and
  Supplementary Figure 2 (former panels e and f, relabelled a and b).
No panel is redrawn: the two new files are crops of the original image. The panel
letters "e." and "f." are replaced by the "a." and "b." glyphs of the same image.

Run from the repository root:  python scripts/23_revision_figure_rearrangement.py
Input  : data/raw/Figure_1_original.tif
Outputs: results_revision/figures/Figure_1.tif
         results_revision/figures/Supplementary_Figure_2.tif
"""
import os
import numpy as np
from PIL import Image

SRC = os.path.join("data", "raw", "Figure_1_original.tif")
OUT = os.path.join("results_revision", "figures")
DARK = 200          # a pixel belongs to a drawn element if any channel is below this value
os.makedirs(OUT, exist_ok=True)

img = np.asarray(Image.open(SRC).convert("RGB")).copy()
H, W = img.shape[:2]
dark = img.min(axis=2) < DARK
row_blank = ~dark.any(axis=1)


def blank_bands(min_height=10):
    """Runs of rows without any drawn element, as (first row, last row)."""
    bands, start = [], None
    for y in range(H):
        if row_blank[y] and start is None:
            start = y
        if not row_blank[y] and start is not None:
            if y - start >= min_height:
                bands.append((start, y - 1))
            start = None
    if start is not None:
        bands.append((start, H - 1))
    return bands


def bbox(x0, y0, x1, y1):
    """Bounding box (left, top, right, bottom; right and bottom exclusive) of the drawn pixels in a window."""
    sub = dark[y0:y1, x0:x1]
    ys, xs = np.where(sub.any(axis=1))[0], np.where(sub.any(axis=0))[0]
    return x0 + int(xs.min()), y0 + int(ys.min()), x0 + int(xs.max()) + 1, y0 + int(ys.max()) + 1


bands = blank_bands()
print("image size: %d x %d pixels" % (W, H))
print("blank horizontal bands (first row, last row):", bands)
# the last band is the empty margin below panels e and f; the tallest band above it separates panel d from panels e and f
bottom0 = bands[-1][0]
gap0, gap1 = max(bands[:-1], key=lambda b: b[1] - b[0])
cut = (gap0 + gap1 + 1) // 2
end = bottom0 + 20                      # keep a 20-pixel margin below the lowest drawn row
print("cut between panel d and panels e, f at row %d; lower crop ends at row %d" % (cut, end))

# panel letters: "a." and "b." in the top row of panels, "e." and "f." directly below the cut
letters = {"a": bbox(0, 0, 48, 60), "b": bbox(1455, 0, 1525, 60),
           "e": bbox(0, gap1 + 1, 60, gap1 + 56), "f": bbox(1090, gap1 + 1, 1150, gap1 + 56)}
for k, v in letters.items():
    print("letter %s.: left %d, top %d, width %d, height %d" % (k, v[0], v[1], v[2] - v[0], v[3] - v[1]))

fig1 = img[:cut]
supp = img.copy()
baseline = max(letters["e"][3], letters["f"][3])
for old, new in (("e", "a"), ("f", "b")):
    ox0, oy0, ox1, oy1 = letters[old]
    nx0, ny0, nx1, ny1 = letters[new]
    supp[oy0 - 2:oy1 + 2, ox0 - 2:ox1 + 2] = 255
    glyph = img[ny0:ny1, nx0:nx1]
    h, w = glyph.shape[:2]
    supp[baseline - h:baseline, ox0:ox0 + w] = glyph
supp = supp[cut:end]

f1 = os.path.join(OUT, "Figure_1.tif")
f2 = os.path.join(OUT, "Supplementary_Figure_2.tif")
Image.fromarray(fig1).save(f1, compression="tiff_lzw", dpi=(300, 300))
Image.fromarray(supp).save(f2, compression="tiff_lzw", dpi=(300, 300))

# checks on the written files
r1 = np.asarray(Image.open(f1).convert("RGB"))
r2 = np.asarray(Image.open(f2).convert("RGB"))
assert np.array_equal(r1, img[:cut]), "Figure 1 differs from the upper part of the original"
diff = (r2 != img[cut:end]).any(axis=2)
ys, xs = np.where(diff)
box_e, box_f = letters["e"], letters["f"]
inside = np.zeros_like(diff)
for b in (box_e, box_f):
    inside[max(b[1] - 2 - cut, 0):baseline + 2 - cut, max(b[0] - 2, 0):b[0] + 40] = True
assert not (diff & ~inside).any(), "Supplementary Figure 2 differs from the original outside the two panel letters"
assert not dark[end:].any(), "drawn elements below the lower crop"
print("Figure 1: %d x %d pixels, identical to rows 0-%d of the original" % (r1.shape[1], r1.shape[0], cut - 1))
print("Supplementary Figure 2: %d x %d pixels, identical to rows %d-%d of the original except %d pixels at the two panel letters"
      % (r2.shape[1], r2.shape[0], cut, end - 1, int(diff.sum())))
