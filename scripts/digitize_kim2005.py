#!/usr/bin/env python3
"""Digitize Kim et al. (2005) wall temperatures from Otero-Rodriguez et al. (2019), Fig. 2(b), by marker colour.

Input: the paper PDF (DOI 10.17185/duepublico/48872), page 3, rendered at 300 dpi with Ghostscript.
Calibration: the plot frame (detected as the longest dark horizontal/vertical lines) spans z/D 0-160 and 0-80 C.
Markers: connected components of saturated blue, black and red pixels inside the frame, excluding the legend box and
the T_pc label. The figure is a low-resolution raster; marker centroids are good to about +-0.5 C and +-1 z/D.
Writes cases/sco2/kim2005_wall_temperature.csv and an overlay image for checking.
"""
import subprocess, sys, tempfile
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
root = Path(__file__).resolve().parents[1]
pdf = Path(sys.argv[1]) if len(sys.argv) > 1 else root / "references/Otero_Rodriguez_2019.pdf"
tmp = Path(tempfile.mkdtemp())
subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-sDEVICE=png16m", "-r300", "-dFirstPage=3", "-dLastPage=3",
                f"-sOutputFile={tmp/'p3.png'}", str(pdf)], check=True)
im = Image.open(tmp / "p3.png").convert("RGB"); W, H = im.size
box = (int(0.55*W), int(0.245*H), int(0.92*W), int(0.475*H))
crop = im.crop(box); a = np.asarray(crop).astype(int); R, G, B = a[..., 0], a[..., 1], a[..., 2]
dark = (R < 140) & (G < 140) & (B < 140)
# frame: the lines with the longest CONTINUOUS run of non-white pixels (tick labels give many dark pixels but short runs)
ink = (R + G + B) / 3 < 235          # anything not white, so a marker drawn on the axis does not break the line
def longest_run(v):
    best = cur = 0
    for t in v:
        cur = cur + 1 if t else 0; best = max(best, cur)
    return best
col_run = np.array([longest_run(ink[:, j]) for j in range(ink.shape[1])])
row_run = np.array([longest_run(ink[i, :]) for i in range(ink.shape[0])])
vert = np.nonzero(col_run > 0.6 * ink.shape[0])[0]; horz = np.nonzero(row_run > 0.6 * ink.shape[1])[0]
xl, xr, yt, yb = int(vert.min()), int(vert.max()), int(horz.min()), int(horz.max())
to_z = lambda px: (px - xl) / (xr - xl) * 160.0
to_T = lambda py: (yb - py) / (yb - yt) * 80.0
inside = np.zeros_like(dark); inside[yt+3:yb-2, xl+3:xr-2] = True
legend = np.zeros_like(dark); legend[int(0.73*a.shape[0]):yb, int(0.58*a.shape[1]):xr] = True
label_box = np.zeros_like(dark); label_box[int(0.53*a.shape[0]):int(0.6*a.shape[0]), int(0.74*a.shape[1]):xr] = True
masks = {"20": (B > 150) & (R < 90) & (G < 90),
         "30": (R > 170) & (G < 90) & (B < 90),
         "23": (R < 60) & (G < 60) & (B < 60)}
out, overlay = [], crop.copy(); dr = ImageDraw.Draw(overlay)
for q, m in masks.items():
    m = m & inside & ~legend & ~label_box
    lab, n = ndimage.label(m)
    blobs = [np.nonzero(lab == k) for k in range(1, n + 1)]
    areas = [len(b[0]) for b in blobs if 60 <= len(b[0]) <= 600 and np.ptp(b[1]) <= 30 and np.ptp(b[0]) <= 30]
    single = float(np.median(areas))                  # area of one isolated marker
    for ys, xs in blobs:
        if len(xs) < 60 or np.ptp(ys) > 30: continue  # dust, or text strokes / vertically stacked shapes
        count = max(1, int(round(len(xs) / single)))  # a marker clipped by the axis still counts as one
        if count > 3: continue
        order = np.argsort(xs)                        # touching markers lie side by side along z/D: split along x
        for part in np.array_split(order, count):
            cx, cy = xs[part].mean(), ys[part].mean()
            out.append((float(q), to_z(cx), to_T(cy)))
            dr.ellipse((cx-9, cy-9, cx+9, cy+9), outline=(0, 200, 0), width=2)
out.sort()
dest = root / "cases/sco2/kim2005_wall_temperature.csv"
with open(dest, "w") as f:
    f.write("# Kim et al. 2005 wall temperature, CO2 8 MPa, D 7.8 mm, G 314 kg/m2s, inlet 15 C, vertical upward flow.\n"
            "# Digitized by marker colour from Otero-Rodriguez et al. 2019 (DOI 10.17185/duepublico/48872) Fig. 2(b) by\n"
            "# scripts/digitize_kim2005.py. Low-resolution raster: about +-0.5 C, +-1 z/D. z/D as plotted (origin not documented).\n"
            "q_kw_m2,z_over_d,T_wall_c\n")
    for q, z, T in out: f.write(f"{q:.0f},{z:.2f},{T:.2f}\n")
overlay.save(root / "cases/sco2/kim2005_digitization_overlay.png")
print(f"frame x {xl}-{xr}, y {yt}-{yb}; markers: " + ", ".join(f"q={q}: {sum(1 for o in out if o[0]==float(q))}" for q in masks))
