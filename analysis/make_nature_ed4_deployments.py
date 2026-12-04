"""Extended Data Fig. 4 for the Nature build: rockfall inspection missions in
an operating underground mine with the same autonomy stack. The four panels
are the author's own figures 6.11, 6.13, 6.14 and 6.15 from the PhD thesis
(AP_PhD_Thesis.pdf in the project root), rendered at 250 dpi and cropped;
only vector panel letters are added. Output: analysis_out_v10/figures_nature/
ed4_deployments.{pdf,png} at 180 x <=170 mm in Nimbus Sans.

Layout (v13.5): the two panels of each row have the same height and fill the
outer column 2 to 178 mm with a 2 mm gap; 5.5 mm below each row for the
letters. Burnt-in labels on a uniform dark background are erased (pixel boxes
in MASKS, in the pixel coordinates of each cropped panel) and redrawn at 7 pt
by label_replace.py; labels on photographs and the long note in d are left.

Run (from the analysis repo):
  env -u PYTHONPATH PYTHONPATH=src .venv/bin/python analysis/make_nature_ed4_deployments.py
"""
import os, subprocess, tempfile
from pathlib import Path
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys
sys.path.insert(0, str(Path(__file__).parent))
import figure_outer_grid as fog
import label_replace as lr

ROOT = Path(__file__).resolve().parents[1]
THESIS = ROOT.parent / "AP_PhD_Thesis.pdf"
OUT = ROOT / os.environ.get("NATURE_FIGS", "analysis_out_v10/figures_nature")
OUT.mkdir(parents=True, exist_ok=True)
MM = 1 / 25.4
plt.rcParams.update({"font.family": "Nimbus Sans", "font.size": 7, "pdf.fonttype": 3})

# (pdf page, fractional crop box x0,y0,x1,y1) for thesis figs 6.11, 6.13, 6.14, 6.15
PANELS = {
    "a": (161, (0.12, 0.12, 0.92, 0.83)),
    "b": (163, (0.14, 0.16, 0.91, 0.745)),
    "c": (164, (0.08, 0.11, 0.88, 0.40)),
    "d": (164, (0.08, 0.445, 0.88, 0.73)),
}


def render_page(page, dpi=250):
    tmp = Path(tempfile.mkdtemp())
    subprocess.run(["pdftoppm", "-r", str(dpi), "-f", str(page), "-l", str(page), "-png", str(THESIS), str(tmp / "p")], check=True)
    return Image.open(next(tmp.glob("p*.png"))).convert("RGB")


def crop(im, box):
    w, h = im.size
    c = im.crop((int(box[0] * w), int(box[1] * h), int(box[2] * w), int(box[3] * h)))
    a = np.asarray(c.convert("L")); m = a < 245; ys, xs = np.where(m)
    return c.crop((xs.min(), ys.min(), xs.max() + 1, ys.max() + 1))


pages = {}
imgs = {}
for k, (pg, box) in PANELS.items():
    pages.setdefault(pg, render_page(pg))
    imgs[k] = crop(pages[pg], box)


# pixel boxes (x0, y0, x1, y1) of the burnt-in labels to erase, per panel
MASKS = {
    "a": [(15, 19, 90, 90), (15, 705, 90, 774), (15, 1389, 90, 1463),     # A, B, C
          (718, 52, 1249, 121),      # STAGE planner path
          (65, 280, 625, 414),       # Navigating to known map boundary
          (140, 1053, 559, 1178),    # Switch mode to exploration
          (1025, 969, 1305, 1109),   # Robot pose graph
          (93, 1761, 596, 1901)],    # Exploring over and beyond the debris.
    "b": [(1289, 992, 1553, 1048)],  # Side View
    "c": [(462, 338, 590, 377),      # Side view
          (462, 746, 590, 780),      # Top view
          (100, 284, 185, 327),      # Robot
          (40, 623, 320, 697)],      # Vertical exploration to map damaged roof
    "d": [(11, 11, 142, 46),         # Side view
          (11, 405, 135, 441)],      # Top view
}
ARROW_MASKS = {"a": [(843, 1021, 1021, 1048)]}      # arrow into "Robot pose graph" (redrawn)
FLAT_MASKS = {"c": [(910, 580, 1138, 614)],         # "Altitude over time" on its flat box
              "d": [(967, 680, 1209, 714)]}
TEXTS = {
    "a": [dict(x=15, y=19, s="A", weight="bold"), dict(x=15, y=705, s="B", weight="bold"),
          dict(x=15, y=1389, s="C", weight="bold"),
          dict(x=718, y=52, s="STAGE planner path"),
          dict(x=345, y=280, s="Navigating to\nknown map boundary", ha="center"),
          dict(x=350, y=1053, s="Switch mode to\nexploration", ha="center"),
          dict(x=1165, y=969, s="Robot\npose graph", ha="center"),
          dict(x=345, y=1761, s="Exploring over and\nbeyond the debris.", ha="center")],
    "b": [dict(x=1553, y=992, s="Side View", ha="right")],
    "c": [dict(x=590, y=338, s="Side view", ha="right"),
          dict(x=590, y=736, s="Top view", ha="right"),
          dict(x=142, y=284, s="Robot", ha="center"),
          dict(x=40, y=590, s="Vertical\nexploration to\nmap damaged\nroof", ha="left")],
    "d": [dict(x=11, y=11, s="Side view"), dict(x=11, y=405, s="Top view")],
}
ARROWS = {"a": [(843, 1034, 1021, 1034)]}
FLAT_TEXT = {"c": dict(x=1024, y=597, s="Altitude over time"),
             "d": dict(x=1088, y=697, s="Altitude over time")}
LEFT_ALONE = ["b: Third Person View (on the photograph)",
              "c, d: Onboard camera view (on the photograph)",
              "d: three-line note 'Sparse graph is constructed in cluttered area ...' "
              "(redrawn at 7 pt it does not fit between its arrows)"]

W = 180.0
L_OUT, R_OUT, GAP, TOP, LET = 2.0, 178.0, 2.0, 3.0, 5.5
arr = {}
for k in "abcd":
    im = np.asarray(imgs[k]).copy()
    for box in MASKS.get(k, []):
        im, n = lr.mask_whitish(im, box)
        print(f"mask {k} {box}: {n} px")
    for box in ARROW_MASKS.get(k, []):
        im, n = lr.mask_whitish(im, box, grow=2)
        print(f"mask {k} arrow {box}: {n} px")
    for box in FLAT_MASKS.get(k, []):
        x0, y0, x1, y1 = box
        fill = tuple(int(v) for v in np.median(im[y0:y1, x0:x1].reshape(-1, 3), axis=0))
        im, n = lr.mask_whitish(im, box, thresh=200, grow=2, fill=fill)
        print(f"mask {k} flat {box}: {n} px, fill {fill}")
    arr[k] = im
asp = {k: arr[k].shape[1] / arr[k].shape[0] for k in arr}
h1 = (R_OUT - L_OUT - GAP) / (asp["a"] + asp["b"])
h2 = (R_OUT - L_OUT - GAP) / (asp["c"] + asp["d"])
H = TOP + h1 + LET + h2 + LET
assert H <= 170.0, H
fig = plt.figure(figsize=(W * MM, H * MM))
boxes = {"a": (L_OUT, asp["a"] * h1, h1, TOP), "b": (R_OUT - asp["b"] * h1, asp["b"] * h1, h1, TOP),
         "c": (L_OUT, asp["c"] * h2, h2, TOP + h1 + LET),
         "d": (R_OUT - asp["d"] * h2, asp["d"] * h2, h2, TOP + h1 + LET)}
DESC = {"a": "Mine inspection progression", "b": "Rockfall site view",
        "c": "Roof and debris inspection", "d": "Drift with clutter"}
axes = {}
for k, (x, w, h, ytop) in boxes.items():
    ih, iw = arr[k].shape[:2]
    ax = fig.add_axes((x / W, 1 - (ytop + h) / H, w / W, h / H))
    ax.imshow(arr[k], extent=(0, iw, ih, 0), aspect="auto", interpolation="lanczos")
    ax.set_xlim(0, iw); ax.set_ylim(ih, 0); ax.axis("off")
    texts = list(TEXTS.get(k, []))
    if k in FLAT_TEXT:
        texts.append(dict(FLAT_TEXT[k], ha="center", va="center", halo=[]))
    lr.draw_labels(ax, texts, ARROWS.get(k, []))
    axes[k] = ax
    print(f"panel {k}: {w:.1f} x {h:.1f} mm, {iw / (w * MM):.0f} dpi")
fog.assert_outer(fig, [("a", axes["a"], L_OUT, L_OUT + boxes["a"][1]),
                       ("b", axes["b"], R_OUT - boxes["b"][1], R_OUT),
                       ("c", axes["c"], L_OUT, L_OUT + boxes["c"][1]),
                       ("d", axes["d"], R_OUT - boxes["d"][1], R_OUT)], label="ed8 ")
fig.canvas.draw()
renderer = fig.canvas.get_renderer()
fw_px = fig.get_size_inches()[0] * fig.dpi
for k, (x, w, h, ytop) in boxes.items():
    yb = 1 - (ytop + h + 2.8) / H
    tt = fig.text(x / W, yb, k, fontsize=8, fontweight="bold", color="black",
                  va="baseline", ha="left")
    x1 = tt.get_window_extent(renderer=renderer).x1
    fig.text(x1 / fw_px + 1.0 * MM / fig.get_size_inches()[0], yb, DESC[k],
             fontsize=7, fontweight="normal", ha="left", va="baseline")
fig.savefig(OUT / "ed4_deployments.pdf", dpi=300)
fig.savefig(OUT / "ed4_deployments.png", dpi=300)
print(f"figure 180 x {H:.1f} mm; left unreplaced: {LEFT_ALONE}")
print("wrote", OUT / "ed4_deployments.pdf", {k: v.size for k, v in imgs.items()})
