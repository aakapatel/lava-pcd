"""Replace burnt-in screenshot labels by vector text (Extended Data Figs 3 and 8).

A label that sits on a uniform dark background is erased from the array
(pixels that are near white inside a recorded pixel box, grown by a few
pixels, are set to the local background colour) and the same words are drawn
again with matplotlib at the figure's text size. Boxes are in the pixel
coordinates of the array they are applied to and are recorded in the figure
scripts and the panel manifest.
"""
from __future__ import annotations

import matplotlib.patheffects as pe
import numpy as np
from scipy import ndimage as ndi


def mask_whitish(img, box, thresh=170, grow=4, fill=(0, 0, 0)):
    """Erase near-white pixels inside box = (x0, y0, x1, y1). Returns a copy
    and the number of pixels changed."""
    x0, y0, x1, y1 = box
    out = img.copy()
    sub = out[y0:y1, x0:x1]
    m = sub.min(2) > thresh
    m = ndi.binary_dilation(m, iterations=grow)
    sub[m] = fill
    return out, int(m.sum())


def draw_labels(ax, texts, arrows=(), fontsize=7.0):
    """texts: dicts with x, y (image pixels), s, and optional ha, va, weight,
    color. arrows: (x0, y0, x1, y1) pixel tuples drawn as white arrows."""
    halo = [pe.withStroke(linewidth=1.0, foreground="0.05")]
    for t in texts:
        ax.text(t["x"], t["y"], t["s"], ha=t.get("ha", "left"), va=t.get("va", "top"),
                fontsize=fontsize, fontweight=t.get("weight", "normal"),
                color=t.get("color", "w"), path_effects=t.get("halo", halo),
                linespacing=1.1, clip_on=True)
    for (x0, y0, x1, y1) in arrows:
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="-|>", color="w", lw=0.6,
                                    shrinkA=0, shrinkB=0, mutation_scale=5))
