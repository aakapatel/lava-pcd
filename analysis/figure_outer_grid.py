"""Outer-column alignment helpers shared by make_nature_figures.py and
make_nature_ed_figures.py.

Rule: every panel's OUTER tight bounding box (axes box, tick labels, axis
labels and any legend or annotation drawn with the axes, but not the
letter/descriptor line, which is placed afterwards) spans exactly the outer
column [L, R] in millimetres of the figure. `fit_outer` moves and resizes the
axes of a panel group until that holds; `outer_lr_mm` measures it with the Agg
renderer; `assert_outer` prints L and R per panel and fails beyond a tolerance.
"""
from __future__ import annotations

import matplotlib
import matplotlib.transforms as mtrans

MM = 1.0 / 25.4


def _lr_mm(fig, axes):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    bb = mtrans.Bbox.union([a.get_tightbbox(r) for a in axes])
    px_mm = fig.dpi * MM
    return bb.x0 / px_mm, bb.x1 / px_mm


def outer_lr_mm(fig, axes):
    """(L, R) in mm of the union tight bbox of `axes` (an axes or a list)."""
    axes = list(axes) if isinstance(axes, (list, tuple)) else [axes]
    old = fig.dpi
    fig.set_dpi(400)
    try:
        return _lr_mm(fig, axes)
    finally:
        fig.set_dpi(old)


def fit_outer(fig, axes, L, R, aspect_hw=None, iters=6):
    """Move/resize `axes` (first one is the reference; the others take its x
    position and width, e.g. twin axes or stacked strips) so that their union
    tight bbox spans [L, R] mm. aspect_hw: if given, the reference height is
    kept equal to width * aspect_hw with its top edge fixed (an equal-aspect
    panel). Returns the final reference position in mm (x, y, w, h)."""
    axes = list(axes) if isinstance(axes, (list, tuple)) else [axes]
    W, H = fig.get_size_inches() / MM
    ref = axes[0]
    for _ in range(iters):
        l, r = outer_lr_mm(fig, axes)
        p = ref.get_position()
        x0, x1 = p.x0 * W, p.x1 * W
        dl, dr = x0 - l, r - x1
        nx0, nx1 = L + dl, R - dr
        if abs(l - L) < 0.05 and abs(r - R) < 0.05:
            break
        for a in axes:
            q = a.get_position()
            if a is ref and aspect_hw is not None:
                top = q.y1 * H
                h = (nx1 - nx0) * aspect_hw
                a.set_position([nx0 / W, (top - h) / H, (nx1 - nx0) / W, h / H])
            else:
                a.set_position([nx0 / W, q.y0, (nx1 - nx0) / W, q.height])
    p = ref.get_position()
    return p.x0 * W, p.y0 * H, p.width * W, p.height * H


def assert_outer(fig, panels, tol=0.3, label=""):
    """panels: list of (name, axes, L, R). Prints measured L, R and asserts."""
    bad = []
    for name, axes, L, R in panels:
        l, r = outer_lr_mm(fig, axes)
        print(f"  outer {label}{name}: L {l:.2f}  R {r:.2f}  (target {L:.1f} to {R:.1f}) mm")
        if abs(l - L) > tol or abs(r - R) > tol:
            bad.append((name, round(l, 2), round(r, 2), L, R))
    if bad:
        raise AssertionError(f"outer span off target beyond {tol} mm: {bad}")


def report_outer(fig, panels, label=""):
    """Measurement only, for figures whose layout cannot be forced."""
    for name, axes in panels:
        l, r = outer_lr_mm(fig, axes)
        print(f"  outer {label}{name}: L {l:.2f}  R {r:.2f} mm")


def report_all(fig, label=""):
    """Measurement for every axes of a figure (inset axes are skipped),
    printed as L, R in mm; used where the layout is not forced."""
    axes = [a for a in fig.axes if a.get_visible() and not a.get_label() == "<colorbar>"]
    for i, a in enumerate(axes):
        l, r = outer_lr_mm(fig, a)
        print(f"  outer {label}axes{i}: L {l:.1f}  R {r:.1f}  width {r - l:.1f} mm")
