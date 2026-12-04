#!/usr/bin/env python3
"""Onboard-map views panel (survey figure, panel a), rendered from data.

The panel replaces the hand-made Foxglove composite ``figures/pcl.png``. Every
view is rendered from the dense accumulated lidar cloud of the first long
flight with a scripted perspective camera, so the orientation triads and the
viewing frusta drawn on the overview are computed from the same camera
matrices that made the rasters.

Stages (each one caches into ``analysis_out_v10/onboard_views/``):

    # 1. bag topics -> bag_extract.npz (needs ``rosbags``; system python3)
    python3 analysis/onboard_views_panel.py extract
    # 2. view rasters + views.json (project venv; about 2 min)
    env -u PYTHONPATH PYTHONPATH=src .venv/bin/python analysis/onboard_views_panel.py render
    # 3. standalone preview through draw_panel (panel_preview.png / .pdf)
    env -u PYTHONPATH PYTHONPATH=src .venv/bin/python analysis/onboard_views_panel.py preview

The integrator calls ``draw_panel(fig, x_mm, y_mm, w_mm)``, which only reads
the cached rasters and ``views.json``.

Frames. The cloud, the trajectory and the planning graph are all in the DLIO
``world`` frame (x forward at take-off, z up). The registration of that frame
into the paper's local east, north, up frame is ``analysis_out/
transform_ed_slice.json``; it is used here only to orient the triads, and
``render`` checks that the dense cloud is in the frame the transform expects
(see ``verify_frame``) before the triads are labelled E, N, Up (otherwise
x, y, z).
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis_out_v10" / "onboard_views"
DENSE = Path("/home/aakapatel/rosbags/LavaTube_Iceland/dense_maps/"
             "first_long_flight_voxel20mm.pcd")
BAG = Path("/home/aakapatel/rosbags/LavaTube_Iceland/April2025/"
           "Iceland_Apr_25/day2/first_long_flight")
TRANSFORM = ROOT / "analysis_out" / "transform_ed_slice.json"
RAW_MAP = ROOT / "maps" / "tube_10cm.pcd"
REGISTERED = ROOT / "maps" / "tube_10cm_ed_ortho.pcd"
MM = 1 / 25.4

POSE_TOPIC = "/shafterx2/dlio/odom_node/pose"
GRAPH_TOPIC = "/shafterx2/global_planning_graph"
# planning step shown in the graph view, seconds after the first DLIO pose
GRAPH_T = 72.0

BROWN = np.array([150, 104, 66]) / 255.0      # sampled from pcl.png
GREEN = "#22e61c"                             # trajectory, as in pcl.png
MARK = "#1f3fbf"                              # camera markers and frusta
VOXEL = 0.02                                  # m, voxel size of the dense cloud
SS = 2                                        # supersampling factor

# Panel layout in fractions of the panel width (x, w) and height (y from the
# top, h); the panel is 176 mm wide and ASPECT * width high.
ASPECT = 0.262
LAYOUT = {
    "stairs":   (0.000, 0.000, 0.184, 0.492),
    "chamber":  (0.000, 0.508, 0.184, 0.492),
    "overview": (0.190, 0.000, 0.460, 1.000),
    "detail1":  (0.372, 0.020, 0.126, 0.440),
    "detail2":  (0.508, 0.020, 0.126, 0.440),
    "graph":    (0.655, 0.000, 0.345, 1.000),
}
PANEL_PX = 9000          # raster width of the whole panel (1300 dpi at 176 mm)

# Cameras in the DLIO world frame: position, look-at point, vertical field of
# view (deg). ``k`` is the ink gain of the tone map (see ``tone``), ``blur``
# the splat radius in supersampled pixels, ``depth`` the length of the frustum
# drawn on the overview in metres (default: the distance to the look-at
# point). Views with ``zpow`` are interior views rendered by ``splat_layers``
# between the ``near`` and ``far`` clip distances. Views 1 and 2 are both in
# the last 30 m of the flown passage; 3 and 4 look at two bends from outside.
VIEWS = {
    "overview": dict(pos=(312.0, -14.0, 253.0), look=(118.0, 72.0, 0.0),
                     fov=23.0, k=0.35, blur=0.7, label=None),
    "stairs":   dict(pos=(187.5, 98.0, 0.3), look=(195.0, 109.0, -6.5),
                     fov=60.0, k=0.17, blur=0.0, far=45.0, zpow=1.4, surfel=0.008,
                     near=2.5, label="1", depth=10.0),
    "chamber":  dict(pos=(196.5, 111.5, -2.5), look=(200.5, 127.0, -4.8),
                     fov=60.0, k=0.12, blur=0.0, far=45.0, zpow=1.4, surfel=0.008,
                     label="2", depth=10.0),
    "detail1":  dict(pos=(64.1, -16.7, 21.0), look=(78.0, 13.0, 2.0),
                     fov=44.0, k=0.5, blur=0.7, far=70.0, label="3"),
    "detail2":  dict(pos=(128.8, 16.8, 19.0), look=(143.0, 46.0, 0.0),
                     fov=44.0, k=0.5, blur=0.7, far=70.0, label="4"),
    "graph":    dict(pos=(32.0, -17.0, 28.0), look=(11.0, 3.0, 3.0),
                     fov=45.0, k=0.14, blur=0.9, label="5"),
}


# ---------------------------------------------------------------- geometry
def camera(pos, look, fov, w, h, up=(0.0, 0.0, 1.0)):
    """Pinhole camera. R rows are right, down, forward in world coordinates;
    a world point p maps to pixel (cx + f x/z, cy + f y/z) with
    (x, y, z) = R (p - pos)."""
    pos = np.asarray(pos, float)
    fwd = np.asarray(look, float) - pos
    dist = float(np.linalg.norm(fwd))
    fwd /= dist
    right = np.cross(fwd, np.asarray(up, float))
    right /= np.linalg.norm(right)
    down = np.cross(fwd, right)
    f = 0.5 * h / np.tan(np.radians(fov) / 2)
    return dict(pos=pos.tolist(), look=list(map(float, look)), up=list(up),
                fov_deg=float(fov), w=int(w), h=int(h), f=float(f),
                R=np.vstack([right, down, fwd]).tolist(), look_dist=dist)


def project(cam, pts, scale=1.0):
    """World points -> (u, v, depth) in pixels of the raster times ``scale``."""
    R = np.asarray(cam["R"])
    c = (np.asarray(pts, float).reshape(-1, 3) - np.asarray(cam["pos"])) @ R.T
    z = c[:, 2]
    zs = np.where(np.abs(z) < 1e-9, 1e-9, z)
    f = cam["f"] * scale
    u = cam["w"] * scale / 2 + f * c[:, 0] / zs
    v = cam["h"] * scale / 2 + f * c[:, 1] / zs
    return u, v, z


def frustum_corners(cam, depth):
    """Apex and the four corners of the image rectangle at ``depth`` (world)."""
    R = np.asarray(cam["R"])
    hw, hh = cam["w"] / 2 / cam["f"], cam["h"] / 2 / cam["f"]
    pos = np.asarray(cam["pos"])
    cor = [pos + depth * (R[2] + sx * hw * R[0] + sy * hh * R[1])
           for sx, sy in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    return pos, np.array(cor)


# ---------------------------------------------------------------- rendering
def load_pcd_xyz(path):
    """x y z of a binary float32 PCD (the dialect lava_pcd and the dense-map
    script write) as an (n, 3) float32 array."""
    with open(path, "rb") as fh:
        n = nf = None
        while True:
            line = fh.readline()
            if not line:
                raise ValueError(f"{path}: no DATA line")
            if line.startswith(b"FIELDS"):
                fields = line.split()[1:]
                nf = len(fields)
                if fields[:3] != [b"x", b"y", b"z"]:
                    raise ValueError(f"{path}: fields {fields}")
            elif line.startswith(b"POINTS"):
                n = int(line.split()[1])
            elif line.startswith(b"DATA"):
                if line.split()[1] != b"binary":
                    raise ValueError(f"{path}: {line!r}")
                break
        a = np.fromfile(fh, dtype="<f4", count=n * nf).reshape(n, nf)
    return np.ascontiguousarray(a[:, :3])


def splat(pts, cam, ss=SS, near=0.3, far=None, nthreads=16):
    """Points per supersampled pixel, shape (h*ss, w*ss), float32."""
    W, H = cam["w"] * ss, cam["h"] * ss
    R = np.asarray(cam["R"], np.float32)
    pos = np.asarray(cam["pos"], np.float32)
    f = np.float32(cam["f"] * ss)

    def work(chunk):
        c = (chunk - pos) @ R.T
        z = c[:, 2]
        ok = z > near
        if far is not None:
            ok &= z < far
        c = c[ok]
        z = c[:, 2]
        u = np.floor(W / 2 + f * c[:, 0] / z).astype(np.int64)
        v = np.floor(H / 2 + f * c[:, 1] / z).astype(np.int64)
        ok = (u >= 0) & (u < W) & (v >= 0) & (v < H)
        return np.bincount(v[ok] * W + u[ok], minlength=W * H).astype(np.float32)

    step = max(1, len(pts) // nthreads + 1)
    chunks = [pts[i:i + step] for i in range(0, len(pts), step)]
    acc = np.zeros(W * H, np.float32)
    with ThreadPoolExecutor(nthreads) as ex:
        for part in ex.map(work, chunks):
            acc += part
    return acc.reshape(H, W)


def splat_layers(pts, cam, far, zpow, surfel, ss=SS, near=1.0, nlayers=10,
                 nthreads=16):
    """Interior views. A fixed-size dab makes a wall 3 m away a hundred times
    fainter than one 30 m away, because the 2 cm cloud covers fewer pixels up
    close. Here the points are binned into log-spaced depth layers; each layer
    is weighted by (far / depth)**zpow (2 gives every surface the same ink,
    less keeps some fading towards the camera) and blurred to the projected
    size of a ``surfel`` m dab, so near walls fill in instead of breaking into
    dots. Returns the weighted density and the density of one surface of the
    2 cm cloud seen face-on at the far clip, the reference of the tone map."""
    from scipy.ndimage import gaussian_filter
    W, H = cam["w"] * ss, cam["h"] * ss
    R = np.asarray(cam["R"], np.float32)
    pos = np.asarray(cam["pos"], np.float32)
    f = np.float32(cam["f"] * ss)
    lr = np.log(far / near) / nlayers

    def work(chunk):
        c = (chunk - pos) @ R.T
        z = c[:, 2]
        ok = (z > near) & (z < far)
        c = c[ok]
        z = c[:, 2]
        u = np.floor(W / 2 + f * c[:, 0] / z).astype(np.int64)
        v = np.floor(H / 2 + f * c[:, 1] / z).astype(np.int64)
        ok = (u >= 0) & (u < W) & (v >= 0) & (v < H)
        lay = np.minimum((np.log(z[ok] / near) / lr).astype(np.int64), nlayers - 1)
        return np.bincount((lay * H + v[ok]) * W + u[ok],
                           minlength=nlayers * W * H).astype(np.float32)

    step = max(1, len(pts) // nthreads + 1)
    acc = np.zeros(nlayers * W * H, np.float32)
    with ThreadPoolExecutor(nthreads) as ex:
        for part in ex.map(work, [pts[i:i + step] for i in range(0, len(pts), step)]):
            acc += part
    acc = acc.reshape(nlayers, H, W)
    out = np.zeros((H, W), np.float32)
    for i in range(nlayers):
        zmid = near * np.exp((i + 0.5) * lr)
        sig = float(np.clip(f * surfel / zmid, 0.7, 5.0))
        out += gaussian_filter(acc[i], sig) * (far / zmid) ** zpow
    return out, float((far / (f * VOXEL)) ** 2)


def tone(density, gain, blur, ss=SS, ref=None):
    """Density -> ink coverage in 0..1 at the output resolution. Each point is
    one low-alpha dab, so n overlapping dabs cover 1 - exp(-gain n / ref);
    ref defaults to the median density of the inked pixels, which makes the
    gain independent of the raster size. Returns (coverage, ref)."""
    from scipy.ndimage import gaussian_filter
    d = gaussian_filter(density, blur) if blur > 0 else density
    if ref is None:
        ref = float(np.median(d[d > 1e-3 * d.max()]))
    a = 1.0 - np.exp(-gain * d / ref)
    H, W = a.shape
    return a.reshape(H // ss, ss, W // ss, ss).mean(axis=(1, 3)), ref


def ink_to_rgb(a, colour=BROWN):
    return 1.0 - a[..., None] * (1.0 - colour[None, None, :])


def draw_graph(rgb, cam, graph, ss=SS):
    """Planning graph as the planner published it: LINE_LIST edges and two
    SPHERE_LISTs (vertices, frontier), in the published colours and sizes,
    composited far to near on the cloud raster (rgb float, output size)."""
    from PIL import Image, ImageDraw
    H, W = rgb.shape[:2]
    big = Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8)).resize(
        (W * ss, H * ss), Image.BICUBIC)
    # edges
    lay = Image.new("RGBA", big.size, (0, 0, 0, 0))
    dr = ImageDraw.Draw(lay)
    e = graph["edges"]
    u, v, z = project(cam, e, ss)
    col = tuple(int(255 * c) for c in graph["edge_rgb"])
    order = np.argsort(-(z[0::2] + z[1::2]))
    for i in order:
        a, b = 2 * i, 2 * i + 1
        if z[a] <= 0.3 or z[b] <= 0.3:
            continue
        wpx = max(4.5 * ss, graph["edge_width"] * cam["f"] * ss / (0.5 * (z[a] + z[b])))
        dr.line([(u[a], v[a]), (u[b], v[b])], fill=col + (235,), width=int(round(wpx)))
    big = Image.alpha_composite(big.convert("RGBA"), lay)
    img = np.asarray(big).astype(np.float32)[..., :3] / 255.0
    # spheres, far to near, Lambert plus a small highlight
    items = []
    for key in ("vertices", "frontier"):
        p = graph[key]
        if len(p) == 0:
            continue
        u, v, z = project(cam, p, ss)
        r = 0.5 * graph[key + "_diam"] * cam["f"] * ss / np.maximum(z, 0.3)
        for ui, vi, zi, ri in zip(u, v, z, r):
            if zi > 0.3:
                items.append((zi, ui, vi, ri, np.asarray(graph[key + "_rgb"])))
    items.sort(key=lambda t: -t[0])
    L = np.array([-0.45, -0.60, 0.66])
    L /= np.linalg.norm(L)
    for zi, ui, vi, ri, c in items:
        ri = max(ri, 1.6 * ss)
        x0, x1 = int(np.floor(ui - ri - 1)), int(np.ceil(ui + ri + 2))
        y0, y1 = int(np.floor(vi - ri - 1)), int(np.ceil(vi + ri + 2))
        if x1 <= 0 or y1 <= 0 or x0 >= img.shape[1] or y0 >= img.shape[0]:
            continue
        xs = np.arange(max(x0, 0), min(x1, img.shape[1]))
        ys = np.arange(max(y0, 0), min(y1, img.shape[0]))
        X, Y = np.meshgrid((xs + 0.5 - ui) / ri, (ys + 0.5 - vi) / ri)
        rr = X * X + Y * Y
        cov = np.clip((1.0 - np.sqrt(rr)) * ri + 0.5, 0, 1)
        nz = np.sqrt(np.clip(1.0 - rr, 0, 1))
        lam = np.clip(X * L[0] + Y * L[1] + nz * L[2], 0, 1)
        shade = 0.62 + 0.48 * lam
        spec = 0.35 * np.clip(lam, 0, 1) ** 12
        sc = np.clip(c[None, None, :] * shade[..., None] + spec[..., None], 0, 1)
        sl = (slice(ys[0], ys[-1] + 1), slice(xs[0], xs[-1] + 1))
        img[sl] = img[sl] * (1 - cov[..., None]) + sc * cov[..., None]
    H2, W2 = img.shape[:2]
    return img.reshape(H2 // ss, ss, W2 // ss, ss, 3).mean(axis=(1, 3))


# ---------------------------------------------------------------- stage 1
def cmd_extract(args):
    """Trajectory and the planning graph at GRAPH_T from the bag."""
    import os
    import tempfile
    from rosbags.highlevel import AnyReader
    from rosbags.typesys import Stores, get_typestore
    import yaml

    OUT.mkdir(parents=True, exist_ok=True)
    # metadata.yaml names the .db3 as it was recorded; the file was renamed
    # afterwards, so the reader is given a folder of links with that name.
    meta = yaml.safe_load(open(BAG / "metadata.yaml"))
    want = meta["rosbag2_bagfile_information"]["relative_file_paths"]
    have = sorted(BAG.glob("*.db3"))
    if len(want) != 1 or len(have) != 1:
        raise RuntimeError(f"expected one .db3, metadata {want}, folder {have}")
    tmp = Path(tempfile.mkdtemp(prefix="bag_links_", dir=OUT))
    os.symlink(have[0], tmp / want[0])
    os.symlink(BAG / "metadata.yaml", tmp / "metadata.yaml")
    import atexit
    import shutil
    atexit.register(shutil.rmtree, tmp, ignore_errors=True)

    ts = get_typestore(Stores.ROS2_JAZZY)
    poses, steps, best = [], [], None
    t_first = None
    with AnyReader([tmp], default_typestore=ts) as r:
        cons = [c for c in r.connections if c.topic in (POSE_TOPIC, GRAPH_TOPIC)]
        for c, t, raw in r.messages(connections=cons):
            t = t * 1e-9
            if c.topic == POSE_TOPIC:
                m = r.deserialize(raw, c.msgtype)
                if t_first is None:
                    t_first = t
                p, q = m.pose.position, m.pose.orientation
                poses.append([t, p.x, p.y, p.z, q.x, q.y, q.z, q.w])
                continue
            if t_first is None:
                raise RuntimeError("graph message before the first pose")
            rel = t - t_first
            if best is not None and abs(rel - args.graph_t) >= abs(best[0] - args.graph_t):
                steps.append(rel)
                continue
            m = r.deserialize(raw, c.msgtype)
            steps.append(rel)
            g = {"frame": set()}
            for mk in m.markers:
                pts = np.array([[p.x, p.y, p.z] for p in mk.points], float).reshape(-1, 3)
                g["frame"].add(mk.header.frame_id)
                g[mk.ns] = dict(type=int(mk.type), points=pts,
                                scale=[mk.scale.x, mk.scale.y, mk.scale.z],
                                rgba=[mk.color.r, mk.color.g, mk.color.b, mk.color.a])
            best = (rel, t, g)
    rel, t_abs, g = best
    if set(g) - {"frame"} != {"edges", "vertices", "frontier"}:
        raise RuntimeError(f"unexpected marker namespaces {sorted(g)}")
    if (g["edges"]["type"], g["vertices"]["type"], g["frontier"]["type"]) != (5, 7, 7):
        raise RuntimeError("marker types are not LINE_LIST, SPHERE_LIST, SPHERE_LIST")
    if g["frame"] != {"world"}:
        raise RuntimeError(f"graph frame {g['frame']}")
    poses = np.array(poses)
    np.savez_compressed(
        OUT / "bag_extract.npz", poses=poses, t_first=t_first,
        graph_t_rel=rel, graph_t_abs=t_abs, graph_step_times=np.array(steps),
        edges=g["edges"]["points"], edge_width=g["edges"]["scale"][0],
        edge_rgba=g["edges"]["rgba"],
        vertices=g["vertices"]["points"], vertices_diam=g["vertices"]["scale"][0],
        vertices_rgba=g["vertices"]["rgba"],
        frontier=g["frontier"]["points"], frontier_diam=g["frontier"]["scale"][0],
        frontier_rgba=g["frontier"]["rgba"])
    print(f"poses {len(poses)}, graph steps {len(steps)}, chosen step at "
          f"{rel:.2f} s after the first pose: {len(g['vertices']['points'])} "
          f"vertices, {len(g['edges']['points']) // 2} edges, "
          f"{len(g['frontier']['points'])} frontier spheres")


def load_extract():
    z = np.load(OUT / "bag_extract.npz")
    poses = z["poses"]
    graph = dict(
        t_rel=float(z["graph_t_rel"]), t_abs=float(z["graph_t_abs"]),
        edges=z["edges"], edge_width=float(z["edge_width"]),
        edge_rgb=z["edge_rgba"][:3].tolist(),
        vertices=z["vertices"], vertices_diam=float(z["vertices_diam"]),
        vertices_rgb=z["vertices_rgba"][:3].tolist(),
        frontier=z["frontier"], frontier_diam=float(z["frontier_diam"]),
        frontier_rgb=z["frontier_rgba"][:3].tolist())
    return poses, graph


def quat_R(q):
    x, y, z, w = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


# ---------------------------------------------------------------- stage 2
def verify_frame(dense, n=200000, seed=0):
    """Check that the dense cloud is in the frame the registration expects.

    The transform maps ``maps/tube_10cm.pcd`` (onboard map, DLIO frame) onto
    ``maps/tube_10cm_ed_ortho.pcd`` (registered, orthometric heights). Two
    tests: (1) the dense cloud lies on tube_10cm (nearest neighbour), so both
    are in the same DLIO frame; (2) the transform applied to tube_10cm lands
    on tube_10cm_ed_ortho point for point, up to one constant offset (the
    datum shift applied to the heights after the registration)."""
    from scipy.spatial import cKDTree
    T = np.array(json.load(open(TRANSFORM))["matrix"])
    raw = load_pcd_xyz(RAW_MAP).astype(float)
    reg = load_pcd_xyz(REGISTERED).astype(float)
    rng = np.random.default_rng(seed)
    s = dense[rng.choice(len(dense), n, replace=False)].astype(float)
    d, _ = cKDTree(raw).query(s, workers=-1)
    if len(raw) != len(reg):
        raise RuntimeError("raw and registered maps differ in point count")
    diff = reg - (raw @ T[:3, :3].T + T[:3, 3])
    off = np.median(diff, axis=0)
    resid = np.linalg.norm(diff - off, axis=1)
    res = dict(transform=str(TRANSFORM.relative_to(ROOT)),
               raw_map=str(RAW_MAP.relative_to(ROOT)),
               registered_map=str(REGISTERED.relative_to(ROOT)), n=int(n),
               dense_to_raw_nn_median_m=float(np.median(d)),
               dense_to_raw_nn_p90_m=float(np.percentile(d, 90)),
               dense_to_raw_nn_p99_m=float(np.percentile(d, 99)),
               registered_minus_transformed_offset_m=off.tolist(),
               registered_minus_transformed_resid_max_m=float(resid.max()),
               rotation_det=float(np.linalg.det(T[:3, :3])),
               matrix=T.tolist())
    # tube_10cm is a 10 cm voxel map, so points of the 2 cm cloud sit within
    # a voxel of it when the frames agree; the offset must be vertical only
    res["verified"] = bool(
        res["dense_to_raw_nn_p99_m"] < 0.10 and resid.max() < 1e-3
        and np.hypot(off[0], off[1]) < 1e-3
        and abs(res["rotation_det"] - 1.0) < 1e-6)
    return res


def view_sizes():
    sizes = {}
    for name, (x, y, w, h) in LAYOUT.items():
        sizes[name] = (int(round(w * PANEL_PX)),
                       int(round(h * ASPECT * PANEL_PX)))
    return sizes


def cmd_render(args):
    from PIL import Image
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    poses, graph = load_extract()
    dense = load_pcd_xyz(DENSE)
    print(f"dense cloud {len(dense):,} points, {time.time() - t0:.0f} s")
    prev = OUT / "views.json"
    if args.only and prev.exists():
        meta = json.load(open(prev))
    else:
        meta = dict(views={})
        meta["frame"] = verify_frame(dense)
        print("frame check:", {k: v for k, v in meta["frame"].items() if k != "matrix"})
    meta.update(
        source=str(Path(__file__).relative_to(ROOT)), cloud=str(DENSE),
        bag=str(BAG), cloud_frame="DLIO world (x forward at take-off, z up)",
        graph_topic=GRAPH_TOPIC, pose_topic=POSE_TOPIC,
        graph_time_after_first_pose_s=graph["t_rel"],
        graph_stamp_unix_s=graph["t_abs"],
        graph_counts=dict(vertices=len(graph["vertices"]),
                          edges=len(graph["edges"]) // 2,
                          frontier=len(graph["frontier"])),
        layout=LAYOUT, aspect=ASPECT, supersample=SS)
    # robot pose at the planning step
    i = int(np.argmin(np.abs(poses[:, 0] - graph["t_abs"])))
    meta["robot_at_graph_step"] = dict(
        pose_stamp_unix_s=float(poses[i, 0]), position=poses[i, 1:4].tolist(),
        quaternion_xyzw=poses[i, 4:8].tolist(), pose_index=i)
    sizes = view_sizes()
    scale = args.scale
    for name, v in VIEWS.items():
        if args.only and name not in args.only:
            continue
        t1 = time.time()
        w, h = sizes[name]
        w, h = max(8, int(w * scale)), max(8, int(h * scale))
        cam = camera(v["pos"], v["look"], v["fov"], w, h)
        pts = dense
        if name == "graph":
            # the map as it stood at the planning step is not stored, so the
            # backdrop is the final cloud within lidar reach of the path flown
            # up to that step
            from scipy.spatial import cKDTree
            path = poses[:i + 1:20, 1:4]
            d, _ = cKDTree(path).query(dense[::1], workers=-1,
                                       distance_upper_bound=GRAPH_REACH)
            pts = dense[np.isfinite(d)]
        if "zpow" in v:
            den, ref = splat_layers(pts, cam, v["far"], v["zpow"], v["surfel"],
                                    near=v.get("near", 1.0))
            a, ref = tone(den, v["k"], 0.0, ref=ref)
        else:
            den = splat(pts, cam, far=v.get("far"))
            a, ref = tone(den, v["k"], v["blur"])
        rgb = ink_to_rgb(a)
        if name == "graph":
            rgb = draw_graph(rgb, cam, graph)
        Image.fromarray((np.clip(rgb, 0, 1) * 255 + 0.5).astype(np.uint8)).save(
            OUT / f"{name}.png")
        cam.update(label=v["label"], far_clip_m=v.get("far"),
                   depth_weight_power=v.get("zpow"), surfel_m=v.get("surfel"), ink_gain=v["k"], ink_ref_count=ref, splat_blur=v["blur"],
                   frustum_depth_m=v.get("depth") or cam["look_dist"],
                   raster=f"{name}.png")
        meta["views"][name] = cam
        print(f"{name}: {w}x{h} px, {time.time() - t1:.0f} s")
    json.dump(meta, open(prev, "w"), indent=1)
    print(f"wrote {prev} ({time.time() - t0:.0f} s)")


GRAPH_REACH = 25.0   # m, backdrop of the graph view (see cmd_render)


# ---------------------------------------------------------------- panel
def _mm_axes(fig, x, y, w, h, **kw):
    W, H = fig.get_size_inches() / MM
    return fig.add_axes([x / W, y / H, w / W, h / H], **kw)


def _halo(lw=1.6, color="w"):
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=lw, foreground=color)]


def _triad(ax, cam, axes_world, labels, at=(0.11, 0.17), length_mm=3.0,
           w_mm=None, h_mm=None):
    """Orientation triad from the view's camera rotation: each world axis is
    drawn as its component along the image right and up directions."""
    R = np.asarray(cam["R"])
    ox, oy = at[0] * w_mm, at[1] * h_mm          # mm from the lower-left
    cols = ("#c62828", "#2e7d32", "#1565c0")
    tr = ax.transAxes
    order = np.argsort([-(R[2] @ a) for a in axes_world])[::-1]   # far first
    for j in order:
        a = axes_world[j]
        dx, dy = (R[0] @ a) * length_mm, -(R[1] @ a) * length_mm
        x1, y1 = (ox + dx) / w_mm, (oy + dy) / h_mm
        ax.annotate("", xy=(x1, y1), xytext=(ox / w_mm, oy / h_mm),
                    xycoords=tr, textcoords=tr, zorder=20,
                    arrowprops=dict(arrowstyle="-|>,head_width=0.12,head_length=0.25",
                                    lw=0.9, color=cols[j], shrinkA=0, shrinkB=0,
                                    path_effects=_halo(1.8)))
        n = np.hypot(dx, dy)
        ex, ey = (dx / n, dy / n) if n > 1e-6 else (0.0, 1.0)
        r = max(n + 1.25, 2.3)       # keep the letters of short axes apart
        ax.text((ox + r * ex) / w_mm, (oy + r * ey) / h_mm,
                labels[j], transform=tr, fontsize=5.5, color=cols[j],
                ha="center", va="center", zorder=21, path_effects=_halo(1.4))


def _traj(ax, cam, xyz, width_m, lw_min, lw_max, w_mm):
    """Trajectory as a vector line whose width follows the perspective."""
    from matplotlib.collections import LineCollection
    u, v, z = project(cam, xyz)
    ok = z > 0.5
    seg_ok = ok[:-1] & ok[1:]
    inside = (u > -cam["w"]) & (u < 2 * cam["w"]) & (v > -cam["h"]) & (v < 2 * cam["h"])
    seg_ok &= inside[:-1] | inside[1:]
    if not seg_ok.any():
        return
    P = np.c_[u, v]
    segs = np.stack([P[:-1], P[1:]], axis=1)[seg_ok]
    zz = (0.5 * (z[:-1] + z[1:]))[seg_ok]
    px_per_pt = cam["w"] / (w_mm * MM * 72.0)
    lw = np.clip(width_m * cam["f"] / zz / px_per_pt, lw_min, lw_max)
    ax.add_collection(LineCollection(segs, colors=GREEN, linewidths=lw,
                                     capstyle="round", zorder=5))


def draw_panel(fig, x_mm, y_mm, w_mm):
    """Place the cached view rasters with their vector annotations.

    (x_mm, y_mm) is the lower-left corner of the panel in millimetres from
    the lower-left corner of the figure. Returns (axes_list, h_mm); the axes
    are in the order stairs, chamber, overview, detail1, detail2, graph."""
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    meta = json.load(open(OUT / "views.json"))
    poses, graph = load_extract()
    xyz = poses[::5, 1:4]
    h_mm = w_mm * meta["aspect"]
    if meta["frame"]["verified"]:
        T = np.asarray(meta["frame"]["matrix"])[:3, :3]
        axes_world, tri_labels = [T[0], T[1], T[2]], ("E", "N", "Up")
    else:
        axes_world, tri_labels = list(np.eye(3)), ("x", "y", "z")
    views = meta["views"]
    axes = {}
    for name in ("overview", "stairs", "chamber", "detail1", "detail2", "graph"):
        fx, fy, fw, fh = meta["layout"][name]
        aw, ah = fw * w_mm, fh * h_mm
        ax = _mm_axes(fig, x_mm + fx * w_mm, y_mm + (1 - fy - fh) * h_mm, aw, ah)
        cam = views[name]
        img = np.asarray(Image.open(OUT / cam["raster"]).convert("RGB"))
        if name in ("detail1", "detail2"):
            ax.set_zorder(3)
        ax.imshow(img, extent=(0, cam["w"], cam["h"], 0), interpolation="lanczos",
                  zorder=0)
        ax.set_xlim(0, cam["w"])
        ax.set_ylim(cam["h"], 0)
        ax.set_aspect("auto")
        ax.set_xticks([])
        ax.set_yticks([])
        framed = name in ("stairs", "chamber")
        for s in ax.spines.values():
            s.set_visible(framed)
            s.set_linewidth(0.4)
            s.set_edgecolor("0.45")
        axes[name] = (ax, aw, ah)

    # trajectory
    i_step = meta["robot_at_graph_step"]["pose_index"]
    for name, (ax, aw, ah) in axes.items():
        cam = views[name]
        if name == "graph":
            _traj(ax, cam, poses[:i_step + 1:3, 1:4], 0.22, 0.5, 2.2, aw)
        elif name == "overview":
            _traj(ax, cam, xyz, 0.5, 0.45, 0.8, aw)
        elif name == "stairs":
            _traj(ax, cam, poses[::2, 1:4], 0.10, 0.35, 1.5, aw)

    # robot body frame at the planning step (graph view)
    ax, aw, ah = axes["graph"]
    cam = views["graph"]
    rb = meta["robot_at_graph_step"]
    Rb = quat_R(rb["quaternion_xyzw"])
    p0 = np.asarray(rb["position"])
    u0, v0, _ = project(cam, p0)
    for j, c in ((0, "#b71c1c"), (1, "#1b9e2a"), (2, "#0d1fb5")):
        u1, v1, _ = project(cam, p0 + 1.6 * Rb[:, j])
        ax.plot([u0[0], u1[0]], [v0[0], v1[0]], color=c, lw=1.6,
                solid_capstyle="round", zorder=8)

    # triads and view labels
    for name, (ax, aw, ah) in axes.items():
        cam = views[name]
        at = dict(overview=(0.055, 0.12), graph=(0.085, 0.12)).get(
            name, (0.14, 0.2))
        _triad(ax, cam, axes_world, tri_labels, at=at, w_mm=aw, h_mm=ah)
        if cam["label"]:
            lx, ly = dict(graph=(0.03, 0.955)).get(name, (0.045, 0.915))
            ax.text(lx, ly, cam["label"], transform=ax.transAxes, fontsize=7,
                    fontweight="bold", color=MARK, ha="left", va="center",
                    zorder=22, path_effects=_halo(1.8))

    # camera markers and frusta on the overview
    ax, aw, ah = axes["overview"]
    ov = views["overview"]
    for name in ("stairs", "chamber", "detail1", "detail2", "graph"):
        cam = views[name]
        apex, cor = frustum_corners(cam, cam["frustum_depth_m"])
        ua, va, _ = project(ov, apex)
        uc, vc, _ = project(ov, cor)
        kw = dict(color=MARK, lw=0.35, zorder=9, solid_capstyle="round",
                  solid_joinstyle="round")
        for k in range(4):
            ax.plot([ua[0], uc[k]], [va[0], vc[k]], alpha=0.75, **kw)
        ax.fill(uc, vc, facecolor=MARK, alpha=0.05, edgecolor="none", zorder=8)
        ax.plot(np.r_[uc, uc[0]], np.r_[vc, vc[0]], **kw)
        ax.plot(ua, va, "o", ms=2.2, mfc=MARK, mec="w", mew=0.4, zorder=10)
        off = LABEL_OFFSETS.get(name, (0, -1.6))
        ax.annotate(cam["label"], xy=(ua[0], va[0]), xytext=(off[0] * 2.8346, off[1] * 2.8346),
                    textcoords="offset points", fontsize=7, fontweight="bold",
                    color=MARK, ha="center", va="center", zorder=23,
                    path_effects=_halo(1.8))
    order = ("stairs", "chamber", "overview", "detail1", "detail2", "graph")
    return [axes[n][0] for n in order], h_mm


# label offset from each camera marker on the overview, mm (right, up)
LABEL_OFFSETS = {
    "stairs": (-1.2, 1.7), "chamber": (1.6, 1.2), "detail1": (0.0, -1.9),
    "detail2": (0.0, -1.9), "graph": (0.0, 1.9),
}


def cmd_preview(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": "Nimbus Sans", "font.size": 7,
        "axes.linewidth": 0.5, "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    w_mm = 176.0
    meta = json.load(open(OUT / "views.json"))
    h_mm = w_mm * meta["aspect"]
    fig = plt.figure(figsize=(w_mm * MM, h_mm * MM))
    _, h = draw_panel(fig, 0.0, 0.0, w_mm)
    fig.savefig(OUT / "panel_preview.png", dpi=args.dpi)
    fig.savefig(OUT / "panel_preview.pdf", dpi=600)
    print(f"panel {w_mm:.0f} x {h:.1f} mm -> {OUT / 'panel_preview.png'}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("extract", help="bag -> bag_extract.npz (needs rosbags)")
    p.add_argument("--graph-t", type=float, default=GRAPH_T,
                   help="planning step, seconds after the first DLIO pose")
    p.set_defaults(fn=cmd_extract)
    p = sub.add_parser("render", help="view rasters and views.json")
    p.add_argument("--only", nargs="*", help="render only these views")
    p.add_argument("--scale", type=float, default=1.0,
                   help="raster scale for quick looks (1 = final)")
    p.set_defaults(fn=cmd_render)
    p = sub.add_parser("preview", help="panel_preview.png and .pdf")
    p.add_argument("--dpi", type=float, default=600.0)
    p.set_defaults(fn=cmd_preview)
    args = ap.parse_args()
    args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
