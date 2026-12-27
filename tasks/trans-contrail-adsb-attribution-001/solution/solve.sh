#!/usr/bin/env bash
set -euo pipefail

python3 - <<'PY'
"""Reference solver for trans-contrail-adsb-attribution-001 (v8).

Solves blind 6-DOF camera-and-clock self-calibration from a sparse 20-flight ADS-B
anchor set (projection model, f, phi0, off-center principal point [cx, cy], and
clock_offset_sec), estimates upper-level jet-stream wind velocity from persistent
contrail advection, attributes all 20 anchored flights, masks anchored wakes, and
solves mass 37-track Mode-A 3D-perspective (entry_time_sec, altitude_ft) inversion
via global 1-to-1 Hungarian bipartite contrail assignment while rejecting all 15
dry decoys (null).
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import cv2
import numpy as np
from scipy.optimize import linear_sum_assignment, minimize

VIDEO_PATH = Path("/workspace/assets/sky_timelapse.mp4")
ANCHORED_CSV = Path("/workspace/assets/adsb_tracks.csv")
UNANCHORED_CSV = Path("/workspace/assets/unanchored_tracks.csv")
OUT_PATH = Path("/workspace/answer.json")


def load_video_frames(path: Path) -> np.ndarray:
    cap = cv2.VideoCapture(str(path))
    if not cap.isOpened():
        raise RuntimeError(f"Failed to open video: {path}")
    frames = []
    while True:
        ok, bgr = cap.read()
        if not ok:
            break
        frames.append(cv2.cvtColor(bgr, cv2.COLOR_BGR2RGB))
    cap.release()
    if not frames:
        raise RuntimeError("Video contains zero frames")
    return np.stack(frames, axis=0)


def load_anchored_tracks(path: Path) -> dict[str, list[tuple[float, float, float, float, float]]]:
    tracks: dict[str, list[tuple[float, float, float, float, float]]] = {}
    with path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            tracks.setdefault(row["flight_id"], []).append((
                float(row["radar_time_sec"]),
                float(row["radar_azimuth_deg"]),
                float(row["zenith_deg"]),
                float(row["altitude_ft"]),
                float(row["ground_speed_kt"]),
            ))
    for pts in tracks.values():
        pts.sort(key=lambda item: item[0])
    return tracks


def load_modeA_tracks(path: Path) -> dict[str, list[tuple[float, float, float, float]]]:
    tracks: dict[str, list[tuple[float, float, float, float]]] = {}
    with path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            tracks.setdefault(row["track_id"], []).append((
                float(row["rel_time_sec"]),
                float(row["radar_azimuth_deg"]),
                float(row["horiz_range_m"]),
                float(row["ground_speed_kt"]),
            ))
    for pts in tracks.values():
        pts.sort(key=lambda item: item[0])
    return tracks


def proj_radius(mode: str, f_px: float, ze_rad: np.ndarray) -> np.ndarray:
    if mode == "rectilinear":
        return f_px * np.tan(ze_rad)
    if mode == "equidistant":
        return f_px * ze_rad
    if mode == "equisolid":
        return 2.0 * f_px * np.sin(0.5 * ze_rad)
    if mode == "stereographic":
        return 2.0 * f_px * np.tan(0.5 * ze_rad)
    raise ValueError(f"Unknown projection model: {mode}")


def project_anchored(
    pts: list[tuple[float, float, float, float, float]],
    mode: str,
    f_px: float,
    phi_deg: float,
    dt_add: float,
    cx: float,
    cy: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    ts = np.array([p[0] + dt_add for p in pts], dtype=np.float64)
    ze_rad = np.deg2rad([p[2] for p in pts])
    r = proj_radius(mode, f_px, ze_rad)
    ang = np.deg2rad([p[1] for p in pts]) + np.deg2rad(phi_deg)
    xs = cx + r * np.sin(ang)
    ys = cy - r * np.cos(ang)
    alt_ft = float(np.median([p[3] for p in pts]))
    return ts, xs, ys, alt_ft


def score_wind_advected_track(
    luma: np.ndarray,
    red: np.ndarray,
    blue: np.ndarray,
    ts: np.ndarray,
    xs: np.ndarray,
    ys: np.ndarray,
    alt_ft: float,
    f_px: float,
    v_img_mps: tuple[float, float] = (0.0, 0.0),
) -> tuple[float, int]:
    num_frames, height, width = luma.shape
    fi_start = max(1, int(np.floor(ts[0] / 30.0)))
    fi_end = min(num_frames - 1, int(np.ceil(ts[-1] / 30.0)))
    offs = np.arange(-14, 15, 1, dtype=np.float64)

    alt_m = max(alt_ft * 0.3048, 3000.0)
    px_per_m = f_px / alt_m
    vx_px_s = v_img_mps[0] * px_per_m
    vy_px_s = v_img_mps[1] * px_per_m

    frame_scores: list[tuple[float, int]] = []
    for fi in range(fi_start, fi_end + 1):
        tf = fi * 30.0
        m = (ts >= tf - 29.0) & (ts <= tf - 0.5)
        if int(m.sum()) < 5:
            continue
        ages = tf - ts[m]
        ax = xs[m] + vx_px_s * ages
        ay = ys[m] + vy_px_s * ages
        xy = np.stack([ax, ay], axis=1)
        diffs = np.diff(xy, axis=0)
        cum = np.concatenate([[0.0], np.cumsum(np.hypot(diffs[:, 0], diffs[:, 1]))])
        if cum[-1] < 25.0:
            continue
        sg = np.linspace(0.05 * cum[-1], 0.95 * cum[-1], max(15, int(cum[-1] / 3.0)))
        pts_s = np.stack([np.interp(sg, cum, xy[:, 0]), np.interp(sg, cum, xy[:, 1])], axis=1)
        ok = (
            (pts_s[:, 0] >= 20.0)
            & (pts_s[:, 0] < width - 20.0)
            & (pts_s[:, 1] >= 20.0)
            & (pts_s[:, 1] < height - 20.0)
        )
        if int(ok.sum()) < 8:
            continue
        pts_s = pts_s[ok]
        gx = np.clip(np.round(pts_s[:, 0]).astype(int), 0, width - 1)
        gy = np.clip(np.round(pts_s[:, 1]).astype(int), 0, height - 1)
        clean = (red[fi - 1, gy, gx] < 105.0) & (red[fi, gy, gx] < 155.0) & ((blue[fi - 1, gy, gx] - red[fi - 1, gy, gx]) > 30.0)
        if int(clean.sum()) < 8:
            continue
        pts_s = pts_s[clean]
        if len(pts_s) < 8:
            continue

        tang = np.gradient(pts_s, axis=0)
        ut = tang / (np.linalg.norm(tang, axis=1, keepdims=True) + 1e-6)
        un = np.stack([-ut[:, 1], ut[:, 0]], axis=1)

        px = np.clip(np.round(pts_s[:, 0:1] + un[:, 0:1] * offs[None, :]).astype(int), 0, width - 1)
        py = np.clip(np.round(pts_s[:, 1:2] + un[:, 1:2] * offs[None, :]).astype(int), 0, height - 1)
        pc = luma[fi, py, px]
        pdif = pc - luma[fi - 1, py, px]
        rc = pc - np.median(np.concatenate([pc[:, :5], pc[:, -5:]], axis=1), axis=1, keepdims=True)
        rd = pdif - np.median(np.concatenate([pdif[:, :5], pdif[:, -5:]], axis=1), axis=1, keepdims=True)

        best = -1e9
        for ic in range(8, 21):
            core_c = float(np.median(rc[:, ic - 1:ic + 2].mean(axis=1)))
            core_d = float(np.median(rd[:, ic - 1:ic + 2].mean(axis=1)))
            val = min(core_c, core_d)
            if val > best:
                best = val
        frame_scores.append((best, fi))

    if not frame_scores:
        return 0.0, fi_start
    frame_scores.sort(key=lambda item: (-item[0], item[1]))
    top2 = float(np.mean([x[0] for x in frame_scores[:min(2, len(frame_scores))]]))
    return top2, int(frame_scores[0][1])


def build_ridge_volumes(luma: np.ndarray, red: np.ndarray, blue: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    num_frames, height, width = luma.shape
    h4, w4 = height // 4, width // 4

    luma4 = np.stack([cv2.resize(luma[i], (w4, h4), interpolation=cv2.INTER_AREA) for i in range(num_frames)])
    red4 = np.stack([cv2.resize(red[i], (w4, h4), interpolation=cv2.INTER_AREA) for i in range(num_frames)])
    blue4 = np.stack([cv2.resize(blue[i], (w4, h4), interpolation=cv2.INTER_AREA) for i in range(num_frames)])

    hp4 = np.zeros_like(luma4)
    k4 = np.ones((7, 7), np.uint8)
    for fi in range(1, num_frames):
        lc = luma4[fi]
        dl = lc - luma4[fi - 1]
        val = np.minimum(
            np.clip(lc - cv2.GaussianBlur(lc, (0, 0), 2.5), 0.0, 35.0),
            np.clip(dl - cv2.GaussianBlur(dl, (0, 0), 2.5), 0.0, 35.0),
        )
        val[val < 2.0] = 0.0
        bad = (red4[fi - 1] > 115.0) | (red4[fi] > 155.0) | ((blue4[fi - 1] - red4[fi - 1]) < 20.0)
        bad = cv2.dilate(bad.astype(np.uint8), k4) > 0
        val[bad] = 0.0
        hp4[fi] = cv2.GaussianBlur(val, (0, 0), 3.0)

    hp_full = np.zeros((num_frames, height, width), dtype=np.float32)
    k_full = np.ones((17, 17), np.uint8)
    for fi in range(1, num_frames):
        lc = luma[fi]
        dl = lc - luma[fi - 1]
        hp = np.minimum(
            np.clip(lc - cv2.blur(lc, (13, 13)), 0.0, 14.0),
            np.clip(dl - cv2.blur(dl, (13, 13)), 0.0, 14.0),
        )
        hp[hp < 2.5] = 0.0
        bad = (red[fi - 1] > 110.0) | (red[fi] > 165.0) | ((blue[fi - 1] - red[fi - 1]) < 25.0)
        bad = cv2.dilate(bad.astype(np.uint8), k_full) > 0
        hp[bad] = 0.0
        hp_full[fi] = cv2.GaussianBlur(hp, (0, 0), 1.5)

    return hp4, hp_full


def track_flank_ridge(
    hp_full: np.ndarray,
    pts: list[tuple[float, float, float, float, float]],
    mode: str,
    f_px: float,
    phi_deg: float,
    dt_add: float,
    cx: float,
    cy: float,
    flank_px: float = 10.0,
    max_age: float = 10.0,
    v_img_mps: tuple[float, float] = (0.0, 0.0),
) -> float:
    num_frames, height, width = hp_full.shape
    sub = pts[::2]
    ze_rad = np.deg2rad([p[2] for p in sub])
    r = proj_radius(mode, f_px, ze_rad)
    ang = np.deg2rad([p[1] for p in sub]) + np.deg2rad(phi_deg)
    xs = cx + r * np.sin(ang)
    ys = cy - r * np.cos(ang)
    ts = np.array([p[0] for p in sub], dtype=np.float64)
    alt_ft = float(np.median([p[3] for p in sub]))

    tv = ts + dt_add
    fi = np.ceil(tv / 30.0).astype(np.int32)
    age = fi * 30.0 - tv

    if v_img_mps[0] != 0.0 or v_img_mps[1] != 0.0:
        px_per_m = f_px / max(alt_ft * 0.3048, 3000.0)
        xs = xs + v_img_mps[0] * px_per_m * age
        ys = ys + v_img_mps[1] * px_per_m * age

    dx = np.gradient(xs)
    dy = np.gradient(ys)
    norm = np.hypot(dx, dy) + 1e-6
    nx = -dy / norm
    ny = dx / norm

    ok = (
        (fi >= 1)
        & (fi < num_frames)
        & (age >= 0.5)
        & (age <= max_age)
        & (xs >= 18.0)
        & (xs < width - 18.0)
        & (ys >= 18.0)
        & (ys < height - 18.0)
    )
    if not ok.any():
        return 0.0
    fv = fi[ok]
    x0 = np.round(xs[ok]).astype(np.int32)
    y0 = np.round(ys[ok]).astype(np.int32)
    xl = np.round(xs[ok] - flank_px * nx[ok]).astype(np.int32)
    yl = np.round(ys[ok] - flank_px * ny[ok]).astype(np.int32)
    xr = np.round(xs[ok] + flank_px * nx[ok]).astype(np.int32)
    yr = np.round(ys[ok] + flank_px * ny[ok]).astype(np.int32)
    center = hp_full[fv, y0, x0]
    flank = 0.5 * (hp_full[fv, yl, xl] + hp_full[fv, yr, xr])
    return float(np.clip(center - flank, 0.0, None).sum())


def choose_bimodal_threshold(scores: list[float], floor: float = 0.4) -> float:
    vals = sorted(max(s, 0.05) for s in scores)
    best_ratio = -1.0
    best_thr = 1.0
    for i in range(len(vals) - 1):
        lo, hi = vals[i], vals[i + 1]
        if lo < floor:
            continue
        ratio = hi / lo
        if ratio > best_ratio:
            best_ratio = ratio
            best_thr = float(np.sqrt(lo * hi))
    return best_thr


def estimate_jet_stream_wind(
    luma: np.ndarray,
    red: np.ndarray,
    blue: np.ndarray,
    matched_tracks: list[tuple[np.ndarray, np.ndarray, np.ndarray, float]],
    f_px: float,
    phi_deg: float,
) -> tuple[tuple[float, float], float, float]:
    num_frames, height, width = luma.shape
    off_w = np.arange(-85, 86, 1, dtype=np.float64)
    A_w: list[list[float]] = []
    b_w: list[float] = []

    for ts, xs_all, ys_all, alt_ft in matched_tracks:
        alt_m = alt_ft * 0.3048
        best = (-1.0, 0, None, None)
        for fi in range(max(1, int(ts[0] // 30)), min(num_frames - 4, int(ts[-1] // 30) + 1)):
            tf = fi * 30.0
            m = (ts >= tf - 18.0) & (ts <= tf - 0.5)
            if int(m.sum()) < 5:
                continue
            xy = np.stack([xs_all[m], ys_all[m]], axis=1)
            diffs = np.diff(xy, axis=0)
            cum = np.concatenate([[0.0], np.cumsum(np.hypot(diffs[:, 0], diffs[:, 1]))])
            if cum[-1] < 35.0:
                continue
            sg = np.linspace(0.1 * cum[-1], 0.9 * cum[-1], 28)
            pts_s = np.stack([np.interp(sg, cum, xy[:, 0]), np.interp(sg, cum, xy[:, 1])], axis=1)
            ok = (pts_s[:, 0] >= 65) & (pts_s[:, 0] < width - 65) & (pts_s[:, 1] >= 65) & (pts_s[:, 1] < height - 65)
            if int(ok.sum()) < 14:
                continue
            pts_s = pts_s[ok]
            gx = np.round(pts_s[:, 0]).astype(int)
            gy = np.round(pts_s[:, 1]).astype(int)
            if float(np.median(red[fi - 1, gy, gx])) > 98.0 or float(np.median(blue[fi - 1, gy, gx] - red[fi - 1, gy, gx])) < 30.0:
                continue
            tang = np.gradient(pts_s, axis=0)
            ut = tang / (np.linalg.norm(tang, axis=1, keepdims=True) + 1e-6)
            un = np.stack([-ut[:, 1], ut[:, 0]], axis=1)
            xs = np.clip(np.round(pts_s[:, 0:1] + un[:, 0:1] * off_w[None, 65:106]).astype(int), 0, width - 1)
            ys = np.clip(np.round(pts_s[:, 1:2] + un[:, 1:2] * off_w[None, 65:106]).astype(int), 0, height - 1)
            prof = np.median(luma[fi, ys, xs] - luma[fi - 1, ys, xs], axis=0)
            sc = float(prof.max() - np.median(prof))
            if sc > best[0]:
                best = (sc, fi, pts_s, un)

        sc, fi, pts_s, un = best
        if pts_s is None or fi + 2 >= num_frames:
            continue
        un_m = un.mean(axis=0)
        un_m = un_m / (np.linalg.norm(un_m) + 1e-9)
        peaks: list[tuple[float, float, int]] = []
        for k in range(3):
            xs = np.clip(np.round(pts_s[:, 0:1] + un[:, 0:1] * off_w[None, :]).astype(int), 0, width - 1)
            ys = np.clip(np.round(pts_s[:, 1:2] + un[:, 1:2] * off_w[None, :]).astype(int), 0, height - 1)
            diff = luma[fi + k, ys, xs] - luma[fi - 1, ys, xs]
            prof = np.median(diff, axis=0)
            bg = float(np.percentile(prof, 30))
            if k == 0:
                lo, hi = 65, 106
            else:
                lo, hi = max(0, peaks[-1][2] - 35), min(len(off_w), peaks[-1][2] + 36)
            idx = lo + int(np.argmax(prof[lo:hi]))
            peaks.append((float(off_w[idx]), float(prof[idx] - bg), idx))

        if peaks[0][1] > 10.0 and peaks[1][1] > 8.0 and peaks[2][1] > 6.5:
            step1 = peaks[1][0] - peaks[0][0]
            step2 = peaks[2][0] - peaks[1][0]
            if abs(step2 - step1) <= 5.0:
                rate = 0.5 * (peaks[2][0] - peaks[0][0])
                vn_mps = rate * (alt_m / f_px) / 30.0
                A_w.append([float(un_m[0]), float(un_m[1])])
                b_w.append(float(vn_mps))

    A_arr = np.array(A_w, dtype=np.float64)
    b_arr = np.array(b_w, dtype=np.float64)
    v_img, _, _, _ = np.linalg.lstsq(A_arr, b_arr, rcond=None)
    for _ in range(5):
        resid = np.abs(A_arr @ v_img - b_arr)
        w = 1.0 / np.maximum(resid, 2.0)
        v_img, _, _, _ = np.linalg.lstsq(A_arr * w[:, None], b_arr * w, rcond=None)

    spd = float(np.hypot(v_img[0], v_img[1]))
    toward_img_deg = math.degrees(math.atan2(float(v_img[0]), -float(v_img[1]))) % 360.0
    wind_from_radar = (toward_img_deg - phi_deg + 180.0) % 360.0
    return (float(v_img[0]), float(v_img[1])), round(spd, 2), round(wind_from_radar, 2)


def main() -> None:
    frames = load_video_frames(VIDEO_PATH)
    red = frames[..., 0].astype(np.float32)
    green = frames[..., 1].astype(np.float32)
    blue = frames[..., 2].astype(np.float32)
    luma = 0.299 * red + 0.587 * green + 0.114 * blue
    num_frames, height, width = luma.shape

    anch_tracks = load_anchored_tracks(ANCHORED_CSV)
    unanch_tracks = load_modeA_tracks(UNANCHORED_CSV)

    hp4, hp_full = build_ridge_volumes(luma, red, blue)
    h4, w4 = hp4.shape[1], hp4.shape[2]

    # Collect high-altitude sparse anchored observations for wide-range blind 6-DOF calibration
    s_t, s_az, s_ze = [], [], []
    hi_fids = []
    for fid, pts in sorted(anch_tracks.items()):
        if float(np.median([p[3] for p in pts])) < 28000.0:
            continue
        hi_fids.append(fid)
        for p in pts[::4]:
            s_t.append(p[0])
            s_az.append(math.radians(p[1]))
            s_ze.append(math.radians(p[2]))
    arr_t = np.array(s_t, dtype=np.float64)
    arr_az = np.array(s_az, dtype=np.float64)
    arr_ze = np.array(s_ze, dtype=np.float64)

    t_min_r, t_max_r = float(arr_t.min()), float(arr_t.max())
    dt_lo = max(-1800.0, -t_min_r - 300.0)
    dt_hi = min(1800.0, 7200.0 - t_max_r + 300.0)
    dt_grid = np.arange(math.floor(dt_lo / 15.0) * 15.0, dt_hi + 1.0, 15.0)
    phi_grid = np.arange(0.0, 360.0, 3.0)
    f_grid = np.array([100.0, 115.0, 130.0, 140.0, 155.0, 175.0, 195.0, 215.0], dtype=np.float64)
    cxcy_grid = [(width / 2.0 + dx, height / 2.0 + dy) for dx in (-40.0, 0.0, 40.0) for dy in (-40.0, 0.0, 40.0)]

    mode_best: dict[str, tuple[float, tuple[float, float, float, float, float]]] = {}
    for mode in ("rectilinear", "equidistant", "equisolid", "stereographic"):
        best_coarse = -1.0
        best_cfg = (140.0, 0.0, 0.0, width / 2.0, height / 2.0)
        for f_val in f_grid:
            r4 = proj_radius(mode, float(f_val), arr_ze) * 0.25
            ok_r = r4 < (w4 * 0.55)
            if int(ok_r.sum()) < 150:
                continue
            rv, azv, tv = r4[ok_r], arr_az[ok_r], arr_t[ok_r]
            for dt in dt_grid:
                fi = np.ceil((tv + float(dt)) / 30.0).astype(np.int32)
                ok_t = (fi >= 1) & (fi < num_frames)
                if int(ok_t.sum()) < 150:
                    continue
                fi_t, r_t, az_t = fi[ok_t], rv[ok_t], azv[ok_t]
                ang = az_t[None, :] + np.deg2rad(phi_grid)[:, None]
                dx_p = r_t[None, :] * np.sin(ang)
                dy_p = -r_t[None, :] * np.cos(ang)
                for cx_c, cy_c in cxcy_grid:
                    xs = np.round(cx_c * 0.25 + dx_p).astype(np.int32)
                    ys = np.round(cy_c * 0.25 + dy_p).astype(np.int32)
                    ok_xy = (xs >= 3) & (xs < w4 - 3) & (ys >= 3) & (ys < h4 - 3)
                    n_val = ok_xy.sum(axis=1)
                    valid_phi = n_val >= 150
                    if not valid_phi.any():
                        continue
                    xs_c = np.clip(xs, 0, w4 - 1)
                    ys_c = np.clip(ys, 0, h4 - 1)
                    means = np.where(
                        valid_phi,
                        (hp4[fi_t[None, :], ys_c, xs_c] * ok_xy).sum(axis=1) / np.maximum(n_val, 1),
                        -1.0,
                    )
                    k = int(np.argmax(means))
                    sc = float(means[k])
                    if sc > best_coarse:
                        best_coarse = sc
                        best_cfg = (float(f_val), float(phi_grid[k]), float(dt), float(cx_c), float(cy_c))

        f_c, phi_c, dt_c, cx_c, cy_c = best_cfg
        ridge_sum = sum(
            track_flank_ridge(hp_full, anch_tracks[fid], mode, f_c, phi_c, dt_c, cx_c, cy_c, max_age=10.0)
            for fid in hi_fids
        )
        mode_best[mode] = (ridge_sum, best_cfg)

    best_mode = max(mode_best, key=lambda m: mode_best[m][0])
    _, (f0, phi0, dt0, cx0, cy0) = mode_best[best_mode]

    # Pass-1 5D refinement on fresh wakes
    def eval_fresh(p: np.ndarray) -> float:
        vals = [
            track_flank_ridge(hp_full, anch_tracks[fid], best_mode, float(p[0]), float(p[1]), float(p[2]), float(p[3]), float(p[4]), max_age=10.0)
            for fid in hi_fids
        ]
        vals.sort(reverse=True)
        return -float(sum(vals[:12]))

    p_init1 = np.array([f0, phi0, dt0, cx0, cy0], dtype=np.float64)
    steps1 = np.array([4.0, 2.0, 4.0, 10.0, 10.0], dtype=np.float64)
    simp1 = np.vstack([p_init1] + [p_init1 + np.eye(5)[i] * steps1[i] for i in range(5)])
    opt1 = minimize(
        eval_fresh,
        p_init1,
        method="Nelder-Mead",
        options={"initial_simplex": simp1, "xatol": 0.05, "fatol": 1e-2, "maxiter": 350},
    )
    f_hat, phi_hat, dt_hat, cx_hat, cy_hat = float(opt1.x[0]), float(opt1.x[1]) % 360.0, float(opt1.x[2]), float(opt1.x[3]), float(opt1.x[4])

    # Pass-1 jet-stream wind vector: robust 2D (vx, vy) search maximizing wind-advected ridge on sparse high-alt anchors
    def init_wind_grid(f_c: float, phi_c: float, dt_c: float, cx_c: float, cy_c: float) -> tuple[float, float]:
        best_sc, best_v = -1.0, (0.0, 0.0)
        for vx in np.arange(-80.0, 81.0, 16.0):
            for vy in np.arange(-80.0, 81.0, 16.0):
                vals = sorted(
                    (track_flank_ridge(hp_full, anch_tracks[fid], best_mode, f_c, phi_c, dt_c, cx_c, cy_c, max_age=28.0, v_img_mps=(float(vx), float(vy))) for fid in hi_fids),
                    reverse=True,
                )
                sc = float(sum(vals[:12]))
                if sc > best_sc:
                    best_sc, best_v = sc, (float(vx), float(vy))
        vx0, vy0 = best_v
        for vx in np.arange(vx0 - 12.0, vx0 + 12.5, 4.0):
            for vy in np.arange(vy0 - 12.0, vy0 + 12.5, 4.0):
                vals = sorted(
                    (track_flank_ridge(hp_full, anch_tracks[fid], best_mode, f_c, phi_c, dt_c, cx_c, cy_c, max_age=28.0, v_img_mps=(float(vx), float(vy))) for fid in hi_fids),
                    reverse=True,
                )
                sc = float(sum(vals[:12]))
                if sc > best_sc:
                    best_sc, best_v = sc, (float(vx), float(vy))
        return best_v

    v_img_mps = init_wind_grid(f_hat, phi_hat, dt_hat, cx_hat, cy_hat)

    # Pass-2 wind-advected 5D refinement
    def eval_adv(p: np.ndarray) -> float:
        vals = [
            track_flank_ridge(
                hp_full, anch_tracks[fid], best_mode,
                float(p[0]), float(p[1]), float(p[2]), float(p[3]), float(p[4]),
                max_age=28.0, v_img_mps=v_img_mps,
            )
            for fid in hi_fids
        ]
        vals.sort(reverse=True)
        return -float(sum(vals[:12]))

    p_init2 = np.array([f_hat, phi_hat, dt_hat, cx_hat, cy_hat], dtype=np.float64)
    steps2 = np.array([2.5, 1.0, 2.5, 6.0, 6.0], dtype=np.float64)
    simp2 = np.vstack([p_init2] + [p_init2 + np.eye(5)[i] * steps2[i] for i in range(5)])
    opt2 = minimize(
        eval_adv,
        p_init2,
        method="Nelder-Mead",
        options={"initial_simplex": simp2, "xatol": 0.03, "fatol": 1e-2, "maxiter": 350},
    )
    f_final = float(opt2.x[0])
    phi_final = float(opt2.x[1]) % 360.0
    dt_final = float(opt2.x[2])
    cx_final = float(opt2.x[3])
    cy_final = float(opt2.x[4])

    # Score all 20 anchored flights
    anch_med_alt = {fid: float(np.median([p[3] for p in pts])) for fid, pts in anch_tracks.items()}
    anch_scores: dict[str, float] = {}
    anch_peaks: dict[str, int] = {}
    for fid in sorted(anch_tracks):
        ts, xs, ys, alt_ft = project_anchored(anch_tracks[fid], best_mode, f_final, phi_final, dt_final, cx_final, cy_final)
        sc, pk = score_wind_advected_track(luma, red, blue, ts, xs, ys, alt_ft, f_final, v_img_mps=v_img_mps)
        anch_scores[fid] = sc
        anch_peaks[fid] = pk

    hi_scores = [sc for fid, sc in anch_scores.items() if anch_med_alt[fid] >= 25000.0]
    thr = choose_bimodal_threshold(hi_scores, floor=0.25)
    anch_forming = sorted(fid for fid, sc in anch_scores.items() if anch_med_alt[fid] >= 25000.0 and sc >= thr)
    anch_non_forming_hi = sorted(fid for fid, sc in anch_scores.items() if anch_med_alt[fid] >= 30000.0 and sc < thr)
    mean_alt = float(np.mean([anch_med_alt[fid] for fid in anch_forming]))

    # Mask confirmed anchored contrails before global 37-track Mode-A bipartite inversion
    def mask_wake(vol: np.ndarray, ts: np.ndarray, xs: np.ndarray, ys: np.ndarray, alt_ft: float) -> None:
        pm = f_final / max(alt_ft * 0.3048, 3000.0)
        fi_arr = np.ceil(ts / 30.0).astype(np.int32)
        age = fi_arr * 30.0 - ts
        ax = xs + v_img_mps[0] * pm * age
        ay = ys + v_img_mps[1] * pm * age
        for fi_u in np.unique(fi_arr):
            if not (1 <= fi_u < num_frames):
                continue
            m = (fi_arr == fi_u) & (age >= 0.0) & (age <= 30.0)
            if int(m.sum()) < 2:
                continue
            poly = np.stack([ax[m], ay[m]], axis=1).astype(np.int32)
            cv2.polylines(vol[fi_u], [poly], False, 0.0, thickness=24)

    hp_resid = hp_full.copy()
    for fid in anch_forming:
        ts, xs, ys, alt_ft = project_anchored(anch_tracks[fid], best_mode, f_final, phi_final, dt_final, cx_final, cy_final)
        mask_wake(hp_resid, ts, xs, ys, alt_ft)

    # Solve globally exclusive 1-to-1 Hungarian assignment (Pass 1 -> EM calibration refinement -> Pass 2!)
    def run_hungarian_pass(f_cur: float, phi_cur: float, cx_cur: float, cy_cur: float, v_cur: tuple[float, float], vol: np.ndarray, floor: float) -> tuple[dict[str, tuple[float, float, float]], dict[str, float]]:
        def _curve(pts: list[tuple[float, float, float, float]]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            sub = pts[::2]
            ts = np.array([p[0] for p in sub], dtype=np.float64)
            az = np.deg2rad([p[1] for p in sub])
            hm = np.array([p[2] for p in sub], dtype=np.float64)
            dur = pts[-1][0]
            t_grid = np.arange(0.0, max(1.0, 7170.0 - dur + 30.0), 10.0)
            alt_grid = np.arange(29000.0, 42001.0, 1000.0)
            best_sc = np.zeros(len(t_grid), dtype=np.float64)
            best_alt = np.full(len(t_grid), 36000.0, dtype=np.float64)
            vx, vy = v_cur
            for alt_ft in alt_grid:
                alt_m = alt_ft * 0.3048
                ze = np.arctan(hm / alt_m)
                r = proj_radius(best_mode, f_cur, ze)
                ang = az + math.radians(phi_cur)
                xb, yb = cx_cur + r * np.sin(ang), cy_cur - r * np.cos(ang)
                dx, dy = np.gradient(xb), np.gradient(yb)
                nm = np.hypot(dx, dy) + 1e-6
                nx, ny = -dy / nm, dx / nm
                pm = f_cur / alt_m
                for i, t0 in enumerate(t_grid):
                    tv = ts + float(t0)
                    fi = np.ceil(tv / 30.0).astype(np.int32)
                    age = fi * 30.0 - tv
                    xs = xb + vx * pm * age
                    ys = yb + vy * pm * age
                    ok = (
                        (fi >= 1) & (fi < num_frames) & (age >= 0.5) & (age <= 28.0)
                        & (xs >= 18.0) & (xs < width - 18.0) & (ys >= 18.0) & (ys < height - 18.0)
                    )
                    if int(ok.sum()) < 20:
                        continue
                    fv = fi[ok]
                    x0, y0 = np.round(xs[ok]).astype(np.int32), np.round(ys[ok]).astype(np.int32)
                    xl, yl = np.round(xs[ok] - 10.0 * nx[ok]).astype(np.int32), np.round(ys[ok] - 10.0 * ny[ok]).astype(np.int32)
                    xr, yr = np.round(xs[ok] + 10.0 * nx[ok]).astype(np.int32), np.round(ys[ok] + 10.0 * ny[ok]).astype(np.int32)
                    diff = np.clip(vol[fv, y0, x0] - 0.5 * (vol[fv, yl, xl] + vol[fv, yr, xr]), 0.0, None)
                    sc = float(diff.mean())
                    if sc > best_sc[i]:
                        best_sc[i] = sc
                        best_alt[i] = float(alt_ft)
            return t_grid, best_sc, best_alt

        def _fine(pts: list[tuple[float, float, float, float]], t_center: float, alt_center: float) -> tuple[float, float, float]:
            sub = pts[::2]
            ts = np.array([p[0] for p in sub], dtype=np.float64)
            az = np.deg2rad([p[1] for p in sub])
            hm = np.array([p[2] for p in sub], dtype=np.float64)
            vx, vy = v_cur
            t_fine = np.arange(max(0.0, t_center - 35.0), min(7170.0, t_center + 36.0), 2.0)
            best = (-1.0, t_center, alt_center)
            for alt_ft in np.arange(max(28000.0, alt_center - 3000.0), min(43000.0, alt_center + 3001.0), 500.0):
                alt_m = alt_ft * 0.3048
                ze = np.arctan(hm / alt_m)
                r = proj_radius(best_mode, f_cur, ze)
                ang = az + math.radians(phi_cur)
                xb, yb = cx_cur + r * np.sin(ang), cy_cur - r * np.cos(ang)
                dx, dy = np.gradient(xb), np.gradient(yb)
                nm = np.hypot(dx, dy) + 1e-6
                nx, ny = -dy / nm, dx / nm
                pm = f_cur / alt_m
                for t0 in t_fine:
                    tv = ts + float(t0)
                    fi = np.ceil(tv / 30.0).astype(np.int32)
                    age = fi * 30.0 - tv
                    xs = xb + vx * pm * age
                    ys = yb + vy * pm * age
                    ok = (
                        (fi >= 1) & (fi < num_frames) & (age >= 0.5) & (age <= 28.0)
                        & (xs >= 18.0) & (xs < width - 18.0) & (ys >= 18.0) & (ys < height - 18.0)
                    )
                    if int(ok.sum()) < 20:
                        continue
                    fv = fi[ok]
                    x0, y0 = np.round(xs[ok]).astype(np.int32), np.round(ys[ok]).astype(np.int32)
                    xl, yl = np.round(xs[ok] - 10.0 * nx[ok]).astype(np.int32), np.round(ys[ok] - 10.0 * ny[ok]).astype(np.int32)
                    xr, yr = np.round(xs[ok] + 10.0 * nx[ok]).astype(np.int32), np.round(ys[ok] + 10.0 * ny[ok]).astype(np.int32)
                    diff = np.clip(vol[fv, y0, x0] - 0.5 * (vol[fv, yl, xl] + vol[fv, yr, xr]), 0.0, None)
                    hit_frac = float((diff > 0.6).mean())
                    comb = float(diff.mean()) * (0.5 + 0.5 * hit_frac)
                    if comb > best[0]:
                        best = (comb, float(t0), float(alt_ft))
            return best

        def _mid(pts: list[tuple[float, float, float, float]], t0: float, alt_ft: float) -> tuple[float, float, float, float]:
            mid = pts[len(pts) // 2]
            t_mid = mid[0] + t0
            ze = math.atan(mid[2] / (alt_ft * 0.3048))
            r = float(proj_radius(best_mode, f_cur, np.array([ze]))[0])
            ang = math.radians(mid[1]) + math.radians(phi_cur)
            xm, ym = cx_cur + r * math.sin(ang), cy_cur - r * math.cos(ang)
            p0, p1 = pts[0], pts[-1]
            z0 = math.atan(p0[2] / (alt_ft * 0.3048))
            z1 = math.atan(p1[2] / (alt_ft * 0.3048))
            r0 = float(proj_radius(best_mode, f_cur, np.array([z0]))[0])
            r1 = float(proj_radius(best_mode, f_cur, np.array([z1]))[0])
            a0, a1 = math.radians(p0[1]) + math.radians(phi_cur), math.radians(p1[1]) + math.radians(phi_cur)
            hdg = math.degrees(math.atan2((-r1 * math.cos(a1)) - (-r0 * math.cos(a0)), (r1 * math.sin(a1)) - (r0 * math.sin(a0))))
            return t_mid, xm, ym, hdg

        raw_ev = []
        for tid in tids:
            tg, scs, alts = _curve(unanch_tracks[tid])
            used_t: list[float] = []
            for k in np.argsort(-scs):
                if float(scs[k]) < 0.65:
                    break
                t0 = float(tg[k])
                if all(abs(t0 - ut) >= 40.0 for ut in used_t):
                    used_t.append(t0)
                    tm, xm, ym, hdg = _mid(unanch_tracks[tid], t0, float(alts[k]))
                    raw_ev.append((float(scs[k]), tid, t0, float(alts[k]), tm, xm, ym, hdg))

        raw_ev.sort(reverse=True)
        cls: list[dict] = []
        for ev in raw_ev:
            sc, tid, t0, alt, tm, xm, ym, hdg = ev
            placed = False
            for cl in cls:
                dh = abs((hdg - cl["hdg"] + 180.0) % 360.0 - 180.0)
                if abs(tm - cl["tm"]) < 28.0 and math.hypot(xm - cl["xm"], ym - cl["ym"]) < 35.0 and dh < 10.0:
                    cl["members"].append(ev)
                    placed = True
                    break
            if not placed:
                cls.append({"tm": tm, "xm": xm, "ym": ym, "hdg": hdg, "t0": t0, "alt": alt, "members": [ev]})

        nt, nc = len(tids), len(cls)
        wm = np.zeros((nt, nc), dtype=np.float64)
        fmeta: dict[tuple[int, int], tuple[float, float, float]] = {}
        for i, tid in enumerate(tids):
            pts = unanch_tracks[tid]
            dur_mid = pts[len(pts) // 2][0]
            _, _, _, thdg = _mid(pts, 0.0, 36000.0)
            for j, cl in enumerate(cls):
                dh = abs((thdg - cl["hdg"] + 180.0) % 360.0 - 180.0)
                if dh > 25.0:
                    continue
                t0_est = max(0.0, cl["tm"] - dur_mid)
                _, xm2, ym2, _ = _mid(pts, t0_est, cl["alt"])
                if math.hypot(xm2 - cl["xm"], ym2 - cl["ym"]) > 130.0:
                    continue
                comb, t0_f, alt_f = _fine(pts, t0_est, cl["alt"])
                if comb > 0.0:
                    wm[i, j] = comb
                    fmeta[(i, j)] = (comb, t0_f, alt_f)

        aug = np.hstack([wm, np.full((nt, nt), floor, dtype=np.float64)])
        r_ind, c_ind = linear_sum_assignment(-aug)
        assigned: dict[str, tuple[float, float, float]] = {}
        max_w: dict[str, float] = {tids[i]: float(wm[i].max()) if nc > 0 else 0.0 for i in range(nt)}
        for i, j in zip(r_ind, c_ind):
            if j < nc and (i, j) in fmeta and wm[i, j] > floor:
                assigned[tids[i]] = fmeta[(i, j)]
        return assigned, max_w

    tids = sorted(unanch_tracks.keys())
    pass1_assigned, _ = run_hungarian_pass(f_final, phi_final, cx_final, cy_final, v_img_mps, hp_resid, floor=0.65)

    # Pass-3 EM Self-Calibration: refine wind across ALL 34 anchored + high-conf Mode-A contrails,
    # then refine 5D camera-and-clock on the 13 confirmed anchored POS tracks (true zenith_deg — zero scale drift!)
    em_wind_tracks = [
        project_anchored(anch_tracks[fid], best_mode, f_final, phi_final, dt_final, cx_final, cy_final)
        for fid in anch_forming
    ]
    for tid, (comb, t0_u, alt_u) in sorted(pass1_assigned.items()):
        if comb >= 1.0:
            pts = unanch_tracks[tid]
            ts_u = np.array([p[0] + t0_u for p in pts], dtype=np.float64)
            ze_u = np.arctan(np.array([p[2] for p in pts], dtype=np.float64) / (alt_u * 0.3048))
            r_u = proj_radius(best_mode, f_final, ze_u)
            ang_u = np.deg2rad([p[1] for p in pts]) + math.radians(phi_final)
            em_wind_tracks.append((ts_u, cx_final + r_u * np.sin(ang_u), cy_final - r_u * np.cos(ang_u), alt_u))

    v_img_mps, wind_spd, wind_from_az = estimate_jet_stream_wind(luma, red, blue, em_wind_tracks, f_final, phi_final)

    def eval_em(p: np.ndarray) -> float:
        return -sum(
            track_flank_ridge(
                hp_full, anch_tracks[fid], best_mode,
                float(p[0]), float(p[1]), float(p[2]), float(p[3]), float(p[4]),
                max_age=28.0, v_img_mps=v_img_mps,
            )
            for fid in anch_forming
        )

    p_init3 = np.array([f_final, phi_final, dt_final, cx_final, cy_final], dtype=np.float64)
    steps3 = np.array([2.5, 0.8, 2.0, 4.0, 4.0], dtype=np.float64)
    simp3 = np.vstack([p_init3] + [p_init3 + np.eye(5)[i] * steps3[i] for i in range(5)])
    opt3 = minimize(
        eval_em,
        p_init3,
        method="Nelder-Mead",
        options={"initial_simplex": simp3, "xatol": 0.02, "fatol": 1e-2, "maxiter": 300},
    )
    f_final = float(opt3.x[0])
    phi_final = float(opt3.x[1]) % 360.0
    dt_final = float(opt3.x[2])
    cx_final = float(opt3.x[3])
    cy_final = float(opt3.x[4])

    # Re-mask anchored wakes with EM-refined geometry and run final Hungarian pass!
    hp_resid2 = hp_full.copy()
    for fid in anch_forming:
        ts, xs, ys, alt_ft = project_anchored(anch_tracks[fid], best_mode, f_final, phi_final, dt_final, cx_final, cy_final)
        mask_wake(hp_resid2, ts, xs, ys, alt_ft)
    final_assigned, _ = run_hungarian_pass(f_final, phi_final, cx_final, cy_final, v_img_mps, hp_resid2, floor=0.65)

    unanch_entry: dict[str, float | None] = {}
    unanch_alt: dict[str, float | None] = {}
    matched_for_wind = [
        project_anchored(anch_tracks[fid], best_mode, f_final, phi_final, dt_final, cx_final, cy_final)
        for fid in anch_forming
    ]
    for tid in tids:
        if tid in final_assigned:
            _, t0_f, alt_f = final_assigned[tid]
            unanch_entry[tid] = round(t0_f, 1)
            unanch_alt[tid] = round(alt_f, 1)
            pts = unanch_tracks[tid]
            ts_u = np.array([p[0] + t0_f for p in pts], dtype=np.float64)
            ze_u = np.arctan(np.array([p[2] for p in pts], dtype=np.float64) / (alt_f * 0.3048))
            r_u = proj_radius(best_mode, f_final, ze_u)
            ang_u = np.deg2rad([p[1] for p in pts]) + math.radians(phi_final)
            matched_for_wind.append((ts_u, cx_final + r_u * np.sin(ang_u), cy_final - r_u * np.cos(ang_u), alt_f))
        else:
            unanch_entry[tid] = None
            unanch_alt[tid] = None

    # Final jet-stream wind estimation across ALL confirmed anchored + Mode-A contrails!
    _, wind_spd, wind_from_az = estimate_jet_stream_wind(luma, red, blue, matched_for_wind, f_final, phi_final)

    result = {
        "camera_projection_model": best_mode,
        "camera_focal_length_px": round(f_final, 2),
        "camera_azimuth_offset_deg": round(phi_final, 2),
        "camera_principal_point_xy": [round(cx_final, 2), round(cy_final, 2)],
        "clock_offset_sec": round(dt_final, 1),
        "anchored_contrail_forming_flights": anch_forming,
        "anchored_non_forming_high_altitude_flights": anch_non_forming_hi,
        "anchored_contrail_peak_frames": {fid: int(anch_peaks[fid]) for fid in anch_forming},
        "anchored_contrail_forming_mean_altitude_ft": round(mean_alt, 1),
        "unanchored_entry_time_sec": unanch_entry,
        "unanchored_inferred_altitude_ft": unanch_alt,
        "jet_stream_wind_speed_mps": wind_spd,
        "jet_stream_wind_from_radar_azimuth_deg": wind_from_az,
    }
    OUT_PATH.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    n_pos_u = sum(v is not None for v in unanch_entry.values())
    print(
        f"Wrote {OUT_PATH}: mode={best_mode}, f={f_final:.2f}, phi={phi_final:.2f}, "
        f"pp=({cx_final:.1f},{cy_final:.1f}), dt={dt_final:.1f}, anch_pos={len(anch_forming)}, "
        f"modeA_pos={n_pos_u}/{len(unanch_entry)}, wind={wind_spd}m/s from {wind_from_az}deg"
    )


if __name__ == "__main__":
    main()
PY
