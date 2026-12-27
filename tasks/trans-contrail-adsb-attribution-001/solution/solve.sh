#!/usr/bin/env bash
set -euo pipefail

python3 - <<'PY'
"""Reference solver for trans-contrail-adsb-attribution-001 (v6).

Performs blind 4D camera-and-clock self-calibration across candidate zenith-camera
projection models, estimates the ambient upper-level jet-stream wind vector from
multi-frame persistent contrail advection, attributes all anchored flights with
wind-advected fresh-wake ridge detection, and globally localizes unanchored
contrail-forming tracks while rejecting dry decoys (null).
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import cv2
import numpy as np
from scipy.optimize import minimize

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


def load_tracks(path: Path, id_col: str, t_col: str) -> dict[str, list[tuple[float, float, float, float, float]]]:
    tracks: dict[str, list[tuple[float, float, float, float, float]]] = {}
    with path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            tracks.setdefault(row[id_col], []).append((
                float(row[t_col]),
                float(row["radar_azimuth_deg"]),
                float(row["zenith_deg"]),
                float(row["altitude_ft"]),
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


def project_track_arrays(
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
            (pts_s[:, 0] >= 25.0)
            & (pts_s[:, 0] < width - 25.0)
            & (pts_s[:, 1] >= 25.0)
            & (pts_s[:, 1] < 960.0)
            & (~((pts_s[:, 1] > 740.0) & (pts_s[:, 0] > 380.0) & (pts_s[:, 0] < 650.0)))
        )
        if int(ok.sum()) < 8:
            continue
        pts_s = pts_s[ok]
        gx = np.clip(np.round(pts_s[:, 0]).astype(int), 0, width - 1)
        gy = np.clip(np.round(pts_s[:, 1]).astype(int), 0, height - 1)
        clean = (red[fi - 1, gy, gx] < 115.0) & (red[fi, gy, gx] < 170.0)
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


def build_ridge_volumes(luma: np.ndarray, red: np.ndarray, blue: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    num_frames, height, width = luma.shape
    h4, w4 = height // 4, width // 4

    luma4 = np.stack([cv2.resize(luma[i], (w4, h4), interpolation=cv2.INTER_AREA) for i in range(num_frames)])
    red4 = np.stack([cv2.resize(red[i], (w4, h4), interpolation=cv2.INTER_AREA) for i in range(num_frames)])
    blue4 = np.stack([cv2.resize(blue[i], (w4, h4), interpolation=cv2.INTER_AREA) for i in range(num_frames)])

    yy4, xx4 = np.mgrid[0:h4, 0:w4]
    sky_roi4 = (np.hypot(xx4 - w4 / 2.0, yy4 - h4 / 2.0) < 0.88 * (w4 / 2.0)) & (~((yy4 > int(0.72 * h4)) & (xx4 > int(0.37 * w4)) & (xx4 < int(0.64 * w4))))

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
        bad = (~sky_roi4) | (red4[fi - 1] > 115.0) | (red4[fi] > 155.0) | ((blue4[fi - 1] - red4[fi - 1]) < 20.0)
        bad = cv2.dilate(bad.astype(np.uint8), k4) > 0
        val[bad] = 0.0
        hp4[fi] = cv2.GaussianBlur(val, (0, 0), 1.0)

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
        bad[740:, 380:650] = True
        bad = cv2.dilate(bad.astype(np.uint8), k_full) > 0
        hp[bad] = 0.0
        hp_full[fi] = cv2.GaussianBlur(hp, (0, 0), 1.5)

    return hp4, sky_roi4, hp_full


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


def choose_bimodal_threshold(scores: list[float]) -> float:
    vals = sorted(max(s, 0.1) for s in scores)
    best_ratio = -1.0
    best_thr = 4.0
    for i in range(len(vals) - 1):
        lo, hi = vals[i], vals[i + 1]
        if lo < 1.2:
            continue
        ratio = hi / lo
        if ratio > best_ratio:
            best_ratio = ratio
            best_thr = float(np.sqrt(lo * hi))
    return best_thr


def estimate_jet_stream_wind(
    luma: np.ndarray,
    red: np.ndarray,
    matched_tracks: list[tuple[list[tuple[float, float, float, float, float]], float]],
    mode: str,
    f_px: float,
    phi_deg: float,
    cx: float,
    cy: float,
) -> tuple[tuple[float, float], float, float]:
    """Estimate 2D upper-level horizontal wind vector (v_img_mps, speed_mps, wind_from_radar_deg)."""
    num_frames, height, width = luma.shape
    off_w = np.arange(-85, 86, 1, dtype=np.float64)
    A_w: list[list[float]] = []
    b_w: list[float] = []

    for pts, dt_add in matched_tracks:
        ts, xs_all, ys_all, alt_ft = project_track_arrays(pts, mode, f_px, phi_deg, dt_add, cx, cy)
        alt_m = alt_ft * 0.3048
        # Find best clean fresh-contrail segment across transit frames
        best = (-1.0, 0, None, None)
        for fi in range(max(1, int(ts[0] // 30)), min(num_frames - 4, int(ts[-1] // 30) + 1)):
            tf = fi * 30.0
            # Use freshly emitted tail (last 18s of frame) to locate contrail near track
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
            # Keep away from edges & sun glare
            ok = (pts_s[:, 0] >= 95) & (pts_s[:, 0] < width - 95) & (pts_s[:, 1] >= 95) & (pts_s[:, 1] < 860) & (~((pts_s[:, 1] > 720) & (pts_s[:, 0] > 360) & (pts_s[:, 0] < 660)))
            if int(ok.sum()) < 14:
                continue
            pts_s = pts_s[ok]
            gx = np.round(pts_s[:, 0]).astype(int)
            gy = np.round(pts_s[:, 1]).astype(int)
            if float(np.median(red[fi - 1, gy, gx])) > 100.0:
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
                lo, hi = 65, 106  # [-20, +20] px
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
    # Robust IRLS least squares to suppress any single outlier contrail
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
    cx, cy = width / 2.0, height / 2.0

    anch_tracks = load_tracks(ANCHORED_CSV, "flight_id", "radar_time_sec")
    unanch_tracks = load_tracks(UNANCHORED_CSV, "track_id", "rel_time_sec")

    hp4, sky_roi4, hp_full = build_ridge_volumes(luma, red, blue)
    h4, w4 = hp4.shape[1], hp4.shape[2]

    # Collect high-altitude anchored observations for wide-range blind 4D calibration
    s_t, s_az, s_ze = [], [], []
    hi_fids = []
    for fid, pts in sorted(anch_tracks.items()):
        if float(np.median([p[3] for p in pts])) < 28000.0:
            continue
        hi_fids.append(fid)
        for p in pts[::6]:
            s_t.append(p[0])
            s_az.append(np.deg2rad(p[1]))
            s_ze.append(np.deg2rad(p[2]))
    arr_t = np.array(s_t, dtype=np.float64)
    arr_az = np.array(s_az, dtype=np.float64)
    arr_ze = np.array(s_ze, dtype=np.float64)

    t_min_r, t_max_r = float(arr_t.min()), float(arr_t.max())
    dt_lo = max(-1800.0, -t_min_r - 300.0)
    dt_hi = min(1800.0, 7200.0 - t_max_r + 300.0)
    dt_grid = np.arange(math.floor(dt_lo / 15.0) * 15.0, dt_hi + 1.0, 15.0)
    phi_grid = np.arange(0.0, 360.0, 3.0)
    f_grid = np.linspace(90.0, 230.0, 29)

    mode_best: dict[str, tuple[float, tuple[float, float, float]]] = {}
    for mode in ("rectilinear", "equidistant", "equisolid", "stereographic"):
        best_coarse = -1.0
        best_cfg = (140.0, 0.0, 0.0)
        for f_val in f_grid:
            r4 = proj_radius(mode, float(f_val), arr_ze) * 0.25
            ok_r = r4 < (w4 * 0.46)
            if int(ok_r.sum()) < 300:
                continue
            rv, azv, tv = r4[ok_r], arr_az[ok_r], arr_t[ok_r]
            for dt in dt_grid:
                fi = np.ceil((tv + float(dt)) / 30.0).astype(np.int32)
                ok_t = (fi >= 1) & (fi < num_frames)
                if int(ok_t.sum()) < 300:
                    continue
                fi_t, r_t, az_t = fi[ok_t], rv[ok_t], azv[ok_t]
                ang = az_t[None, :] + np.deg2rad(phi_grid)[:, None]
                xs = np.round(cx * 0.25 + r_t[None, :] * np.sin(ang)).astype(np.int32)
                ys = np.round(cy * 0.25 - r_t[None, :] * np.cos(ang)).astype(np.int32)
                ok_xy = (xs >= 3) & (xs < w4 - 3) & (ys >= 3) & (ys < h4 - 3)
                xs_c = np.clip(xs, 0, w4 - 1)
                ys_c = np.clip(ys, 0, h4 - 1)
                cnt = sky_roi4[ys_c, xs_c] & ok_xy
                n_val = cnt.sum(axis=1)
                valid_phi = n_val >= 300
                if not valid_phi.any():
                    continue
                means = np.where(
                    valid_phi,
                    (hp4[fi_t[None, :], ys_c, xs_c] * cnt).sum(axis=1) / np.maximum(n_val, 1),
                    -1.0,
                )
                k = int(np.argmax(means))
                sc = float(means[k])
                if sc > best_coarse:
                    best_coarse = sc
                    best_cfg = (float(f_val), float(phi_grid[k]), float(dt))

        f_c, phi_c, dt_c = best_cfg
        ridge_sum = sum(
            track_flank_ridge(hp_full, anch_tracks[fid], mode, f_c, phi_c, dt_c, cx, cy, max_age=10.0)
            for fid in hi_fids
        )
        mode_best[mode] = (ridge_sum, best_cfg)

    best_mode = max(mode_best, key=lambda m: mode_best[m][0])
    _, (f0, phi0, dt0) = mode_best[best_mode]

    # Fine 3D refinement of (f, phi0, dt) on very fresh wakes (max_age=8.0s -> minimal wind drift)
    def eval_fresh_topk(f_val: float, phi_deg: float, dt_val: float, k_top: int = 16) -> float:
        vals = [
            track_flank_ridge(hp_full, anch_tracks[fid], best_mode, f_val, phi_deg, dt_val, cx, cy, max_age=8.0)
            for fid in hi_fids
        ]
        vals.sort(reverse=True)
        return float(sum(vals[:k_top]))

    dt1 = float(max(np.arange(dt0 - 24.0, dt0 + 25.0, 2.0), key=lambda d: eval_fresh_topk(f0, phi0, float(d))))
    opt = minimize(
        lambda p: -eval_fresh_topk(float(p[0]), float(p[1]), float(p[2])),
        np.array([f0, phi0, dt1], dtype=np.float64),
        method="Nelder-Mead",
        options={"xatol": 0.04, "fatol": 1e-2, "maxiter": 250},
    )
    f_hat = float(opt.x[0])
    phi_hat = float(opt.x[1]) % 360.0
    dt_hat = float(
        max(
            np.arange(float(opt.x[2]) - 8.0, float(opt.x[2]) + 8.5, 0.5),
            key=lambda d: eval_fresh_topk(f_hat, phi_hat, float(d)),
        )
    )

    # Pass 1: estimate jet-stream wind vector from all high-altitude anchored candidates
    v_img_mps, _, _ = estimate_jet_stream_wind(
        luma, red, [(anch_tracks[fid], dt_hat) for fid in hi_fids], best_mode, f_hat, phi_hat, cx, cy
    )

    # Pass 2: refine (f, phi, dt) using wind-advected fresh wakes (full 28s segments!)
    def eval_adv_topk(f_val: float, phi_deg: float, dt_val: float, k_top: int = 24) -> float:
        vals = [
            track_flank_ridge(hp_full, anch_tracks[fid], best_mode, f_val, phi_deg, dt_val, cx, cy, max_age=28.0, v_img_mps=v_img_mps)
            for fid in hi_fids
        ]
        vals.sort(reverse=True)
        return float(sum(vals[:k_top]))

    opt2 = minimize(
        lambda p: -eval_adv_topk(float(p[0]), float(p[1]), float(p[2])),
        np.array([f_hat, phi_hat, dt_hat], dtype=np.float64),
        method="Nelder-Mead",
        options={"xatol": 0.02, "fatol": 1e-2, "maxiter": 200},
    )
    f_final = float(opt2.x[0])
    phi_final = float(opt2.x[1]) % 360.0
    dt_final = float(opt2.x[2])

    # Score all anchored flights with wind-advected ridge detector
    anch_med_alt = {fid: float(np.median([p[3] for p in pts])) for fid, pts in anch_tracks.items()}
    anch_scores: dict[str, float] = {}
    anch_peaks: dict[str, int] = {}
    for fid in sorted(anch_tracks):
        ts, xs, ys, alt_ft = project_track_arrays(anch_tracks[fid], best_mode, f_final, phi_final, dt_final, cx, cy)
        sc, pk = score_wind_advected_track(luma, red, ts, xs, ys, alt_ft, f_final, v_img_mps=v_img_mps)
        anch_scores[fid] = sc
        anch_peaks[fid] = pk

    thr = choose_bimodal_threshold(list(anch_scores.values()))
    anch_forming = sorted(fid for fid, sc in anch_scores.items() if sc >= thr)
    anch_non_forming_hi = sorted(fid for fid, sc in anch_scores.items() if sc < thr and anch_med_alt[fid] >= 30000.0)

    # Globally match all unanchored tracks across [0, 7170] s with wind-advected wakes & reject dry decoys
    unanch_best_t: dict[str, float] = {}
    unanch_scores: dict[str, float] = {}
    for tid in sorted(unanch_tracks):
        pts = unanch_tracks[tid]
        dur = pts[-1][0]
        t_grid = np.arange(0.0, max(1.0, 7170.0 - dur + 30.0), 5.0)
        best_t0 = float(
            max(
                t_grid,
                key=lambda t0: track_flank_ridge(hp_full, pts, best_mode, f_final, phi_final, float(t0), cx, cy, max_age=28.0, v_img_mps=v_img_mps),
            )
        )
        best_t0 = float(
            max(
                np.arange(max(0.0, best_t0 - 10.0), best_t0 + 10.5, 1.0),
                key=lambda t0: track_flank_ridge(hp_full, pts, best_mode, f_final, phi_final, float(t0), cx, cy, max_age=28.0, v_img_mps=v_img_mps),
            )
        )
        ts, xs, ys, alt_ft = project_track_arrays(pts, best_mode, f_final, phi_final, best_t0, cx, cy)
        sc_u, _ = score_wind_advected_track(luma, red, ts, xs, ys, alt_ft, f_final, v_img_mps=v_img_mps)
        unanch_best_t[tid] = round(best_t0, 1)
        unanch_scores[tid] = sc_u

    unanch_thr = choose_bimodal_threshold(list(unanch_scores.values()))
    unanch_entry: dict[str, float | None] = {
        tid: (unanch_best_t[tid] if unanch_scores[tid] >= unanch_thr else None)
        for tid in sorted(unanch_tracks)
    }
    matched_unanch = [tid for tid, tval in unanch_entry.items() if tval is not None]
    strongest_unanch = max(matched_unanch, key=lambda k: unanch_scores[k])
    mean_alt = float(np.mean([anch_med_alt[fid] for fid in anch_forming]))

    # Final jet-stream wind estimate across ALL confirmed contrails (anchored + unanchored)
    all_matched = [(anch_tracks[fid], dt_final) for fid in anch_forming] + [
        (unanch_tracks[tid], float(unanch_entry[tid])) for tid in matched_unanch
    ]
    _, wind_spd, wind_from_az = estimate_jet_stream_wind(luma, red, all_matched, best_mode, f_final, phi_final, cx, cy)

    result = {
        "camera_projection_model": best_mode,
        "camera_focal_length_px": round(f_final, 2),
        "camera_azimuth_offset_deg": round(phi_final, 2),
        "clock_offset_sec": round(dt_final, 1),
        "anchored_contrail_forming_flights": anch_forming,
        "anchored_non_forming_high_altitude_flights": anch_non_forming_hi,
        "anchored_contrail_peak_frames": {fid: int(anch_peaks[fid]) for fid in anch_forming},
        "anchored_contrail_forming_mean_altitude_ft": round(mean_alt, 1),
        "unanchored_entry_time_sec": {tid: unanch_entry[tid] for tid in sorted(unanch_entry)},
        "strongest_unanchored_track": strongest_unanch,
        "jet_stream_wind_speed_mps": wind_spd,
        "jet_stream_wind_from_radar_azimuth_deg": wind_from_az,
    }
    OUT_PATH.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH}: mode={best_mode}, f={f_final:.2f}, phi={phi_final:.2f}, dt={dt_final:.1f}, pos={len(anch_forming)}, dry_hi={len(anch_non_forming_hi)}, wind={wind_spd}m/s from {wind_from_az}deg")


if __name__ == "__main__":
    main()
PY
