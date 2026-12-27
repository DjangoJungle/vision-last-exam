#!/usr/bin/env bash
set -euo pipefail

python3 - <<'PY'
"""Reference solver for trans-contrail-adsb-attribution-001 (v5).

Performs blind 4D camera-and-clock self-calibration across candidate zenith-camera
projection models (rectilinear, equidistant, equisolid, stereographic), focal
length f, mounting azimuth yaw phi0, and wide-range radar clock offset dt;
attributes all 78 anchored flights; globally localizes unanchored contrail-forming
tracks while rejecting dry decoys (null); and measures the upper-level jet-stream
wind vector from multi-frame persistent contrail advection.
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


def resample_polyline(xy: np.ndarray, step_px: float = 3.0) -> tuple[np.ndarray, float]:
    diffs = np.diff(xy, axis=0)
    seg_lens = np.hypot(diffs[:, 0], diffs[:, 1])
    cum = np.concatenate([[0.0], np.cumsum(seg_lens)])
    total_len = float(cum[-1])
    if total_len < 1e-6:
        return xy[:1], 0.0
    n_samples = max(15, int(total_len / step_px))
    s_grid = np.linspace(0.05 * total_len, 0.95 * total_len, n_samples)
    xs = np.interp(s_grid, cum, xy[:, 0])
    ys = np.interp(s_grid, cum, xy[:, 1])
    return np.stack([xs, ys], axis=1), total_len


def project_track(
    pts: list[tuple[float, float, float, float, float]],
    mode: str,
    f_px: float,
    phi_deg: float,
    dt_add: float,
    cx: float,
    cy: float,
) -> list[tuple[float, float, float]]:
    phi_rad = np.deg2rad(phi_deg)
    ze_rad = np.deg2rad([p[2] for p in pts])
    r = proj_radius(mode, f_px, ze_rad)
    ang = np.deg2rad([p[1] for p in pts]) + phi_rad
    xs = cx + r * np.sin(ang)
    ys = cy - r * np.cos(ang)
    return [(pts[i][0] + dt_add, float(xs[i]), float(ys[i])) for i in range(len(pts))]


def score_projected_track(
    luma: np.ndarray,
    red: np.ndarray,
    proj_pts: list[tuple[float, float, float]],
) -> tuple[float, int]:
    num_frames, height, width = luma.shape
    cx, cy = width / 2.0, height / 2.0
    max_r = 0.82 * (min(width, height) / 2.0)

    fi_start = max(1, int(np.floor(proj_pts[0][0] / 30.0)))
    fi_end = min(num_frames - 1, int(np.ceil(proj_pts[-1][0] / 30.0)))
    offsets = np.arange(-18, 19, 1, dtype=np.float64)

    frame_scores: list[tuple[float, int]] = []
    for fi in range(fi_start, fi_end + 1):
        t_frame = fi * 30.0
        seg = [p for p in proj_pts if t_frame - 30.0 <= p[0] <= t_frame + 1.0]
        if len(seg) < 4:
            continue
        xy = np.array([(p[1], p[2]) for p in seg], dtype=np.float64)
        pts_s, seg_len = resample_polyline(xy, step_px=3.0)
        if seg_len < 25.0 or len(pts_s) < 10:
            continue

        tang = np.gradient(pts_s, axis=0)
        unit_t = tang / (np.linalg.norm(tang, axis=1, keepdims=True) + 1e-6)
        unit_n = np.stack([-unit_t[:, 1], unit_t[:, 0]], axis=1)

        pre_fi = fi - 1
        gx = np.clip(np.round(pts_s[:, 0]).astype(int), 0, width - 1)
        gy = np.clip(np.round(pts_s[:, 1]).astype(int), 0, height - 1)
        clean = (
            (red[pre_fi, gy, gx] < 110.0)
            & (red[fi, gy, gx] < 150.0)
            & (pts_s[:, 1] < 740.0)
            & (np.hypot(pts_s[:, 0] - cx, pts_s[:, 1] - cy) <= max_r)
        )
        if int(clean.sum()) < 8:
            continue
        pts_s = pts_s[clean]
        unit_n = unit_n[clean]

        xs = np.clip(np.round(pts_s[:, 0:1] + unit_n[:, 0:1] * offsets[None, :]).astype(int), 0, width - 1)
        ys = np.clip(np.round(pts_s[:, 1:2] + unit_n[:, 1:2] * offsets[None, :]).astype(int), 0, height - 1)

        prof_cur = luma[fi, ys, xs]
        prof_dif = luma[fi, ys, xs] - luma[pre_fi, ys, xs]
        flank_cur = np.median(np.concatenate([prof_cur[:, :6], prof_cur[:, -6:]], axis=1), axis=1, keepdims=True)
        flank_dif = np.median(np.concatenate([prof_dif[:, :6], prof_dif[:, -6:]], axis=1), axis=1, keepdims=True)
        rel_cur = prof_cur - flank_cur
        rel_dif = prof_dif - flank_dif

        best_ridge = -1e9
        for ic in range(10, 27):
            core_cur = float(np.median(rel_cur[:, ic - 1:ic + 2].mean(axis=1)))
            core_dif = float(np.median(rel_dif[:, ic - 1:ic + 2].mean(axis=1)))
            ridge = min(core_cur, core_dif)
            if ridge > best_ridge:
                best_ridge = ridge
        frame_scores.append((best_ridge, fi))

    if not frame_scores:
        return 0.0, fi_start

    frame_scores.sort(key=lambda item: (-item[0], item[1]))
    top2_mean = float(np.mean([x[0] for x in frame_scores[:min(2, len(frame_scores))]]))
    return top2_mean, int(frame_scores[0][1])


def build_ridge_volumes(luma: np.ndarray, red: np.ndarray, blue: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    num_frames, height, width = luma.shape
    h4, w4 = height // 4, width // 4

    luma4 = np.stack([cv2.resize(luma[i], (w4, h4), interpolation=cv2.INTER_AREA) for i in range(num_frames)])
    red4 = np.stack([cv2.resize(red[i], (w4, h4), interpolation=cv2.INTER_AREA) for i in range(num_frames)])
    blue4 = np.stack([cv2.resize(blue[i], (w4, h4), interpolation=cv2.INTER_AREA) for i in range(num_frames)])

    yy4, xx4 = np.mgrid[0:h4, 0:w4]
    sky_roi4 = (np.hypot(xx4 - w4 / 2.0, yy4 - h4 / 2.0) < 0.82 * (w4 / 2.0)) & (yy4 < int(0.73 * h4))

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
        bad = (~sky_roi4) | (red4[fi - 1] > 115.0) | (red4[fi] > 140.0) | ((blue4[fi - 1] - red4[fi - 1]) < 20.0)
        bad = cv2.dilate(bad.astype(np.uint8), k4) > 0
        val[bad] = 0.0
        hp4[fi] = cv2.GaussianBlur(val, (0, 0), 1.0)

    hp_full = np.zeros((num_frames, height, width), dtype=np.float32)
    k_full = np.ones((21, 21), np.uint8)
    for fi in range(1, num_frames):
        lc = luma[fi]
        dl = lc - luma[fi - 1]
        hp = np.minimum(
            np.clip(lc - cv2.blur(lc, (13, 13)), 0.0, 14.0),
            np.clip(dl - cv2.blur(dl, (13, 13)), 0.0, 14.0),
        )
        hp[hp < 2.5] = 0.0
        bad = (red[fi - 1] > 105.0) | (red[fi] > 140.0) | ((blue[fi - 1] - red[fi - 1]) < 28.0)
        bad[int(0.73 * height):, :] = True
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
    max_age: float = 28.0,
) -> float:
    num_frames, height, width = hp_full.shape
    sub = pts[::2]
    ze_rad = np.deg2rad([p[2] for p in sub])
    r = proj_radius(mode, f_px, ze_rad)
    ang = np.deg2rad([p[1] for p in sub]) + np.deg2rad(phi_deg)
    xs = cx + r * np.sin(ang)
    ys = cy - r * np.cos(ang)
    ts = np.array([p[0] for p in sub], dtype=np.float64)

    dx = np.gradient(xs)
    dy = np.gradient(ys)
    norm = np.hypot(dx, dy) + 1e-6
    nx = -dy / norm
    ny = dx / norm

    tv = ts + dt_add
    fi = np.ceil(tv / 30.0).astype(np.int32)
    age = fi * 30.0 - tv
    ok = (
        (fi >= 1)
        & (fi < num_frames)
        & (age >= 0.0)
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
    best_thr = 3.5
    for i in range(len(vals) - 1):
        lo, hi = vals[i], vals[i + 1]
        if lo < 1.0:
            continue
        ratio = hi / lo
        if ratio > best_ratio:
            best_ratio = ratio
            best_thr = float(np.sqrt(lo * hi))
    return best_thr


def estimate_jet_stream_wind(
    luma: np.ndarray,
    matched_tracks: list[tuple[list[tuple[float, float, float, float, float]], float]],
    mode: str,
    f_px: float,
    phi_deg: float,
    cx: float,
    cy: float,
) -> tuple[float, float]:
    """Measure upper-level horizontal wind (m/s, wind-from radar azimuth deg) from persistent contrail advection."""
    num_frames, height, width = luma.shape
    off_w = np.arange(-70, 71, 1, dtype=np.float64)
    A_w: list[list[float]] = []
    b_w: list[float] = []

    for pts, dt_add in matched_tracks:
        proj = project_track(pts, mode, f_px, phi_deg, dt_add, cx, cy)
        alt_ft = float(np.median([p[3] for p in pts]))
        ts = np.array([p[0] for p in proj], dtype=np.float64)
        xs_all = np.array([p[1] for p in proj], dtype=np.float64)
        ys_all = np.array([p[2] for p in proj], dtype=np.float64)

        best = (-1.0, 0, None, None)
        for fi in range(max(1, int(ts[0] // 30)), min(num_frames - 4, int(ts[-1] // 30) + 1)):
            tf = fi * 30.0
            m = (ts >= tf - 30.0) & (ts <= tf + 1.0)
            if int(m.sum()) < 4:
                continue
            xy = np.stack([xs_all[m], ys_all[m]], axis=1)
            diffs = np.diff(xy, axis=0)
            cum = np.concatenate([[0.0], np.cumsum(np.hypot(diffs[:, 0], diffs[:, 1]))])
            if cum[-1] < 45.0:
                continue
            sg = np.linspace(0.1 * cum[-1], 0.9 * cum[-1], 30)
            pts_s = np.stack([np.interp(sg, cum, xy[:, 0]), np.interp(sg, cum, xy[:, 1])], axis=1)
            tang = np.gradient(pts_s, axis=0)
            ut = tang / (np.linalg.norm(tang, axis=1, keepdims=True) + 1e-6)
            un = np.stack([-ut[:, 1], ut[:, 0]], axis=1)
            xs = np.clip(np.round(pts_s[:, 0:1] + un[:, 0:1] * off_w[None, 52:89]).astype(int), 0, width - 1)
            ys = np.clip(np.round(pts_s[:, 1:2] + un[:, 1:2] * off_w[None, 52:89]).astype(int), 0, height - 1)
            pdif = luma[fi, ys, xs] - luma[fi - 1, ys, xs]
            prof = np.median(pdif, axis=0)
            sc = float(prof.max() - np.median(prof))
            if sc > best[0]:
                best = (sc, fi, pts_s, un)

        sc, fi, pts_s, un = best
        if pts_s is None or fi + 2 >= num_frames:
            continue
        un_m = un.mean(axis=0)
        peaks: list[tuple[float, float, int]] = []
        for k in range(3):
            xs = np.clip(np.round(pts_s[:, 0:1] + un[:, 0:1] * off_w[None, :]).astype(int), 0, width - 1)
            ys = np.clip(np.round(pts_s[:, 1:2] + un[:, 1:2] * off_w[None, :]).astype(int), 0, height - 1)
            diff = luma[fi + k, ys, xs] - luma[fi - 1, ys, xs]
            prof = np.median(diff, axis=0)
            bg = float(np.percentile(prof, 30))
            lo, hi = (52, 89) if k == 0 else (max(0, peaks[-1][2] - 30), min(len(off_w), peaks[-1][2] + 31))
            idx = lo + int(np.argmax(prof[lo:hi]))
            peaks.append((float(off_w[idx]), float(prof[idx] - bg), idx))

        if peaks[0][1] > 10.0 and peaks[1][1] > 7.0 and peaks[2][1] > 6.0:
            step1 = peaks[1][0] - peaks[0][0]
            step2 = peaks[2][0] - peaks[1][0]
            if abs(step2 - step1) <= 4.0:
                rate = 0.5 * (peaks[2][0] - peaks[0][0])
                vn_mps = rate * (alt_ft * 0.3048 / f_px) / 30.0
                A_w.append([float(un_m[0]), float(un_m[1])])
                b_w.append(float(vn_mps))

    v_img, _, _, _ = np.linalg.lstsq(np.array(A_w, dtype=np.float64), np.array(b_w, dtype=np.float64), rcond=None)
    spd = float(np.hypot(v_img[0], v_img[1]))
    toward_img_deg = math.degrees(math.atan2(float(v_img[0]), -float(v_img[1]))) % 360.0
    wind_from_radar = (toward_img_deg - phi_deg + 180.0) % 360.0
    return round(spd, 2), round(wind_from_radar, 2)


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

    # Wide-range clock offset search (no prior bound assumed, derived from track timeline overlap)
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
            ok_r = r4 < (w4 * 0.44)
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
            max(0.0, score_projected_track(luma, red, project_track(anch_tracks[fid], mode, f_c, phi_c, dt_c, cx, cy))[0] - 2.5)
            for fid in hi_fids
        )
        mode_best[mode] = (ridge_sum, best_cfg)

    best_mode = max(mode_best, key=lambda m: mode_best[m][0])
    _, (f0, phi0, dt0) = mode_best[best_mode]

    # Fine 3D refinement of (f, phi0, dt) using freshly emitted contrails (age <= 14s)
    # on top-K strongest high-altitude tracks (avoids dry-flight noise and wind-advection bias)
    def eval_hi_topk(f_val: float, phi_deg: float, dt_val: float, k_top: int = 10) -> float:
        vals = [
            track_flank_ridge(hp_full, anch_tracks[fid], best_mode, f_val, phi_deg, dt_val, cx, cy, max_age=14.0)
            for fid in hi_fids
        ]
        vals.sort(reverse=True)
        return float(sum(vals[:k_top]))

    dt1 = float(max(np.arange(dt0 - 24.0, dt0 + 25.0, 2.0), key=lambda d: eval_hi_topk(f0, phi0, float(d))))
    opt = minimize(
        lambda p: -eval_hi_topk(float(p[0]), float(p[1]), float(p[2])),
        np.array([f0, phi0, dt1], dtype=np.float64),
        method="Nelder-Mead",
        options={"xatol": 0.05, "fatol": 1e-2, "maxiter": 250},
    )
    f_hat = float(opt.x[0])
    phi_hat = float(opt.x[1]) % 360.0
    dt_hat = float(
        max(
            np.arange(float(opt.x[2]) - 10.0, float(opt.x[2]) + 10.5, 1.0),
            key=lambda d: eval_hi_topk(f_hat, phi_hat, float(d)),
        )
    )

    # Pass 1 attribution + self-consistent 3D refinement of (f, phi0, dt) on detected contrails
    anch_med_alt: dict[str, float] = {
        fid: float(np.median([p[3] for p in pts])) for fid, pts in anch_tracks.items()
    }
    anch_scores: dict[str, float] = {}
    anch_peaks: dict[str, int] = {}
    for _pass in range(2):
        for fid in sorted(anch_tracks):
            pts = anch_tracks[fid]
            sc, pk = score_projected_track(luma, red, project_track(pts, best_mode, f_hat, phi_hat, dt_hat, cx, cy))
            anch_scores[fid] = sc
            anch_peaks[fid] = pk

        thr = choose_bimodal_threshold(list(anch_scores.values()))
        anch_forming = sorted(fid for fid, sc in anch_scores.items() if sc >= thr)
        if _pass == 0 and len(anch_forming) >= 4:
            def eval_pos(f_val: float, phi_deg: float, dt_val: float) -> float:
                return sum(
                    track_flank_ridge(hp_full, anch_tracks[fid], best_mode, f_val, phi_deg, dt_val, cx, cy, max_age=14.0)
                    for fid in anch_forming
                )

            opt_p = minimize(
                lambda p: -eval_pos(float(p[0]), float(p[1]), float(p[2])),
                np.array([f_hat, phi_hat, dt_hat], dtype=np.float64),
                method="Nelder-Mead",
                options={"xatol": 0.02, "fatol": 1e-2, "maxiter": 200},
            )
            f_hat = float(opt_p.x[0])
            phi_hat = float(opt_p.x[1]) % 360.0
            dt_hat = float(
                max(
                    np.arange(float(opt_p.x[2]) - 8.0, float(opt_p.x[2]) + 8.5, 0.5),
                    key=lambda d: eval_pos(f_hat, phi_hat, float(d)),
                )
            )

    anch_non_forming_hi = sorted(fid for fid, sc in anch_scores.items() if sc < thr and anch_med_alt[fid] >= 30000.0)

    # Globally match all 9 unanchored tracks across [0, 7170] s and reject dry decoys via bimodal ridge threshold
    unanch_best_t: dict[str, float] = {}
    unanch_scores: dict[str, float] = {}
    for tid in sorted(unanch_tracks):
        pts = unanch_tracks[tid]
        dur = pts[-1][0]
        t_grid = np.arange(0.0, max(1.0, 7170.0 - dur + 30.0), 5.0)
        best_t0 = float(max(t_grid, key=lambda t0: track_flank_ridge(hp_full, pts, best_mode, f_hat, phi_hat, float(t0), cx, cy)))
        best_t0 = float(
            max(
                np.arange(max(0.0, best_t0 - 10.0), best_t0 + 10.5, 1.0),
                key=lambda t0: track_flank_ridge(hp_full, pts, best_mode, f_hat, phi_hat, float(t0), cx, cy),
            )
        )
        sc_u, _ = score_projected_track(luma, red, project_track(pts, best_mode, f_hat, phi_hat, best_t0, cx, cy))
        unanch_best_t[tid] = round(best_t0, 1)
        unanch_scores[tid] = sc_u

    unanch_thr = choose_bimodal_threshold(list(unanch_scores.values()))
    unanch_entry: dict[str, float | None] = {
        tid: (unanch_best_t[tid] if unanch_scores[tid] >= unanch_thr else None)
        for tid in sorted(unanch_tracks)
    }

    # Joint final refinement of (f, phi0) across all matched contrail-forming tracks
    matched_unanch = [tid for tid, tval in unanch_entry.items() if tval is not None]

    def eval_joint(f_val: float, phi_deg: float) -> float:
        tot = sum(track_flank_ridge(hp_full, anch_tracks[fid], best_mode, f_val, phi_deg, dt_hat, cx, cy) for fid in anch_forming)
        tot += sum(track_flank_ridge(hp_full, unanch_tracks[tid], best_mode, f_val, phi_deg, float(unanch_entry[tid]), cx, cy) for tid in matched_unanch)
        return tot

    opt_j = minimize(
        lambda p: -eval_joint(float(p[0]), float(p[1])),
        np.array([f_hat, phi_hat], dtype=np.float64),
        method="Nelder-Mead",
        options={"xatol": 0.02, "fatol": 1e-2, "maxiter": 200},
    )
    f_final = float(opt_j.x[0])
    phi_final = float(opt_j.x[1]) % 360.0

    for fid in anch_forming:
        _, pk = score_projected_track(luma, red, project_track(anch_tracks[fid], best_mode, f_final, phi_final, dt_hat, cx, cy))
        anch_peaks[fid] = pk

    strongest_unanch = max(matched_unanch, key=lambda k: unanch_scores[k])
    mean_alt = float(np.mean([anch_med_alt[fid] for fid in anch_forming]))

    # Estimate upper-level jet-stream wind velocity from persistent contrail advection
    all_matched_tracks = [(anch_tracks[fid], dt_hat) for fid in anch_forming] + [
        (unanch_tracks[tid], float(unanch_entry[tid])) for tid in matched_unanch
    ]
    wind_spd, wind_from_az = estimate_jet_stream_wind(luma, all_matched_tracks, best_mode, f_final, phi_final, cx, cy)

    result = {
        "camera_projection_model": best_mode,
        "camera_focal_length_px": round(f_final, 2),
        "camera_azimuth_offset_deg": round(phi_final, 2),
        "clock_offset_sec": round(dt_hat, 1),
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
    print(f"Wrote {OUT_PATH}: mode={best_mode}, f={f_final:.2f}, phi={phi_final:.2f}, dt={dt_hat:.1f}, wind={wind_spd}m/s from {wind_from_az}deg")


if __name__ == "__main__":
    main()
PY
