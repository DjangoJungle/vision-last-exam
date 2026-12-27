#!/usr/bin/env bash
set -euo pipefail

python3 - <<'PY'
"""Reference solver for trans-contrail-adsb-attribution-001.

Performs blind 4D camera-and-clock self-calibration across candidate zenith-camera
projection models (rectilinear, equidistant, equisolid, stereographic), focal
length f, mounting azimuth yaw phi0, and radar clock offset dt using clear-sky
linear-wake ridge profiling; attributes all 35 anchored flights; and globally
localizes all 5 timestamp-stripped unanchored contrail tracks across the 2-hour
time-lapse video.
"""

from __future__ import annotations

import csv
import json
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
        if int(clean.sum()) < 10:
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
        & (age <= 28.0)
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

    # Collect blind high-altitude samples for coarse 4D self-calibration
    s_t, s_az, s_ze = [], [], []
    hi_fids = []
    for fid, pts in sorted(anch_tracks.items()):
        if float(np.median([p[3] for p in pts])) < 28000.0:
            continue
        hi_fids.append(fid)
        for p in pts[::4]:
            s_t.append(p[0])
            s_az.append(np.deg2rad(p[1]))
            s_ze.append(np.deg2rad(p[2]))
    arr_t = np.array(s_t, dtype=np.float64)
    arr_az = np.array(s_az, dtype=np.float64)
    arr_ze = np.array(s_ze, dtype=np.float64)

    dt_grid = np.arange(-300.0, 301.0, 15.0)
    phi_grid = np.arange(0.0, 360.0, 3.0)
    f_grid = np.linspace(90.0, 230.0, 29)

    mode_best: dict[str, tuple[float, tuple[float, float, float]]] = {}
    for mode in ("rectilinear", "equidistant", "equisolid", "stereographic"):
        best_coarse = -1.0
        best_cfg = (140.0, 0.0, 0.0)
        for f_val in f_grid:
            r4 = proj_radius(mode, float(f_val), arr_ze) * 0.25
            ok_r = r4 < (w4 * 0.44)
            if int(ok_r.sum()) < 250:
                continue
            rv, azv, tv = r4[ok_r], arr_az[ok_r], arr_t[ok_r]
            for dt in dt_grid:
                fi = np.ceil((tv + float(dt)) / 30.0).astype(np.int32)
                ok_t = (fi >= 1) & (fi < num_frames)
                if int(ok_t.sum()) < 250:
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
                valid_phi = n_val >= 250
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

        # Full-resolution perpendicular ridge verification defeats false 180-deg glare/compression peaks
        f_c, phi_c, dt_c = best_cfg
        ridge_sum = sum(
            max(0.0, score_projected_track(luma, red, project_track(anch_tracks[fid], mode, f_c, phi_c, dt_c, cx, cy))[0] - 2.0)
            for fid in hi_fids
        )
        mode_best[mode] = (ridge_sum, best_cfg)

    best_mode = max(mode_best, key=lambda m: mode_best[m][0])
    _, (f0, phi0, dt0) = mode_best[best_mode]

    # Fine 3D refinement of (f, phi0, dt) on high-altitude anchored flights
    def eval_hi(f_val: float, phi_deg: float, dt_val: float) -> float:
        return sum(
            track_flank_ridge(hp_full, anch_tracks[fid], best_mode, f_val, phi_deg, dt_val, cx, cy)
            for fid in hi_fids
        )

    dt1 = float(max(np.arange(dt0 - 24.0, dt0 + 25.0, 2.0), key=lambda d: eval_hi(f0, phi0, float(d))))
    opt = minimize(
        lambda p: -eval_hi(float(p[0]), float(p[1]), float(p[2])),
        np.array([f0, phi0, dt1], dtype=np.float64),
        method="Nelder-Mead",
        options={"xatol": 0.05, "fatol": 1e-2, "maxiter": 300},
    )
    f_hat = float(opt.x[0])
    phi_hat = float(opt.x[1]) % 360.0
    dt_hat = float(max(np.arange(float(opt.x[2]) - 10.0, float(opt.x[2]) + 10.5, 1.0), key=lambda d: eval_hi(f_hat, phi_hat, float(d))))

    # Score all 35 anchored flights
    anch_scores: dict[str, float] = {}
    anch_peaks: dict[str, int] = {}
    anch_med_alt: dict[str, float] = {}
    for fid in sorted(anch_tracks):
        pts = anch_tracks[fid]
        anch_med_alt[fid] = float(np.median([p[3] for p in pts]))
        sc, pk = score_projected_track(luma, red, project_track(pts, best_mode, f_hat, phi_hat, dt_hat, cx, cy))
        anch_scores[fid] = sc
        anch_peaks[fid] = pk

    thr = choose_bimodal_threshold(list(anch_scores.values()))
    anch_forming = sorted(fid for fid, sc in anch_scores.items() if sc >= thr)
    anch_non_forming_hi = sorted(fid for fid, sc in anch_scores.items() if sc < thr and anch_med_alt[fid] >= 30000.0)

    # Globally match all 5 unanchored tracks across [0, 7170] s
    unanch_entry: dict[str, float] = {}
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
        unanch_entry[tid] = round(best_t0, 1)
        sc_u, _ = score_projected_track(luma, red, project_track(pts, best_mode, f_hat, phi_hat, best_t0, cx, cy))
        unanch_scores[tid] = sc_u

    # Joint final refinement of (f, phi0) across all 12 matched contrail-forming tracks
    def eval_joint(f_val: float, phi_deg: float) -> float:
        tot = sum(track_flank_ridge(hp_full, anch_tracks[fid], best_mode, f_val, phi_deg, dt_hat, cx, cy) for fid in anch_forming)
        tot += sum(track_flank_ridge(hp_full, unanch_tracks[tid], best_mode, f_val, phi_deg, unanch_entry[tid], cx, cy) for tid in unanch_tracks)
        return tot

    opt_j = minimize(
        lambda p: -eval_joint(float(p[0]), float(p[1])),
        np.array([f_hat, phi_hat], dtype=np.float64),
        method="Nelder-Mead",
        options={"xatol": 0.02, "fatol": 1e-2, "maxiter": 200},
    )
    f_final = float(opt_j.x[0])
    phi_final = float(opt_j.x[1]) % 360.0

    # Recompute peak frames with final jointly refined calibration
    for fid in anch_forming:
        _, pk = score_projected_track(luma, red, project_track(anch_tracks[fid], best_mode, f_final, phi_final, dt_hat, cx, cy))
        anch_peaks[fid] = pk

    strongest_unanch = max(unanch_scores, key=lambda k: unanch_scores[k])
    mean_alt = float(np.mean([anch_med_alt[fid] for fid in anch_forming]))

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
    }
    OUT_PATH.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
PY
