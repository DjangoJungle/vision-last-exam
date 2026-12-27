#!/usr/bin/env bash
set -euo pipefail

python3 - <<'PY'
import json
import math
from pathlib import Path
import numpy as np
from PIL import Image
from scipy import ndimage

dies_dir = Path("/workspace/dies")
refs_dir = Path("/workspace/references")
img_paths = sorted(dies_dir.glob("die_*.png"))
if len(img_paths) != 60:
    raise RuntimeError(f"Expected 60 micrographs in {dies_dir}, found {len(img_paths)}")


def detect_through_crack(im: np.ndarray) -> tuple[float, float]:
    bg = ndimage.median_filter(im, size=11)
    dark = np.maximum(bg - im, 0.0)
    mad = max(float(np.median(np.abs(im - bg))) * 1.4826, 1.0)
    zdark = np.clip(dark / mad, 0.0, 12.0)

    t = np.linspace(-210.0, 210.0, 211)
    r = np.linspace(-180.0, 180.0, 181)

    def eval_angle(ang_deg: float) -> float:
        rad = math.radians(ang_deg)
        ca, sa = math.cos(rad), math.sin(rad)
        xs = 228.0 + t[None, :] * ca - r[:, None] * sa
        ys = 228.0 + t[None, :] * sa + r[:, None] * ca
        valid = (xs >= 8) & (xs <= 447) & (ys >= 8) & (ys <= 447)
        xi = np.clip(np.rint(xs).astype(np.int32), 0, 455)
        yi = np.clip(np.rint(ys).astype(np.int32), 0, 455)
        vals = zdark[yi, xi]
        cnt = valid.sum(axis=1)
        ok_lines = cnt >= 150
        hits = ((vals > 2.2) & valid).sum(axis=1) / np.maximum(cnt, 1)
        mean_z = (vals * valid).sum(axis=1) / np.maximum(cnt, 1)
        sc = np.where(ok_lines, hits * mean_z, 0.0)
        return float(sc.max())

    best_score = 0.0
    best_ang = 0.0
    for a in np.arange(0.0, 180.0, 2.0):
        sc = eval_angle(float(a))
        if sc > best_score:
            best_score = sc
            best_ang = float(a)
    for da in np.arange(-2.0, 2.01, 0.2):
        a = (best_ang + float(da)) % 180.0
        sc = eval_angle(a)
        if sc > best_score:
            best_score = sc
            best_ang = a
    return best_score, round(best_ang % 180.0, 2)


def segment_blob_defect(im: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    h, w = im.shape
    yy, xx = np.mgrid[0:h, 0:w]

    ys_s, xs_s, zs_s = yy[::8, ::8].ravel(), xx[::8, ::8].ravel(), im[::8, ::8].ravel()
    med = np.median(zs_s)
    mad = max(1.4826 * np.median(np.abs(zs_s - med)), 1.0)
    inliers = np.abs(zs_s - med) < 3.0 * mad
    A = np.column_stack([np.ones(inliers.sum()), xs_s[inliers], ys_s[inliers]])
    coef, *_ = np.linalg.lstsq(A, zs_s[inliers], rcond=None)
    bg = coef[0] + coef[1] * xx + coef[2] * yy

    resid = np.abs(im - bg)
    sigma = max(1.4826 * np.median(resid), 1.0)
    z_int = resid / sigma

    loc_mean = ndimage.uniform_filter(im, size=7)
    loc_sq = ndimage.uniform_filter(im * im, size=7)
    loc_std = np.sqrt(np.maximum(loc_sq - loc_mean * loc_mean, 0.0))
    std_med = np.median(loc_std)
    std_mad = max(1.4826 * np.median(np.abs(loc_std - std_med)), 0.5)
    z_tex = (loc_std - std_med) / std_mad

    score = np.maximum(z_int, 0.9 * z_tex)
    core = ndimage.binary_opening(score > 7.5, structure=np.ones((3, 3)))
    if not core.any():
        return np.zeros_like(im, dtype=bool), bg

    lbl, _ = ndimage.label(score > 4.5)
    keep = np.unique(lbl[core])
    keep = keep[keep > 0]
    mask = ndimage.binary_closing(np.isin(lbl, keep), structure=np.ones((5, 5)))
    mask = ndimage.binary_fill_holes(mask)

    lbl2, n2 = ndimage.label(mask)
    cleaned = np.zeros_like(mask)
    for i in range(1, n2 + 1):
        comp = lbl2 == i
        if comp.sum() >= 40:
            cleaned |= comp
    return cleaned, bg


def shading_dipole_vector(im: np.ndarray, mask: np.ndarray, bg: np.ndarray) -> np.ndarray:
    """Everhart-Thomley 2D topographic shading dipole vector (normalized by background std)."""
    ys, xs = np.where(mask)
    cx, cy = float(xs.mean()), float(ys.mean())
    sig = im[mask] - bg[mask]
    bg_std = max(float(np.std(im[~mask])), 1.0)
    dx = float(np.mean(sig * np.sign(xs - cx))) / bg_std
    dy = float(np.mean(sig * np.sign(ys - cy))) / bg_std
    return np.array([dx, dy], dtype=np.float64)


# Calibrate topographic relief axis directly from the two same-instrument references
im_ref_part = np.array(Image.open(refs_dir / "ref_particle.png").convert("L"), dtype=np.float32)
im_ref_pit = np.array(Image.open(refs_dir / "ref_pit.png").convert("L"), dtype=np.float32)
m_rp, bg_rp = segment_blob_defect(im_ref_part)
m_rv, bg_rv = segment_blob_defect(im_ref_pit)
vec_part = shading_dipole_vector(im_ref_part, m_rp, bg_rp)
vec_pit = shading_dipole_vector(im_ref_pit, m_rv, bg_rv)
relief_axis = vec_pit - vec_part
relief_axis = relief_axis / (np.linalg.norm(relief_axis) + 1e-9)
relief_mid = 0.5 * float(np.dot(vec_part + vec_pit, relief_axis))

clean_ids = []
crack_ids = []
crack_orientations = {}
micro_ids = []
mod_particle_ids = []
mod_pit_ids = []
critical_ids = []
critical_areas = []
largest_id = None
largest_area = -1
largest_centroid = None

for p in img_paths:
    die_id = p.stem
    im = np.array(Image.open(p).convert("L"), dtype=np.float32)

    crack_score, crack_ang = detect_through_crack(im)
    if crack_score >= 2.5:
        crack_ids.append(die_id)
        crack_orientations[die_id] = crack_ang
        continue

    mask, bg = segment_blob_defect(im)
    area = int(mask.sum())
    if area == 0:
        clean_ids.append(die_id)
        continue

    ys, xs = np.where(mask)
    centroid = [round(float(xs.mean()), 2), round(float(ys.mean()), 2)]
    if area < 1000:
        micro_ids.append(die_id)
    elif area <= 10000:
        vec = shading_dipole_vector(im, mask, bg)
        proj = float(np.dot(vec, relief_axis))
        if proj >= relief_mid:
            mod_pit_ids.append(die_id)
        else:
            mod_particle_ids.append(die_id)
    else:
        critical_ids.append(die_id)
        critical_areas.append(area)

    if area > largest_area:
        largest_area = area
        largest_id = die_id
        largest_centroid = centroid

answer = {
    "clean_die_ids": sorted(clean_ids),
    "linear_crack_die_ids": sorted(crack_ids),
    "linear_crack_orientations_deg": {k: crack_orientations[k] for k in sorted(crack_orientations)},
    "micro_defect_die_ids": sorted(micro_ids),
    "moderate_particle_die_ids": sorted(mod_particle_ids),
    "moderate_pit_die_ids": sorted(mod_pit_ids),
    "critical_reject_ids": sorted(critical_ids),
    "total_defective_dies": len(img_paths) - len(clean_ids),
    "largest_defect_die_id": largest_id,
    "largest_defect_area_px": int(largest_area),
    "largest_defect_centroid_xy": largest_centroid,
    "critical_group_mean_area_px": round(float(np.mean(critical_areas)), 2) if critical_areas else 0.0,
}

out_path = Path("/workspace/answer.json")
out_path.write_text(json.dumps(answer, indent=2) + "\n", encoding="utf-8")
print(
    f"Wrote {out_path}: clean={len(clean_ids)}, cracks={len(crack_ids)}, "
    f"micro={len(micro_ids)}, mod_part={len(mod_particle_ids)}, mod_pit={len(mod_pit_ids)}, "
    f"critical={len(critical_ids)}, largest={largest_id} ({largest_area} px)"
)
PY
