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
if len(img_paths) != 108:
    raise RuntimeError(f"Expected 108 micrographs in {dies_dir}, found {len(img_paths)}")


def fit_poly3_bg(im: np.ndarray) -> np.ndarray:
    h, w = im.shape
    yy, xx = np.mgrid[0:h, 0:w]
    xn = (xx - w / 2.0) / (w / 2.0)
    yn = (yy - h / 2.0) / (h / 2.0)
    xs = xn[::6, ::6].ravel()
    ys = yn[::6, ::6].ravel()
    zs = im[::6, ::6].ravel()

    def design(x: np.ndarray, y: np.ndarray) -> np.ndarray:
        return np.column_stack([
            np.ones_like(x), x, y, x * x, x * y, y * y,
            x ** 3, x * x * y, x * y * y, y ** 3,
        ])

    X = design(xs, ys)
    inliers = np.ones(len(zs), dtype=bool)
    coef = np.zeros(10, dtype=np.float64)
    for _ in range(4):
        coef, *_ = np.linalg.lstsq(X[inliers], zs[inliers], rcond=None)
        r = np.abs(zs - X @ coef)
        mad = max(1.4826 * float(np.median(r[inliers])), 1.0)
        inliers = r < 2.5 * mad
        if inliers.sum() < 80:
            break
    return (design(xn.ravel(), yn.ravel()) @ coef).reshape(h, w)


def segment_sem(im: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    bg = fit_poly3_bg(im)
    resid = np.abs(im - bg)
    sigma = max(1.4826 * float(np.median(resid)), 2.2)
    z_int = resid / sigma

    loc_mean = ndimage.uniform_filter(im, size=7)
    loc_sq = ndimage.uniform_filter(im * im, size=7)
    loc_std = np.sqrt(np.maximum(loc_sq - loc_mean * loc_mean, 0.0))
    std_med = float(np.median(loc_std))
    std_mad = max(1.4826 * float(np.median(np.abs(loc_std - std_med))), 0.8)
    z_tex = (loc_std - std_med) / std_mad

    score = np.maximum(z_int, 0.85 * z_tex)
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
        if comp.sum() >= 60 and float(resid[comp].max()) >= 18.0:
            cleaned |= comp
    return cleaned, bg


def detect_through_crack(im: np.ndarray) -> tuple[float, float, float]:
    """Detect razor-thin full-frame dark cleavage cracks via Radon line score + cross-section width."""
    bg = ndimage.median_filter(im, size=11)
    dark = np.maximum(bg - im, 0.0)
    mad = max(float(np.median(np.abs(im - bg))) * 1.4826, 1.0)
    zdark = np.clip(dark / mad, 0.0, 12.0)

    t = np.linspace(-210.0, 210.0, 141)
    r = np.linspace(-180.0, 180.0, 181)

    def eval_angle(ang_deg: float) -> tuple[float, float]:
        rad = math.radians(ang_deg)
        ca, sa = math.cos(rad), math.sin(rad)
        xs = 228.0 + t[None, :] * ca - r[:, None] * sa
        ys = 228.0 + t[None, :] * sa + r[:, None] * ca
        valid = (xs >= 8) & (xs <= 447) & (ys >= 8) & (ys <= 447)
        xi = np.clip(np.rint(xs).astype(np.int32), 0, 455)
        yi = np.clip(np.rint(ys).astype(np.int32), 0, 455)
        vals = zdark[yi, xi]
        cnt = valid.sum(axis=1)
        ok_lines = cnt >= 100
        hits = ((vals > 2.2) & valid).sum(axis=1) / np.maximum(cnt, 1)
        mean_z = (vals * valid).sum(axis=1) / np.maximum(cnt, 1)
        sc = np.where(ok_lines, hits * mean_z, 0.0)
        idx = int(np.argmax(sc))
        return float(sc[idx]), float(r[idx])

    best_score, best_ang, best_r = 0.0, 0.0, 0.0
    for a in np.arange(0.0, 180.0, 1.5):
        sc, r0 = eval_angle(float(a))
        if sc > best_score:
            best_score, best_ang, best_r = sc, float(a), r0
    if best_score < 2.2:
        return best_score, 0.0, 0.0
    for da in np.arange(-1.5, 1.51, 0.2):
        a = (best_ang + float(da)) % 180.0
        sc, r0 = eval_angle(a)
        if sc > best_score:
            best_score, best_ang, best_r = sc, a, r0

    rad = math.radians(best_ang)
    ca, sa = math.cos(rad), math.sin(rad)
    dr = np.arange(-25.0, 26.0, 1.0)
    bg_l = ndimage.gaussian_filter(im, sigma=25.0)
    xs = 228.0 + t[None, :] * ca - (best_r + dr)[:, None] * sa
    ys = 228.0 + t[None, :] * sa + (best_r + dr)[:, None] * ca
    valid = (xs >= 8) & (xs <= 447) & (ys >= 8) & (ys <= 447)
    xi = np.clip(np.rint(xs).astype(np.int32), 0, 455)
    yi = np.clip(np.rint(ys).astype(np.int32), 0, 455)
    prof = np.median(np.where(valid, bg_l[yi, xi] - im[yi, xi], np.nan), axis=1)
    prof = np.nan_to_num(prof, nan=0.0)
    pk = float(prof.max())
    width_px = float((prof > max(0.35 * pk, 3.0)).sum()) if pk > 4.0 else 0.0
    return best_score, round(best_ang % 180.0, 2), width_px


def mask_geometry(mask: np.ndarray) -> tuple[float, float, float, float, float]:
    ys, xs = np.where(mask)
    cx, cy = float(xs.mean()), float(ys.mean())
    pts = np.stack([xs - cx, ys - cy], axis=1)
    cov = np.cov(pts.T) if len(pts) > 2 else np.eye(2)
    evals, evecs = np.linalg.eigh(cov)
    asp = float(np.sqrt(max(evals[1], 1e-6) / max(evals[0], 1e-6)))
    vx, vy = evecs[:, 1]
    ang = float(math.degrees(math.atan2(vy, vx)) % 180.0)
    span = float(math.hypot(xs.max() - xs.min(), ys.max() - ys.min()))
    return asp, ang, span, cx, cy


def shading_dipole_vector(im: np.ndarray, mask: np.ndarray, bg: np.ndarray) -> np.ndarray:
    ys, xs = np.where(mask)
    cx, cy = float(xs.mean()), float(ys.mean())
    sig = im[mask] - bg[mask]
    bg_std = max(float(np.std(im[~mask])), 1.0)
    dx = float(np.mean(sig * np.sign(xs - cx))) / bg_std
    dy = float(np.mean(sig * np.sign(ys - cy))) / bg_std
    return np.array([dx, dy], dtype=np.float64)


def segment_particle_body(im: np.ndarray) -> np.ndarray:
    """Segment textured/sharp-edged 3D convex particle body while excluding smooth SEM cast shadows."""
    sm = ndimage.gaussian_filter(im, sigma=1.2)
    grad = np.hypot(ndimage.sobel(sm, axis=1), ndimage.sobel(sm, axis=0))
    gmed = float(np.median(grad))
    gmad = max(1.4826 * float(np.median(np.abs(grad - gmed))), 1.0)
    zg = (grad - gmed) / gmad

    lm = ndimage.uniform_filter(im, size=5)
    ls = np.sqrt(np.maximum(ndimage.uniform_filter(im * im, size=5) - lm * lm, 0.0))
    smed = float(np.median(ls))
    smad = max(1.4826 * float(np.median(np.abs(ls - smed))), 0.6)
    zt = (ls - smed) / smad

    edge = (zg > 5.0) | (zt > 4.2)
    edge = ndimage.binary_closing(edge, structure=np.ones((13, 13)))
    body = ndimage.binary_fill_holes(edge)
    body = ndimage.binary_erosion(body, structure=np.ones((5, 5)))
    body = ndimage.binary_opening(body, structure=np.ones((7, 7)))
    body = ndimage.binary_dilation(body, structure=np.ones((3, 3)))
    lb, n = ndimage.label(body)
    if n == 0:
        return body
    sizes = [int((lb == i).sum()) for i in range(1, n + 1)]
    return lb == (1 + int(np.argmax(sizes)))


def burn_signature(im: np.ndarray, mask: np.ndarray, bg: np.ndarray) -> tuple[float, float]:
    sig = im[mask] - bg[mask]
    mean_drop = -float(sig.mean())
    bright_frac = float((sig > 12.0).mean())
    return mean_drop, bright_frac


# Calibrate 3D topographic relief axis, scratch morphology, and carbonized burn signature from all 4 references
im_rp = np.array(Image.open(refs_dir / "ref_particle.png").convert("L"), dtype=np.float32)
im_rv = np.array(Image.open(refs_dir / "ref_pit.png").convert("L"), dtype=np.float32)
im_rs = np.array(Image.open(refs_dir / "ref_scratch.png").convert("L"), dtype=np.float32)
im_rb = np.array(Image.open(refs_dir / "ref_burn.png").convert("L"), dtype=np.float32)
m_rp, bg_rp = segment_sem(im_rp)
m_rv, bg_rv = segment_sem(im_rv)
m_rs, bg_rs = segment_sem(im_rs)
m_rb, bg_rb = segment_sem(im_rb)

vec_part = shading_dipole_vector(im_rp, m_rp, bg_rp)
vec_pit = shading_dipole_vector(im_rv, m_rv, bg_rv)
relief_axis = vec_pit - vec_part
relief_axis = relief_axis / (np.linalg.norm(relief_axis) + 1e-9)
relief_mid = 0.5 * float(np.dot(vec_part + vec_pit, relief_axis))

ref_scr_asp, _, ref_scr_span, _, _ = mask_geometry(m_rs)
scr_asp_thr = max(3.2, 0.33 * ref_scr_asp)
scr_span_thr = max(250.0, 0.52 * ref_scr_span)

ref_burn_drop, ref_burn_br = burn_signature(im_rb, m_rb, bg_rb)
burn_drop_thr = 0.80 * ref_burn_drop
burn_br_thr = max(0.01, ref_burn_br + 0.01)

clean_ids = []
crack_ids = []
crack_orientations = {}
scratch_ids = []
scratch_orientations = {}
burn_ids = []
burn_centroids = {}
micro_ids = []
micro_centroids = {}
mod_particle_ids = []
mod_pit_ids = []
critical_ids = []
critical_relief = {}
critical_centroids = {}
critical_areas = {}

for p in img_paths:
    die_id = p.stem
    im = np.array(Image.open(p).convert("L"), dtype=np.float32)

    mask, bg = segment_sem(im)
    area = int(mask.sum())

    c_score, c_ang, c_width = detect_through_crack(im)
    if c_score >= 3.0 and c_width <= 8.0:
        crack_ids.append(die_id)
        crack_orientations[die_id] = c_ang
        continue

    if area == 0:
        clean_ids.append(die_id)
        continue

    asp, ang, span, cx, cy = mask_geometry(mask)
    if asp >= scr_asp_thr and span >= scr_span_thr:
        scratch_ids.append(die_id)
        scratch_orientations[die_id] = round(ang, 2)
        continue

    centroid = [round(cx, 2), round(cy, 2)]
    mdrop, br_f = burn_signature(im, mask, bg)
    if area >= 1000 and mdrop >= burn_drop_thr and br_f <= burn_br_thr:
        burn_ids.append(die_id)
        burn_centroids[die_id] = centroid
        continue

    if area < 1000:
        micro_ids.append(die_id)
        micro_centroids[die_id] = centroid
    elif area <= 10000:
        proj = float(np.dot(shading_dipole_vector(im, mask, bg), relief_axis))
        if proj >= relief_mid:
            mod_pit_ids.append(die_id)
        else:
            mod_particle_ids.append(die_id)
    else:
        critical_ids.append(die_id)
        proj = float(np.dot(shading_dipole_vector(im, mask, bg), relief_axis))
        rel = "pit" if proj >= relief_mid else "particle"
        critical_relief[die_id] = rel
        if rel == "particle":
            pmask = segment_particle_body(im)
            if pmask.sum() >= 5000:
                py, px = np.where(pmask)
                critical_centroids[die_id] = [round(float(px.mean()), 2), round(float(py.mean()), 2)]
                critical_areas[die_id] = int(pmask.sum())
            else:
                critical_centroids[die_id] = centroid
                critical_areas[die_id] = area
        else:
            critical_centroids[die_id] = centroid
            critical_areas[die_id] = area

crit_ranked = sorted(critical_areas.items(), key=lambda kv: -kv[1])
top3_crit = [k for k, _ in crit_ranked[:3]]
largest_id, largest_area = crit_ranked[0]
largest_centroid = critical_centroids[largest_id]

answer = {
    "clean_die_ids": sorted(clean_ids),
    "through_crack_die_ids": sorted(crack_ids),
    "through_crack_orientations_deg": {k: crack_orientations[k] for k in sorted(crack_orientations)},
    "surface_scratch_die_ids": sorted(scratch_ids),
    "surface_scratch_orientations_deg": {k: scratch_orientations[k] for k in sorted(scratch_orientations)},
    "charred_burn_die_ids": sorted(burn_ids),
    "charred_burn_centroids_xy": {k: burn_centroids[k] for k in sorted(burn_centroids)},
    "micro_defect_die_ids": sorted(micro_ids),
    "micro_defect_centroids_xy": {k: micro_centroids[k] for k in sorted(micro_centroids)},
    "moderate_particle_die_ids": sorted(mod_particle_ids),
    "moderate_pit_die_ids": sorted(mod_pit_ids),
    "critical_reject_ids": sorted(critical_ids),
    "critical_reject_relief": {k: critical_relief[k] for k in sorted(critical_relief)},
    "critical_reject_centroids_xy": {k: critical_centroids[k] for k in sorted(critical_centroids)},
    "top3_critical_die_ids_descending": top3_crit,
    "total_defective_dies": len(img_paths) - len(clean_ids),
    "largest_defect_die_id": largest_id,
    "largest_defect_area_px": int(largest_area),
    "largest_defect_centroid_xy": largest_centroid,
    "critical_group_mean_area_px": round(float(np.mean(list(critical_areas.values()))), 2),
}

out_path = Path("/workspace/answer.json")
out_path.write_text(json.dumps(answer, indent=2) + "\n", encoding="utf-8")
print(
    f"Wrote {out_path}: clean={len(clean_ids)}, crack={len(crack_ids)}, scratch={len(scratch_ids)}, "
    f"burn={len(burn_ids)}, micro={len(micro_ids)}, mod_p={len(mod_particle_ids)}, mod_v={len(mod_pit_ids)}, "
    f"crit={len(critical_ids)}, top3={top3_crit}, largest={largest_id} ({largest_area} px)"
)
PY
