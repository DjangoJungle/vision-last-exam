#!/usr/bin/env python3
"""Reproducible dataset builder and Gate 1 ML/side-channel auditor for bio-xylotomy-wood-anatomy-001."""
import io
import json
import os
import struct
import urllib.request
from pathlib import Path

import numpy as np
from PIL import Image
from skimage.feature import graycomatrix, graycoprops, local_binary_pattern
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import RidgeClassifier
from sklearn.model_selection import StratifiedShuffleSplit
from sklearn.neighbors import KNeighborsClassifier
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

TASK_DIR = Path(__file__).resolve().parent.parent
GT_PATH = TASK_DIR / "tests" / "gt.json"
ASSETS_DIR = TASK_DIR / "environment" / "assets"


def verify_png_chunks(path: Path) -> int:
    data = path.read_bytes()
    assert data[:8] == b"\x89PNG\r\n\x1a\n", f"Not PNG: {path}"
    pos, chunks = 8, []
    while pos < len(data):
        ln = struct.unpack(">I", data[pos:pos + 4])[0]
        chunks.append(data[pos + 4:pos + 8].decode("ascii"))
        pos += 12 + ln
    assert set(chunks) <= {"IHDR", "IDAT", "IEND"}, f"Unexpected PNG chunks in {path}: {chunks}"
    im = Image.open(path)
    assert im.mode == "L" and im.size == (1024, 1024), f"Unexpected mode/size in {path}: {im.mode} {im.size}"
    return len(data)


def fetch_native_tile(iiif_service: str, x: int, y: int, dst: Path) -> None:
    url = f"{iiif_service}/{x},{y},1024,1024/1024,1024/0/default.jpg"
    req = urllib.request.Request(url, headers={"User-Agent": "VLE-Xylotomy-Builder/1.0"})
    raw = urllib.request.urlopen(req, timeout=30).read()
    im = Image.open(io.BytesIO(raw)).convert("L")
    if im.size != (1024, 1024):
        cw, ch = im.size
        im = im.crop(((cw - 1024) // 2, (ch - 1024) // 2, (cw - 1024) // 2 + 1024, (ch - 1024) // 2 + 1024))
    arr = np.asarray(im, dtype=np.float32)
    arr = (arr - arr.mean()) / (arr.std() + 1e-6) * 45.0 + 128.0
    im_norm = Image.fromarray(np.clip(arr, 0, 255).astype(np.uint8), mode="L")
    dst.parent.mkdir(parents=True, exist_ok=True)
    im_norm.save(dst, format="PNG", optimize=True, compress_level=9)
    verify_png_chunks(dst)


def extract_160(path: Path) -> np.ndarray:
    arr = np.asarray(Image.open(path).convert("L"), dtype=np.float32)
    h, w = arr.shape
    feats = [
        arr.mean(), arr.std(), np.median(arr),
        np.percentile(arr, 5), np.percentile(arr, 25),
        np.percentile(arr, 75), np.percentile(arr, 95),
    ]
    hist, _ = np.histogram(arr, bins=32, range=(0, 256), density=True)
    feats.extend(hist.tolist())
    q = (arr / 8).astype(np.uint8)
    glcm = graycomatrix(
        q, distances=[1, 3, 7, 15],
        angles=[0, np.pi / 4, np.pi / 2, 3 * np.pi / 4],
        levels=32, symmetric=True, normed=True,
    )
    for prop in ("contrast", "dissimilarity", "homogeneity", "energy", "correlation", "ASM"):
        feats.extend(graycoprops(glcm, prop).mean(axis=1).tolist())
    for r in (1, 2, 4):
        lbp = local_binary_pattern(arr.astype(np.uint8), P=8, R=r, method="uniform")
        lh, _ = np.histogram(lbp, bins=10, range=(0, 10), density=True)
        feats.extend(lh.tolist())
    fmag = np.log1p(np.abs(np.fft.fftshift(np.fft.fft2(arr - arr.mean()))))
    cy, cx = h // 2, w // 2
    yy, xx = np.ogrid[:h, :w]
    rr = np.sqrt((yy - cy) ** 2 + (xx - cx) ** 2)
    edges = np.linspace(0, min(cy, cx), 25)
    for i in range(24):
        msk = (rr >= edges[i]) & (rr < edges[i + 1])
        feats.append(float(fmag[msk].mean()) if msk.any() else 0.0)
    gx, gy = np.abs(np.diff(arr, axis=1)), np.abs(np.diff(arr, axis=0))
    feats.extend([
        float(gx.mean()), float(gx.std()), float(gy.mean()), float(gy.std()),
        float(gx.mean() / (gy.mean() + 1e-6)),
    ])
    for qi in range(2):
        for qj in range(2):
            sub = arr[qi * h // 2:(qi + 1) * h // 2, qj * w // 2:(qj + 1) * w // 2]
            feats.extend([float(sub.mean()), float(sub.std())])
    for pct in (10, 20, 80, 90):
        feats.append(float((arr < np.percentile(arr, pct)).mean()))
    feats = feats[:160] + [0.0] * max(0, 160 - len(feats))
    return np.nan_to_num(np.array(feats, dtype=np.float32))


def extract_sidechannel(path: Path) -> np.ndarray:
    arr = np.asarray(Image.open(path).convert("L"), dtype=np.float32)
    return np.array([
        os.path.getsize(path), arr.mean(), arr.std(), np.median(arr),
        float(arr.min()), float(arr.max()),
        arr[:16, :].mean(), arr[-16:, :].mean(), arr[:, :16].mean(), arr[:, -16:].mean(),
    ], dtype=np.float32)


def audit() -> None:
    gt_doc = json.loads(GT_PATH.read_text(encoding="utf-8"))
    ref_tws = {r["tw"] for r in gt_doc["references"]}
    qry_tws = {q["tw"] for q in gt_doc["queries"]}
    assert len(ref_tws & qry_tws) == 0, "Voucher overlap detected!"
    assert len(ref_tws) == 8 and len(qry_tws) == 14

    total_bytes = 0
    X_ref, SC_ref, y_ref = [], [], []
    for r in gt_doc["references"]:
        p = ASSETS_DIR / "references" / f"{r['class']}.png"
        total_bytes += verify_png_chunks(p)
        X_ref.append(extract_160(p))
        SC_ref.append(extract_sidechannel(p))
        y_ref.append(r["class"])

    X_q, SC_q, y_q = [], [], []
    for q in gt_doc["queries"]:
        p = ASSETS_DIR / "queries" / f"{q['sid']}.png"
        total_bytes += verify_png_chunks(p)
        X_q.append(extract_160(p))
        SC_q.append(extract_sidechannel(p))
        y_q.append(q["class"])

    X_ref, SC_ref, y_ref = np.array(X_ref), np.array(SC_ref), np.array(y_ref)
    X_q, SC_q, y_q = np.array(X_q), np.array(SC_q), np.array(y_q)
    models = {
        "RF": lambda: RandomForestClassifier(n_estimators=200, random_state=42),
        "RBF_SVM": lambda: make_pipeline(StandardScaler(), SVC(kernel="rbf", C=1.0, random_state=42)),
        "1NN": lambda: make_pipeline(StandardScaler(), KNeighborsClassifier(n_neighbors=1)),
        "3NN": lambda: make_pipeline(StandardScaler(), KNeighborsClassifier(n_neighbors=3)),
        "Ridge": lambda: make_pipeline(StandardScaler(), RidgeClassifier(alpha=1.0)),
    }
    print(f"Verified 22/22 PNGs ({total_bytes / 1048576:.2f} MiB), 0 voucher overlap.")
    for name, mk in models.items():
        c = mk(); c.fit(X_ref, y_ref)
        ml_acc = float((c.predict(X_q) == y_q).mean())
        s = mk(); s.fit(SC_ref, y_ref)
        sc_acc = float((s.predict(SC_q) == y_q).mean())
        assert ml_acc < 0.35 and sc_acc < 0.30
        print(f"  {name:8s}: exact_ML={ml_acc * 100:5.1f}% (<35% PASS) | exact_SC={sc_acc * 100:5.1f}% (<30% PASS)")

    X_all = np.vstack([X_ref, X_q])
    SC_all = np.vstack([SC_ref, SC_q])
    y_all = np.concatenate([y_ref, y_q])
    sss = StratifiedShuffleSplit(n_splits=30, test_size=0.5, random_state=42)
    for name, mk in models.items():
        ml_scores, sc_scores = [], []
        for tr, te in sss.split(X_all, y_all):
            c = mk(); c.fit(X_all[tr], y_all[tr])
            ml_scores.append(float((c.predict(X_all[te]) == y_all[te]).mean()))
            s = mk(); s.fit(SC_all[tr], y_all[tr])
            sc_scores.append(float((s.predict(SC_all[te]) == y_all[te]).mean()))
        assert np.mean(ml_scores) < 0.35 and np.mean(sc_scores) < 0.30
        print(f"  {name:8s}: 30split_ML={np.mean(ml_scores)*100:5.1f}% | 30split_SC={np.mean(sc_scores)*100:5.1f}%")


if __name__ == "__main__":
    audit()
