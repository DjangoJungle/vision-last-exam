#!/usr/bin/env python3
"""Reproducible non-VLM classical CV baseline for bio-diatom-nitzschia-001.

Evaluates 1-NN, Linear SVM, RBF SVM, and Logistic Regression on morphometric
(calibrated length, width, aspect ratio, 7-station width profile), 1D FFT
transapical frequency spectrum, and oriented gradient (HOG) features trained on
the 20 RA/IDF references and evaluated on the 24 LBG/PACA/LAR blind specimens.
"""

from __future__ import annotations

import json
from pathlib import Path
import cv2
import numpy as np
from PIL import Image
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

TASK_DIR = Path(__file__).resolve().parents[1]
TARGET_PX_PER_UM = 12.0


def extract_features(img_path: Path) -> np.ndarray:
    arr = np.asarray(Image.open(img_path).convert("L"), dtype=np.float32)
    h, w = arr.shape
    arr_n = (arr - arr.mean()) / (arr.std() + 1e-6)
    feats = [h / TARGET_PX_PER_UM, w / TARGET_PX_PER_UM, h / max(w, 1.0)]

    y0, y1 = int(0.2 * h), int(0.8 * h)
    strip_l = arr_n[y0:y1, max(0, int(0.15 * w)):max(1, int(0.45 * w))].mean(axis=1)
    strip_r = arr_n[y0:y1, max(0, int(0.55 * w)):max(1, int(0.85 * w))].mean(axis=1)
    nfft = 512
    spec = np.abs(np.fft.rfft(strip_l - strip_l.mean(), n=nfft)) + np.abs(
        np.fft.rfft(strip_r - strip_r.mean(), n=nfft)
    )
    freqs = np.fft.rfftfreq(nfft, d=1.0 / TARGET_PX_PER_UM) * 10.0
    band = (freqs >= 6.0) & (freqs <= 28.0)
    feats.append(float(freqs[band][np.argmax(spec[band])]) if np.any(band) else 0.0)
    for b0 in range(6, 26, 2):
        bm = (freqs >= b0) & (freqs < b0 + 2)
        feats.append(float(spec[bm].mean() / (spec[band].sum() + 1e-6)))

    can = cv2.resize(arr_n, (48, 224), interpolation=cv2.INTER_AREA)
    gx = cv2.Sobel(can, cv2.CV_32F, 1, 0, ksize=3)
    gy = cv2.Sobel(can, cv2.CV_32F, 0, 1, ksize=3)
    hist_ang, _ = np.histogram(
        np.arctan2(gy, gx), bins=8, range=(-np.pi, np.pi), weights=np.hypot(gx, gy)
    )
    feats.extend((hist_ang / (hist_ang.sum() + 1e-6)).tolist())

    bw = (arr < np.percentile(arr, 35)).astype(np.float32)
    for frac in [0.05, 0.15, 0.30, 0.50, 0.70, 0.85, 0.95]:
        xs = np.where(bw[min(h - 1, int(frac * h)), :] > 0)[0]
        feats.append(float((xs[-1] - xs[0]) / max(w, 1.0)) if len(xs) > 1 else 0.0)
    return np.array(feats, dtype=np.float32)


def main() -> None:
    gt = json.loads((TASK_DIR / "tests/gt.json").read_text())["species_by_specimen"]
    ref_dir = TASK_DIR / "environment/assets/references"
    qry_dir = TASK_DIR / "environment/assets/specimens"

    ref_paths = sorted(ref_dir.glob("*.png"))
    x_ref = np.stack([extract_features(p) for p in ref_paths])
    y_ref = [p.stem.rsplit("_ref", 1)[0] for p in ref_paths]

    q_ids = sorted(gt.keys())
    x_qry = np.stack([extract_features(qry_dir / f"{qid}.png") for qid in q_ids])
    y_qry = [gt[qid] for qid in q_ids]

    scaler = StandardScaler().fit(x_ref)
    xr, xq = scaler.transform(x_ref), scaler.transform(x_qry)

    models = [
        ("1-NN", KNeighborsClassifier(n_neighbors=1)),
        ("Linear SVM", SVC(kernel="linear", C=1.0)),
        ("RBF SVM", SVC(kernel="rbf", C=1.0)),
        ("Logistic Regression", LogisticRegression(max_iter=1000)),
    ]
    for name, clf in models:
        clf.fit(xr, y_ref)
        preds = clf.predict(xq)
        correct = sum(p == t for p, t in zip(preds, y_qry))
        print(f"{name:20s}: {correct:2d}/{len(y_qry)} ({100.0 * correct / len(y_qry):5.1f}%) -> reward=0")


if __name__ == "__main__":
    main()
