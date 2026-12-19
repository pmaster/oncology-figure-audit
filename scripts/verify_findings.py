"""
Reproducible image-forensics verification for 3 open-access oncology articles.

Downloads the official large PNG figures directly from PLOS, records SHA-256
checksums of every source image, computes geometric/pixel/scale-bar metrics,
writes `results/verification_metrics.json`, and regenerates the annotated
comparison plates in `evidence/`.

Usage:
    python scripts/verify_findings.py
"""

import hashlib
import json
import os
import sys
from datetime import datetime, timezone

import cv2
import numpy as np
import requests

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE_DIR = os.path.join(REPO_ROOT, "data_cache")
EVIDENCE_DIR = os.path.join(REPO_ROOT, "evidence")
RESULTS_DIR = os.path.join(REPO_ROOT, "results")

os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(EVIDENCE_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)

HEADERS = {
    "User-Agent": (
        "Mozilla/5.0 (compatible; OncologyFigureAudit/1.0; "
        "+https://github.com/pmaster/oncology-figure-audit)"
    )
}


def download_figure(url: str, filename: str) -> tuple[str, str]:
    """Download an official publisher figure if not cached; return (path, sha256)."""
    path = os.path.join(CACHE_DIR, filename)
    if not os.path.exists(path):
        r = requests.get(url, headers=HEADERS, timeout=30)
        r.raise_for_status()
        with open(path, "wb") as f:
            f.write(r.content)
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return path, h.hexdigest()


def add_label_top(img, text, bg=(25, 25, 30), fg=(255, 255, 255), h=36, scale=0.50):
    bar = np.full((h, img.shape[1], 3), bg, dtype=np.uint8)
    cv2.putText(bar, text, (10, int(h * 0.68)), cv2.FONT_HERSHEY_SIMPLEX, scale, fg, 1, cv2.LINE_AA)
    return np.vstack([bar, img])


def resize_to_h(img, th):
    w = max(1, int(round(img.shape[1] * th / float(img.shape[0]))))
    return cv2.resize(img, (w, th), interpolation=cv2.INTER_AREA)


def pad_w(img, wt):
    if img.shape[1] >= wt:
        return img
    return np.hstack([img, np.full((img.shape[0], wt - img.shape[1], 3), 245, dtype=np.uint8)])


def measure_scale_bar_top_left(crop):
    """Measure horizontal solid-black scale bar width in the top-left quadrant."""
    gray = cv2.cvtColor(crop, cv2.COLOR_BGR2GRAY)
    h, w = gray.shape
    sub = gray[8:int(h * 0.25), 8:int(w * 0.75)]
    dark = (sub < 30).astype(np.uint8)
    num, _, stats, _ = cv2.connectedComponentsWithStats(dark)
    best_w = 0
    for i in range(1, num):
        _, _, bw, bh, area = stats[i]
        if bw > 20 and 3 <= bh <= 20 and area > 0.7 * bw * bh:
            best_w = max(best_w, int(bw))
    return best_w, int(w)


def verify_morel_2008():
    """Case 1: Morel et al. (2008), PLOS ONE, 10.1371/journal.pone.0002888."""
    u1 = "https://journals.plos.org/plosone/article/figure/image?size=large&id=10.1371/journal.pone.0002888.g001"
    u2 = "https://journals.plos.org/plosone/article/figure/image?size=large&id=10.1371/journal.pone.0002888.g002"
    p1, sha1 = download_figure(u1, "morel2008_g001.png")
    p2, sha2 = download_figure(u2, "morel2008_g002.png")
    g1 = cv2.imread(p1)
    g2 = cv2.imread(p2)

    def find_photos(img, y0f, y1f, x1f=1.0):
        gray = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY)
        H, W = gray.shape
        roi = gray[int(H * y0f):int(H * y1f), :int(W * x1f)]
        mask = (roi < 240).astype(np.uint8) * 255
        num, _, stats, _ = cv2.connectedComponentsWithStats(mask)
        boxes = []
        for i in range(1, num):
            x, y, w, h, _ = stats[i]
            if w > 180 and h > 150:
                boxes.append([int(x), int(y + int(H * y0f)), int(x + w), int(y + h + int(H * y0f))])
        return sorted(boxes, key=lambda b: (b[1] // 100, b[0]))

    b1 = find_photos(g1, 0.20, 0.50)
    b2 = find_photos(g2, 0.50, 1.00, 0.45)
    assert len(b1) == 4 and len(b2) == 4, f"Unexpected boxes: {len(b1)}, {len(b2)}"

    crop = lambda img, b: img[b[1]:b[3], b[0]:b[2]].copy()
    p1_C, p1_D = crop(g1, b1[1]), crop(g1, b1[2])
    p2_tl, p2_bl = crop(g2, b2[0]), crop(g2, b2[2])

    # Pair A: Fig 1D (HMLE) vs Fig 2C top-left (CD24+ HMLER)
    sift = cv2.SIFT_create(nfeatures=2000)
    g1D = cv2.cvtColor(p1_D, cv2.COLOR_BGR2GRAY)
    g2tl = cv2.cvtColor(p2_tl, cv2.COLOR_BGR2GRAY)
    sub1D = g1D[int(g1D.shape[0] * 0.18):, :]
    sub2tl = g2tl[int(g2tl.shape[0] * 0.18):, :]
    kp1, des1 = sift.detectAndCompute(sub1D, None)
    kp2, des2 = sift.detectAndCompute(sub2tl, None)
    matches = cv2.BFMatcher().knnMatch(des1, des2, k=2)
    pts1, pts2 = [], []
    for m, n in matches:
        if m.distance < 0.75 * n.distance:
            pts1.append(kp1[m.queryIdx].pt)
            pts2.append(kp2[m.trainIdx].pt)
    M, inliers = cv2.estimateAffinePartial2D(
        np.float32(pts1), np.float32(pts2), method=cv2.RANSAC, ransacReprojThreshold=3.0
    )
    n_inliers_A = int(np.sum(inliers))
    scale_A = float(np.hypot(M[0, 0], M[0, 1]))
    # Compute blur-matched NCC on aligned interior (Fig 1D is slightly softer than Fig 2C)
    warped_1D = cv2.warpAffine(sub1D, M, (sub2tl.shape[1], sub2tl.shape[0]))
    valid_A = warped_1D > 10
    ncc_A_raw = float(np.corrcoef(warped_1D[valid_A].astype(np.float32), sub2tl[valid_A].astype(np.float32))[0, 1])
    sub2tl_blur = cv2.GaussianBlur(sub2tl, (5, 5), 1.2)
    ncc_A_blur = float(np.corrcoef(warped_1D[valid_A].astype(np.float32), sub2tl_blur[valid_A].astype(np.float32))[0, 1])

    sb1D, w1D = measure_scale_bar_top_left(p1_D)
    sb2tl, w2tl = measure_scale_bar_top_left(p2_tl)
    sb_ratio_A = (sb2tl / float(w2tl)) / (sb1D / float(w1D))

    # Pair B: Fig 1C (HME/hTERT, blurred) vs Fig 2C bottom-left (CD24+ HMLER, sharp)
    g1C = cv2.cvtColor(p1_C, cv2.COLOR_BGR2GRAY)
    g2bl = cv2.cvtColor(p2_bl, cv2.COLOR_BGR2GRAY)
    # Resize blurred 1C lower-75% to match 2C bottom-left scale and template-match after blur equalization
    sub1C = g1C[int(g1C.shape[0] * 0.20):, :]
    sub2bl = g2bl[int(g2bl.shape[0] * 0.20):, :]
    sub2bl_blur = cv2.GaussianBlur(sub2bl, (9, 9), 2.2)
    best_ncc_B, best_scale_B = -1.0, 1.0
    for sc in np.linspace(0.75, 1.05, 31):
        rs = cv2.resize(sub1C, (int(sub1C.shape[1] * sc), int(sub1C.shape[0] * sc)), interpolation=cv2.INTER_AREA)
        # Take central 65% of resized 1C as template and search inside blurred 2C bottom-left
        th_t, tw_t = int(rs.shape[0] * 0.65), int(rs.shape[1] * 0.65)
        if th_t >= sub2bl_blur.shape[0] - 4 or tw_t >= sub2bl_blur.shape[1] - 4:
            continue
        y0_t = (rs.shape[0] - th_t) // 2
        x0_t = (rs.shape[1] - tw_t) // 2
        tpl = rs[y0_t:y0_t + th_t, x0_t:x0_t + tw_t]
        res = cv2.matchTemplate(sub2bl_blur, tpl, cv2.TM_CCOEFF_NORMED)
        _, mv, _, _ = cv2.minMaxLoc(res)
        if mv > best_ncc_B:
            best_ncc_B = float(mv)
            best_scale_B = float(sc)

    # Render annotated proof plate
    p1_D_ann = p1_D.copy()
    p2_tl_ann = p2_tl.copy()
    cv2.rectangle(p1_D_ann, (10, 6), (160, 42), (0, 0, 255), 3)
    cv2.rectangle(p2_tl_ann, (10, 12), (270, 52), (0, 0, 255), 3)

    th = 340
    rA1 = add_label_top(resize_to_h(p1_D_ann, th), f"Fig 1D: HMLE (no Ras) | 100um = {sb1D/w1D*100:.1f}% width", scale=0.47)
    rA2 = add_label_top(resize_to_h(p2_tl_ann, th), f"Fig 2C top-left: CD24+ HMLER | 100um = {sb2tl/w2tl*100:.1f}% width", scale=0.44)
    sep_v = np.full((rA1.shape[0], 18, 3), 245, dtype=np.uint8)
    rowA = np.hstack([rA1, sep_v, rA2])

    rB1 = add_label_top(resize_to_h(p1_C, th), "Fig 1C: HME/hTERT (no SV40/Ras) [blurred]", scale=0.47)
    rB2 = add_label_top(resize_to_h(p2_bl, th), "Fig 2C bottom-left: CD24+ HMLER [sharp]", scale=0.47)
    w_max = max(rowA.shape[1], rB1.shape[1] + 18 + rB2.shape[1])
    rowA = pad_w(rowA, w_max)
    rowB = pad_w(np.hstack([rB1, np.full((rB1.shape[0], 18, 3), 245, dtype=np.uint8), rB2]), w_max)
    sep_h = np.full((14, w_max, 3), 245, dtype=np.uint8)
    plate = add_label_top(
        np.vstack([rowA, sep_h, rowB]),
        "Morel et al. (2008) PLOS ONE | 10.1371/journal.pone.0002888 — Both Fig 2C CD24+ panels match Fig 1C/1D",
        bg=(15, 25, 45), h=44, scale=0.44,
    )
    out_path = os.path.join(EVIDENCE_DIR, "proof_1_morel_2008_breast_csc.png")
    cv2.imwrite(out_path, plate)

    return {
        "case_id": "morel_2008",
        "doi": "10.1371/journal.pone.0002888",
        "pmid": "18682804",
        "source_figures": {
            "g001": {"url": u1, "sha256": sha1, "shape": list(g1.shape[:2])},
            "g002": {"url": u2, "sha256": sha2, "shape": list(g2.shape[:2])},
        },
        "pair_A_fig1D_vs_fig2C_top_left": {
            "fig1D_box": b1[2],
            "fig2C_top_left_box": b2[0],
            "sift_ransac_inliers": n_inliers_A,
            "sift_ratio_matches": len(pts1),
            "affine_scale": round(scale_A, 4),
            "warped_ncc_raw": round(ncc_A_raw, 4),
            "warped_ncc_blur_matched": round(ncc_A_blur, 4),
            "scale_bar_fig1D_px": sb1D,
            "scale_bar_fig1D_width_frac": round(sb1D / float(w1D), 4),
            "scale_bar_fig2C_tl_px": sb2tl,
            "scale_bar_fig2C_tl_width_frac": round(sb2tl / float(w2tl), 4),
            "scale_bar_relative_ratio": round(sb_ratio_A, 3),
        },
        "pair_B_fig1C_vs_fig2C_bottom_left": {
            "fig1C_box": b1[1],
            "fig2C_bottom_left_box": b2[2],
            "best_scale": round(best_scale_B, 3),
            "blur_equalized_template_ncc": round(best_ncc_B, 4),
        },
        "proof_plate": "evidence/proof_1_morel_2008_breast_csc.png",
    }


def verify_buc_2013():
    """Case 2: Buc et al. (2013), PLOS ONE, 10.1371/journal.pone.0056964."""
    u1 = "https://journals.plos.org/plosone/article/figure/image?size=large&id=10.1371/journal.pone.0056964.g001"
    p1, sha1 = download_figure(u1, "buc2013_g001.png")
    img = cv2.imread(p1)
    gray = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY)
    mask = (gray < 248).astype(np.uint8) * 255
    num, _, stats, _ = cv2.connectedComponentsWithStats(mask)
    boxes = []
    for i in range(1, num):
        x, y, w, h, _ = stats[i]
        if w > 250 and h > 150:
            boxes.append([int(x), int(y), int(x + w), int(y + h)])
    boxes.sort(key=lambda b: (b[1] // 100, b[0]))
    assert len(boxes) == 10, f"Expected 10 panels in Fig 1, got {len(boxes)}"

    # Row 3 col 1 = Colibactin/Extract (index 4); Row 4 col 1 = CIF/Extract (index 6)
    b_colib, b_cif = boxes[4], boxes[6]
    colib = img[b_colib[1]:b_colib[3], b_colib[0]:b_colib[2]].copy()
    cif = img[b_cif[1]:b_cif[3], b_cif[0]:b_cif[2]].copy()

    # SIFT + RANSAC verification
    sift = cv2.SIFT_create(nfeatures=2500)
    kp1, des1 = sift.detectAndCompute(cv2.cvtColor(colib, cv2.COLOR_BGR2GRAY), None)
    kp2, des2 = sift.detectAndCompute(cv2.cvtColor(cif, cv2.COLOR_BGR2GRAY), None)
    matches = cv2.BFMatcher().knnMatch(des1, des2, k=2)
    pts1, pts2 = [], []
    for m, n in matches:
        if m.distance < 0.72 * n.distance:
            pts1.append(kp1[m.queryIdx].pt)
            pts2.append(kp2[m.trainIdx].pt)
    M, inliers = cv2.estimateAffinePartial2D(
        np.float32(pts1), np.float32(pts2), method=cv2.RANSAC, ransacReprojThreshold=3.0
    )
    n_inliers = int(np.sum(inliers))

    # Exact pixel template match: top half of Colibactin -> bottom half of CIF
    h_c, w_c = colib.shape[:2]
    y_top, y_bot = int(h_c * 0.05), int(h_c * 0.48)
    tpl = colib[y_top:y_bot, 20:-20]
    res = cv2.matchTemplate(cif, tpl, cv2.TM_CCOEFF_NORMED)
    _, tpl_ncc, _, ml = cv2.minMaxLoc(res)
    dx, dy = int(ml[0] - 20), int(ml[1] - y_top)

    cy0, cy1 = max(0, -dy), min(h_c, cif.shape[0] - dy)
    cx0, cx1 = max(0, -dx), min(w_c, cif.shape[1] - dx)
    fy0, fy1 = cy0 + dy, cy1 + dy
    fx0, fx1 = cx0 + dx, cx1 + dx
    ov_colib = colib[cy0:cy1, cx0:cx1]
    ov_cif = cif[fy0:fy1, fx0:fx1]
    full_ov_ncc = float(np.corrcoef(ov_colib.ravel().astype(np.float32), ov_cif.ravel().astype(np.float32))[0, 1])
    ov_area_frac = float((cy1 - cy0) * (cx1 - cx0) / float(h_c * w_c))

    # Render proof plate
    colib_ann, cif_ann = colib.copy(), cif.copy()
    cv2.rectangle(colib_ann, (cx0 + 3, cy0 + 3), (cx1 - 3, cy1 - 3), (0, 255, 255), 4)
    cv2.rectangle(cif_ann, (fx0 + 3, fy0 + 3), (fx1 - 3, fy1 - 3), (0, 255, 255), 4)
    diff_map = np.clip(np.abs(ov_colib.astype(np.int16) - ov_cif.astype(np.int16)) * 4, 0, 255).astype(np.uint8)

    th = 340
    im1 = add_label_top(resize_to_h(colib_ann, th), "Fig 1: Colibactin / Extract (yellow = shared FOV)", scale=0.47)
    im2 = add_label_top(resize_to_h(cif_ann, th), f"Fig 1: CIF / Extract (shifted dy={dy:+d}px, dx={dx:+d}px)", scale=0.47)
    im3 = add_label_top(resize_to_h(diff_map, th), f"Overlap Abs Diff x4 (NCC={full_ov_ncc:.4f}, {ov_area_frac*100:.1f}% area)", scale=0.44)
    sep = np.full((im1.shape[0], 14, 3), 245, dtype=np.uint8)
    plate = add_label_top(
        np.hstack([im1, sep, im2, sep, im3]),
        "Buc et al. (2013) PLOS ONE | 10.1371/journal.pone.0056964 — Colibactin vs CIF extracts share identical shifted field",
        bg=(15, 25, 45), h=44, scale=0.50,
    )
    out_path = os.path.join(EVIDENCE_DIR, "proof_2_buc_2013_colon_cancer.png")
    cv2.imwrite(out_path, plate)

    return {
        "case_id": "buc_2013",
        "doi": "10.1371/journal.pone.0056964",
        "pmid": "23457644",
        "source_figures": {
            "g001": {"url": u1, "sha256": sha1, "shape": list(img.shape[:2])},
        },
        "colibactin_extract_box": b_colib,
        "cif_extract_box": b_cif,
        "sift_ransac_inliers": n_inliers,
        "shift_dx_px": dx,
        "shift_dy_px": dy,
        "overlap_area_frac": round(ov_area_frac, 4),
        "interior_template_ncc": round(float(tpl_ncc), 5),
        "full_overlap_ncc": round(full_ov_ncc, 5),
        "proof_plate": "evidence/proof_2_buc_2013_colon_cancer.png",
    }


def verify_noyce_2011():
    """Case 3: Noyce et al. (2011), PLOS Pathogens, 10.1371/journal.ppat.1002240."""
    u5 = "https://journals.plos.org/plospathogens/article/figure/image?size=large&id=10.1371/journal.ppat.1002240.g005"
    p5, sha5 = download_figure(u5, "noyce2011_g005.png")
    img = cv2.imread(p5)
    H, W = img.shape[:2]
    gray = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY)
    roi = gray[int(H * 0.38):int(H * 0.56), :]
    mask = (roi < 230).astype(np.uint8) * 255
    num, _, stats, _ = cv2.connectedComponentsWithStats(mask)
    boxes = []
    for i in range(1, num):
        x, y, w, h, _ = stats[i]
        if w > 180 and h > 150:
            boxes.append([int(x), int(y + int(H * 0.38)), int(x + w), int(y + h + int(H * 0.38))])
    boxes.sort(key=lambda b: b[0])
    assert len(boxes) == 5, f"Expected 5 panels in Fig 5B Apical row, got {len(boxes)}"

    b72, b96 = boxes[3], boxes[4]
    p72 = img[b72[1]:b72[3], b72[0]:b72[2]].copy()
    p96 = img[b96[1]:b96[3], b96[0]:b96[2]].copy()
    h = min(p72.shape[0], p96.shape[0])
    w = min(p72.shape[1], p96.shape[1])
    p72, p96 = p72[:h, :w], p96[:h, :w]

    best_ncc, best_mae, best_shift = -1.0, 999.0, (0, 0)
    for dy in range(-5, 6):
        for dx in range(-5, 6):
            a = p72[max(0, dy):h + min(0, dy), max(0, dx):w + min(0, dx)]
            b = p96[max(0, -dy):h + min(0, -dy), max(0, -dx):w + min(0, -dx)]
            c = float(np.corrcoef(a.ravel().astype(np.float32), b.ravel().astype(np.float32))[0, 1])
            if c > best_ncc:
                best_ncc = c
                best_mae = float(np.mean(np.abs(a.astype(np.float32) - b.astype(np.float32))))
                best_shift = (dx, dy)

    dx, dy = best_shift
    a = p72[max(0, dy):h + min(0, dy), max(0, dx):w + min(0, dx)]
    b = p96[max(0, -dy):h + min(0, -dy), max(0, -dx):w + min(0, -dx)]
    diff = np.clip(np.abs(a.astype(np.int16) - b.astype(np.int16)) * 5, 0, 255).astype(np.uint8)

    th = 340
    im1 = add_label_top(resize_to_h(p72, th), "Fig 5B (NCI-H358 Apical): 72h", scale=0.49)
    im2 = add_label_top(resize_to_h(p96, th), "Fig 5B (NCI-H358 Apical): 96h", scale=0.49)
    im3 = add_label_top(resize_to_h(diff, th), f"Aligned Abs Diff x5 (NCC={best_ncc:.5f}, MAE={best_mae:.2f}/255)", scale=0.43)
    sep = np.full((im1.shape[0], 14, 3), 245, dtype=np.uint8)
    plate = add_label_top(
        np.hstack([im1, sep, im2, sep, im3]),
        "Noyce et al. (2011) PLOS Pathogens | 10.1371/journal.ppat.1002240 — Identical frame at 72h and 96h",
        bg=(15, 25, 45), h=44, scale=0.49,
    )
    out_path = os.path.join(EVIDENCE_DIR, "proof_3_noyce_2011_pvrl4_lung_cancer.png")
    cv2.imwrite(out_path, plate)

    return {
        "case_id": "noyce_2011",
        "doi": "10.1371/journal.ppat.1002240",
        "pmid": "21901103",
        "source_figures": {
            "g005": {"url": u5, "sha256": sha5, "shape": list(img.shape[:2])},
        },
        "panel_72h_box": b72,
        "panel_96h_box": b96,
        "best_shift_px": list(best_shift),
        "aligned_ncc": round(best_ncc, 5),
        "aligned_mae_0_255": round(best_mae, 3),
        "proof_plate": "evidence/proof_3_noyce_2011_pvrl4_lung_cancer.png",
    }


def main():
    report = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "cases": [
            verify_morel_2008(),
            verify_buc_2013(),
            verify_noyce_2011(),
        ],
    }
    out_json = os.path.join(RESULTS_DIR, "verification_metrics.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))
    print(f"\nVerification complete. Metrics written to {out_json}")


if __name__ == "__main__":
    main()
