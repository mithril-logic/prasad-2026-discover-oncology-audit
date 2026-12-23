#!/usr/bin/env python3
"""
Reproduce the Figure 6 colony-dish duplication analysis for:

  Kashyap A, Umar SM, Dev AJR, Manav N, Das P, Kumar S, Chethan R, Prasad CP.
  Exploring the efficacy of XAV939 and LF3 in targeting beta-catenin signalling
  in gallbladder cancer cell lines. Discover Oncology (2026) 17:977.
  doi:10.1007/s12672-026-04921-5

What it does
  1. Checks the SHA-256 of the source figure files in ../data.
  2. Crops the 12 colony-dish panels of Fig. 6 at fixed pixel boxes.
  3. Runs SIFT + Lowe ratio test + RANSAC similarity fit on every pair of panels,
     so the two flagged pairs can be compared with all other pairs.
  4. Aligns the flagged pairs with the estimated rotation/scale/translation and
     computes interior normalised cross-correlation (NCC) on a crystal-violet
     "stain" channel and on high-pass grayscale.
  5. Writes proof figures to ../figures and metrics to ../results/metrics.json.
  6. Checks the Fig. 5 Control panels (secondary observation) by ECC alignment.

Usage:  python scripts/reproduce_fig6.py [--check]
  --check  exit non-zero if any metric differs from results/expected_metrics.json
"""
import argparse
import hashlib
import itertools
import json
import os
import sys

import cv2
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data")
FIGS = os.path.join(ROOT, "figures")
RESULTS = os.path.join(ROOT, "results")

SOURCE_SHA256 = {
    "Fig6_full.png": "c5932c4476fcdb94e09355d62cd00691ecce66e0bae7d4ebf4237ae1e4cd7e1a",
    "Fig5_full.png": "f7be8f83a44a75dfef4fa9b2159d7fde9c4126bb87f3680f4e9b3c27d519ab10",
    "Fig6_PMC_lowres.jpg": "132958dd5f492f8368c5bee84322859fb867be3341f0c63e2fbfafa20bb012b2",
}

# Fig. 6 panel boxes (x, y, size) in the full-resolution PNG (1386 x 1802).
# Panel A = XAV939 half (top), panel B = LF3 half (bottom).
FIG6_PANELS = {
    "6A_OCUG1_Control": (33, 157, 266),
    "6A_OCUG1_35uM_XAV939": (325, 155, 266),
    "6A_OCUG1_45uM_XAV939": (626, 155, 268),
    "6A_NOZ_Control": (42, 537, 256),
    "6A_NOZ_35uM_XAV939": (345, 535, 248),
    "6A_NOZ_45uM_XAV939": (643, 541, 250),
    "6B_OCUG1_Control": (51, 1107, 274),
    "6B_OCUG1_40uM_LF3": (347, 1115, 260),
    "6B_OCUG1_50uM_LF3": (646, 1119, 250),
    "6B_NOZ_Control": (55, 1489, 266),
    "6B_NOZ_20uM_LF3": (367, 1500, 252),
    "6B_NOZ_30uM_LF3": (667, 1497, 260),
}

# Fig. 5 Control panel boxes (x, y, w, h) in the full-resolution PNG (1418 x 1676).
FIG5_CONTROLS = {
    "OCUG-1": {"5A_Control": (28, 71, 310, 291), "5B_Control": (35, 959, 316, 292)},
    "NOZ": {"5A_Control": (28, 423, 310, 194), "5B_Control": (35, 1308, 313, 199)},
}

FLAGGED = [
    ("6A_OCUG1_45uM_XAV939", "6B_OCUG1_50uM_LF3"),
    ("6A_OCUG1_Control", "6B_OCUG1_Control"),
]

# Matching parameters (OpenCV defaults unless stated)
SIFT_RATIO = 0.75          # Lowe ratio test
RANSAC_THRESH = 4.0        # px reprojection threshold for the similarity fit
RNG_SEED = 0
INTERIOR_RADIUS_FRAC = 0.85  # interior disk radius as fraction of half dish size
HP_SIGMA = 3.0             # Gaussian sigma for high-pass filter


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def crop_sq(img, box):
    x, y, s = box
    return img[y:y + s, x:x + s].copy()


def crop_rect(img, box):
    x, y, w, h = box
    return img[y:y + h, x:x + w].copy()


def sift_match(A, B):
    """SIFT + ratio test + RANSAC similarity (rotation, uniform scale, translation)
    mapping A coordinates to B coordinates."""
    cv2.setRNGSeed(RNG_SEED)
    sift = cv2.SIFT_create()
    ga = cv2.cvtColor(A, cv2.COLOR_BGR2GRAY)
    gb = cv2.cvtColor(B, cv2.COLOR_BGR2GRAY)
    ka, da = sift.detectAndCompute(ga, None)
    kb, db = sift.detectAndCompute(gb, None)
    if da is None or db is None:
        return {"good_matches": 0, "inliers": 0, "M": None}
    pairs = cv2.BFMatcher(cv2.NORM_L2).knnMatch(da, db, k=2)
    good = [p[0] for p in pairs if len(p) == 2 and p[0].distance < SIFT_RATIO * p[1].distance]
    if len(good) < 4:
        return {"good_matches": len(good), "inliers": 0, "M": None}
    pa = np.float32([ka[g.queryIdx].pt for g in good])
    pb = np.float32([kb[g.trainIdx].pt for g in good])
    M, inl = cv2.estimateAffinePartial2D(pa, pb, method=cv2.RANSAC,
                                         ransacReprojThreshold=RANSAC_THRESH)
    if M is None:
        return {"good_matches": len(good), "inliers": 0, "M": None}
    return {"good_matches": len(good), "inliers": int(inl.sum()), "M": M,
            "kp_a": len(ka), "kp_b": len(kb)}


def transform_params(M):
    rot = float(np.degrees(np.arctan2(M[1, 0], M[0, 0])))
    scale = float(np.hypot(M[0, 0], M[0, 1]))
    return rot, scale


def ncc(a, b, mask):
    a = a[mask].astype(np.float64)
    b = b[mask].astype(np.float64)
    a -= a.mean()
    b -= b.mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))


def stain_channel(img):
    """Crystal-violet stain channel: (B + R) / 2 - G. High where the purple
    stain is strong; largely cancels neutral grey lighting/shadow."""
    c = img.astype(np.float32)
    return (c[..., 0] + c[..., 2]) / 2.0 - c[..., 1]


def highpass(img):
    g = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY).astype(np.float32)
    return g - cv2.GaussianBlur(g, (0, 0), HP_SIGMA)


def align_A_into_B(A, B, M):
    h, w = B.shape[:2]
    Aw = cv2.warpAffine(A, M, (w, h), flags=cv2.INTER_LINEAR, borderValue=(255, 255, 255))
    valid = cv2.warpAffine(np.ones(A.shape[:2], np.float32), M, (w, h),
                           flags=cv2.INTER_NEAREST) > 0.5
    return Aw, valid


def interior_mask(shape, valid):
    h, w = shape[:2]
    yy, xx = np.mgrid[0:h, 0:w]
    r = INTERIOR_RADIUS_FRAC * min(h, w) / 2.0
    disk = ((yy - (h - 1) / 2.0) ** 2 + (xx - (w - 1) / 2.0) ** 2) < r * r
    return disk & valid


def alignment_metrics(A, B, M):
    Aw, valid = align_A_into_B(A, B, M)
    mask = interior_mask(B.shape, valid)
    gB = cv2.cvtColor(B, cv2.COLOR_BGR2GRAY).astype(np.float32)
    gA = cv2.cvtColor(Aw, cv2.COLOR_BGR2GRAY).astype(np.float32)
    return {
        "stain_channel_interior_ncc": round(ncc(stain_channel(Aw), stain_channel(B), mask), 4),
        "highpass_gray_interior_ncc": round(ncc(highpass(Aw), highpass(B), mask), 4),
        "raw_gray_interior_ncc": round(ncc(gA, gB, mask), 4),
        "interior_pixels": int(mask.sum()),
    }, Aw


def stain_display(img):
    s = stain_channel(img)
    lo, hi = np.percentile(s, 1), np.percentile(s, 99.5)
    return (255 - np.clip((s - lo) / (hi - lo) * 255, 0, 255)).astype(np.uint8)


def label(img, text, color=(0, 0, 0), scale=0.55, y=22, x=8):
    cv2.putText(img, text, (x, y), cv2.FONT_HERSHEY_SIMPLEX, scale, color, 1, cv2.LINE_AA)
    return img


def proof_strip(A, Aw, B, M, title_a, title_b, metrics, path):
    S = 320
    head = 96
    # stain-channel views
    sAw = cv2.warpAffine(stain_display(A).astype(np.float32), M, (B.shape[1], B.shape[0]),
                         flags=cv2.INTER_LINEAR, borderValue=255)
    sB = stain_display(B).astype(np.float32)
    n = 20
    chk = np.zeros_like(sB)
    for i in range(0, sB.shape[0], n):
        for j in range(0, sB.shape[1], n):
            src = sAw if ((i // n + j // n) % 2 == 0) else sB
            chk[i:i + n, j:j + n] = src[i:i + n, j:j + n]
    overlay = cv2.merge([sB, sB, sAw]).astype(np.uint8)  # BGR: aligned A -> red, B -> cyan
    tiles = [
        (A, "Panel A (as published)"),
        (Aw, "A aligned to B"),
        (B, "Panel B (as published)"),
        (cv2.cvtColor(chk.astype(np.uint8), cv2.COLOR_GRAY2BGR), "Stain checkerboard"),
        (overlay, "Overlay: A red, B cyan"),
    ]
    canvas = np.full((S + head + 8, 5 * S + 6 * 6, 3), 255, np.uint8)
    for k, (img, t) in enumerate(tiles):
        x0 = 6 + k * (S + 6)
        canvas[head:head + S, x0:x0 + S] = cv2.resize(img, (S, S), interpolation=cv2.INTER_AREA)
        label(canvas, t, y=head - 12, scale=0.5, x=x0 + 4)
    rot, sc = transform_params(M)
    label(canvas, f"{title_a}   vs   {title_b}    (left dish = A, right dish = B)", y=30, scale=0.7)
    line = (f"SIFT RANSAC inliers {metrics['sift_inliers']}/{metrics['sift_good_matches']}   "
            f"rotation {rot:+.2f} deg   scale {sc:.4f}   "
            f"stain NCC {metrics['stain_channel_interior_ncc']:.4f}   "
            f"high-pass NCC {metrics['highpass_gray_interior_ncc']:.4f}")
    label(canvas, line, color=(0, 0, 200), y=60, scale=0.6)
    cv2.imwrite(path, canvas)


def annotated_fig6(fig6, path):
    img = fig6.copy()
    colors = {
        ("6A_OCUG1_45uM_XAV939", "6B_OCUG1_50uM_LF3"): (0, 0, 230),
        ("6A_OCUG1_Control", "6B_OCUG1_Control"): (230, 90, 0),
    }
    for pair, col in colors.items():
        for name in pair:
            x, y, s = FIG6_PANELS[name]
            cv2.rectangle(img, (x - 6, y - 6), (x + s + 6, y + s + 6), col, 5)
    legend_h = 70
    out = np.full((img.shape[0] + legend_h, img.shape[1], 3), 255, np.uint8)
    out[legend_h:] = img
    label(out, "Red boxes: Fig. 6A OCUG-1 45 uM XAV 939  vs  Fig. 6B OCUG-1 50 uM LF3", (0, 0, 230), 0.7, 28)
    label(out, "Blue boxes: Fig. 6A OCUG-1 Control  vs  Fig. 6B OCUG-1 Control", (230, 90, 0), 0.7, 58)
    cv2.imwrite(path, out)


def fig5_check(fig5):
    out = {}
    strips = []
    for cell, boxes in FIG5_CONTROLS.items():
        A = crop_rect(fig5, boxes["5A_Control"]).astype(np.float32)
        B = crop_rect(fig5, boxes["5B_Control"]).astype(np.float32)
        warp = np.eye(2, 3, dtype=np.float32)
        cc, warp = cv2.findTransformECC(
            cv2.cvtColor(B, cv2.COLOR_BGR2GRAY), cv2.cvtColor(A, cv2.COLOR_BGR2GRAY),
            warp, cv2.MOTION_AFFINE,
            (cv2.TERM_CRITERIA_EPS | cv2.TERM_CRITERIA_COUNT, 1000, 1e-7), None, 5)
        Aw = cv2.warpAffine(A, warp, (B.shape[1], B.shape[0]),
                            flags=cv2.INTER_LINEAR | cv2.WARP_INVERSE_MAP)
        m = np.zeros(B.shape[:2], bool)
        m[10:-10, 10:-10] = True
        diff = np.abs(Aw - B).mean(axis=2)
        out[cell] = {
            "ecc_correlation": round(float(cc), 4),
            "interior_ncc_after_alignment": round(float(np.corrcoef(Aw[m].ravel(), B[m].ravel())[0, 1]), 4),
            "interior_mean_abs_diff_0_255": round(float(diff[m].mean()), 2),
            "affine_A_to_B": np.round(warp, 4).tolist(),
        }
        hA, wA = A.shape[:2]
        Bs = cv2.resize(B.astype(np.uint8), (wA, hA))
        D = cv2.resize(cv2.cvtColor(np.clip(diff * 4, 0, 255).astype(np.uint8), cv2.COLOR_GRAY2BGR), (wA, hA))
        row = np.hstack([A.astype(np.uint8), Bs, D])
        band = np.full((30, row.shape[1], 3), 255, np.uint8)
        label(band, f"Fig. 5A {cell} Control", y=22)
        label(band[:, wA:], f"Fig. 5B {cell} Control", y=22)
        cv2.putText(band, f"|difference| x4  (aligned; NCC {out[cell]['interior_ncc_after_alignment']:.4f})",
                    (2 * wA + 8, 22), cv2.FONT_HERSHEY_SIMPLEX, 0.55, (0, 0, 0), 1, cv2.LINE_AA)
        strips.append(np.vstack([band, row]))
    wmax = max(s.shape[1] for s in strips)
    strips = [cv2.copyMakeBorder(s, 0, 0, 0, wmax - s.shape[1], cv2.BORDER_CONSTANT, value=(255, 255, 255)) for s in strips]
    cv2.imwrite(os.path.join(FIGS, "fig5_controls_A_vs_B.png"), np.vstack(strips))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    os.makedirs(FIGS, exist_ok=True)
    os.makedirs(RESULTS, exist_ok=True)

    print(f"OpenCV {cv2.__version__}, NumPy {np.__version__}")
    hashes = {}
    for fn, expected in SOURCE_SHA256.items():
        got = sha256(os.path.join(DATA, fn))
        ok = got == expected
        hashes[fn] = {"sha256": got, "matches_manifest": ok}
        print(f"SHA-256 {fn}: {got} {'OK' if ok else 'MISMATCH (expected ' + expected + ')'}")
        if not ok:
            sys.exit(2)

    fig6 = cv2.imread(os.path.join(DATA, "Fig6_full.png"))
    fig5 = cv2.imread(os.path.join(DATA, "Fig5_full.png"))
    print(f"Fig6_full.png shape (h, w): {fig6.shape[:2]}; Fig5_full.png shape (h, w): {fig5.shape[:2]}")
    panels = {k: crop_sq(fig6, v) for k, v in FIG6_PANELS.items()}

    print("\nAll 66 panel pairs in Fig. 6 (SIFT RANSAC inliers / ratio-test matches):")
    all_pairs = []
    for a, b in itertools.combinations(FIG6_PANELS, 2):
        r = sift_match(panels[a], panels[b])
        all_pairs.append({"panel_1": a, "panel_2": b, "inliers": r["inliers"], "good_matches": r["good_matches"]})
    for p in sorted(all_pairs, key=lambda p: -p["inliers"])[:6]:
        print(f"  {p['inliers']:4d}/{p['good_matches']:<4d}  {p['panel_1']}  <->  {p['panel_2']}")
    flagged_set = {frozenset(f) for f in FLAGGED}
    others = [p for p in all_pairs if frozenset((p["panel_1"], p["panel_2"])) not in flagged_set]
    max_other = max(p["inliers"] for p in others)
    print(f"  ... highest inlier count among the other {len(others)} pairs: {max_other}")

    results = {"source_hashes": hashes, "opencv_version": cv2.__version__, "fig6_flagged_pairs": {},
               "fig6_all_pairs": all_pairs, "fig6_max_inliers_other_pairs": max_other}

    annotated_fig6(fig6, os.path.join(FIGS, "fig6_annotated.png"))
    outnames = {
        ("6A_OCUG1_45uM_XAV939", "6B_OCUG1_50uM_LF3"): "proof_fig6_XAV45_vs_LF3_50.png",
        ("6A_OCUG1_Control", "6B_OCUG1_Control"): "proof_fig6_CtrlA_vs_CtrlB.png",
    }
    titles = {
        "6A_OCUG1_45uM_XAV939": "Fig 6A: OCUG-1 45 uM XAV 939",
        "6B_OCUG1_50uM_LF3": "Fig 6B: OCUG-1 50 uM LF3",
        "6A_OCUG1_Control": "Fig 6A: OCUG-1 Control",
        "6B_OCUG1_Control": "Fig 6B: OCUG-1 Control",
    }
    print("\nFlagged pairs:")
    for a, b in FLAGGED:
        r = sift_match(panels[a], panels[b])
        rot, sc = transform_params(r["M"])
        met, Aw = alignment_metrics(panels[a], panels[b], r["M"])
        met.update({
            "sift_inliers": r["inliers"],
            "sift_good_matches": r["good_matches"],
            "inlier_fraction": round(r["inliers"] / r["good_matches"], 4),
            "rotation_deg": round(rot, 2),
            "scale": round(sc, 4),
            "panel_boxes_xy_size": {a: list(FIG6_PANELS[a]), b: list(FIG6_PANELS[b])},
        })
        results["fig6_flagged_pairs"][f"{a} vs {b}"] = met
        proof_strip(panels[a], Aw, panels[b], r["M"], titles[a], titles[b], met,
                    os.path.join(FIGS, outnames[(a, b)]))
        print(f"  {a} vs {b}: inliers {r['inliers']}/{r['good_matches']} "
              f"({100 * met['inlier_fraction']:.1f}%), rotation {rot:+.2f} deg, scale {sc:.4f}, "
              f"stain NCC {met['stain_channel_interior_ncc']:.4f}, "
              f"high-pass NCC {met['highpass_gray_interior_ncc']:.4f}, "
              f"raw gray NCC {met['raw_gray_interior_ncc']:.4f}")

    print("\nSecondary: Fig. 5 Control panels, 5A vs 5B (ECC affine alignment):")
    results["fig5_controls"] = fig5_check(fig5)
    for cell, m in results["fig5_controls"].items():
        print(f"  {cell}: ECC correlation {m['ecc_correlation']:.4f}, interior NCC "
              f"{m['interior_ncc_after_alignment']:.4f}, mean abs diff {m['interior_mean_abs_diff_0_255']:.2f}/255")

    with open(os.path.join(RESULTS, "metrics.json"), "w") as f:
        json.dump(results, f, indent=2)
    print("\nWrote results/metrics.json and figures/*.png")

    if args.check:
        exp_path = os.path.join(RESULTS, "expected_metrics.json")
        with open(exp_path) as f:
            exp = json.load(f)
        bad = []
        for k, v in exp["fig6_flagged_pairs"].items():
            for mk, mv in v.items():
                if results["fig6_flagged_pairs"][k].get(mk) != mv:
                    bad.append((k, mk, mv, results["fig6_flagged_pairs"][k].get(mk)))
        if exp["fig6_max_inliers_other_pairs"] != max_other:
            bad.append(("fig6_max_inliers_other_pairs", exp["fig6_max_inliers_other_pairs"], max_other))
        for cell, v in exp["fig5_controls"].items():
            for mk, mv in v.items():
                if results["fig5_controls"][cell].get(mk) != mv:
                    bad.append((cell, mk, mv, results["fig5_controls"][cell].get(mk)))
        if bad:
            print("CHECK FAILED:", bad)
            sys.exit(1)
        print("CHECK PASSED: all metrics match results/expected_metrics.json")


if __name__ == "__main__":
    main()
