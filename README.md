# Same colony dish shown for two different drugs in Figure 6 of a 2026 *Discover Oncology* gallbladder cancer paper

**Audit by lordmaster (mithril-logic)**

## Summary

In Figure 6 of Kashyap et al., *Discover Oncology* (2026), the dish labelled **"45 μM XAV 939"** (OCUG-1 cells, panel A) and the dish labelled **"50 μM LF3"** (OCUG-1 cells, panel B) are the **same colony-formation dish**, rotated by about 88°.

These two panels show two different drugs at two different concentrations. One physical dish cannot be the result of both treatments. Rotating the dish ~88° and re-photographing it under different lighting rules out an accidental single-file copy-paste and is incompatible with an honest assembly error.

A second pair in the same figure, the two **OCUG-1 Control** dishes in panels A and B, is also the same dish rotated by about 90°. Reusing one untreated control image in two panels can have an innocent explanation, so this pair is reported as a **concern**, not as proof on its own. It does show the same rotation pattern as the drug pair.

## Paper

> Kashyap A, Umar SM, Dev AJR, Manav N, Das P, Kumar S, Chethan R, **Prasad CP** (corresponding author).
> Exploring the efficacy of XAV939 and LF3 in targeting β-catenin signalling in gallbladder cancer cell lines.
> *Discover Oncology* (2026) 17:977. Published online 11 May 2026.
> DOI: [10.1007/s12672-026-04921-5](https://doi.org/10.1007/s12672-026-04921-5) · PMCID: PMC13328698

Figure 6 caption (excerpt): *"Fig. 6 Clonogenicity of GBC cells were significantly reduced by β-catenin inhibitors: XAV939 and LF3. Colony formation assay was used to assess the cytotoxic effects of the inhibitors over a prolonged period in GBC cells. Both cell lines were allowed to grow for 12–14 days after treatment with different doses of A XAV939 (35 μm & 45 μm for both cell lines) and B LF3 (40 μm & 50 μm for OCUG 1 and 20 μm & 30 μm for NOZ cells) for 24 h."*

## Figure 6 as published

![Figure 6 with the duplicated dishes boxed](figures/fig6_annotated.png)

*Figure 6 of Kashyap et al. (2026), full-resolution PNG from the publisher. Red boxes: the OCUG-1 "45 μM XAV 939" dish (panel A) and the OCUG-1 "50 μM LF3" dish (panel B). Blue boxes: the OCUG-1 Control dishes in panels A and B. Panel A is the XAV939 half (top) and panel B is the LF3 half (bottom).*

## Main finding: "45 μM XAV 939" vs "50 μM LF3" (OCUG-1)

![Proof comparison of the XAV 939 45 µM and LF3 50 µM dishes](figures/proof_fig6_XAV45_vs_LF3_50.png)

*Left to right: the Fig. 6A "45 μM XAV 939" dish as published; the same dish rotated and scaled into the frame of the Fig. 6B dish using the similarity transform estimated by SIFT + RANSAC; the Fig. 6B "50 μM LF3" dish as published; a checkerboard of the two dishes in the crystal-violet stain channel (colony clusters continue across tile borders); a red/cyan overlay of the stain channel (aligned A in red, B in cyan; colonies that coincide appear dark, while lighting and shading differences show as red or cyan fringes).*

| Measurement (full-resolution PNG) | Value |
|---|---|
| SIFT matches surviving the ratio test | 203 |
| RANSAC inliers consistent with one rotation + scale + translation | **188 / 203 (92.6%)** |
| Estimated rotation | **−88.35°** |
| Estimated scale | 0.9644 |
| Crystal-violet stain-channel NCC, dish interior | **0.7831** |
| High-pass grayscale NCC, dish interior | 0.5431 |
| Raw grayscale NCC, dish interior | 0.2128 |
| Highest inlier count among the other 64 panel pairs in Fig. 6 (excluding the two pairs discussed here) | 11 |

The raw grayscale correlation is low because the brightness, contrast and shading differ between the two panels. The stain channel, which isolates the purple crystal-violet signal from neutral grey lighting, and the SIFT geometry both show the same colony pattern. Every colony cluster lines up after the ~88° rotation.

## Secondary concern: OCUG-1 Control, panel A vs panel B

![Proof comparison of the two OCUG-1 Control dishes](figures/proof_fig6_CtrlA_vs_CtrlB.png)

*Same layout as above, for the OCUG-1 Control dish in Fig. 6A and the OCUG-1 Control dish in Fig. 6B.*

| Measurement (full-resolution PNG) | Value |
|---|---|
| SIFT matches surviving the ratio test | 289 |
| RANSAC inliers | **284 / 289 (98.3%)** |
| Estimated rotation | **−90.24°** |
| Estimated scale | 1.0268 |
| Crystal-violet stain-channel NCC, dish interior | **0.8668** |
| High-pass grayscale NCC, dish interior | 0.7892 |
| Raw grayscale NCC, dish interior | 0.4114 |

Showing the same untreated control in the XAV939 and LF3 panels could be legitimate if both drugs were tested against one shared control, although the figure does not say so. What stands out is that the control dish was also rotated by about 90° and looks different in brightness and contrast, the same pattern as the drug pair directly beside it. This is presented as a concern that supports the main finding, not as an independent proof of misconduct.

## Additional observation: Figure 5 Control panels

![Figure 5 Control panels compared](figures/fig5_controls_A_vs_B.png)

*Figure 5 (Matrigel drop invasion assay) Control panels: panel A (XAV939) vs panel B (LF3), for OCUG-1 (top) and NOZ (bottom), with the absolute difference after alignment amplified 4×.*

| Cell line | ECC correlation | Interior NCC after alignment | Mean absolute difference (0–255) |
|---|---|---|---|
| OCUG-1 | 0.9903 | 0.9877 | 2.88 |
| NOZ | 0.9492 | 0.9693 | 3.37 |

The Control images in Fig. 5A and Fig. 5B look like the same image for both cell lines, apart from small differences from cropping, scaling and compression. A shared control reused across two drug panels is common and explainable, so this is noted only as context.

## Method

1. **Source check.** The script verifies the SHA-256 of each source figure against the manifest in [`data/SOURCES.md`](data/SOURCES.md).
2. **Panel crops.** The 12 colony dishes in Fig. 6 are cropped at fixed pixel boxes from the full-resolution PNG (listed in the script).
3. **Feature matching.** For every pair of dishes (66 pairs), SIFT keypoints are computed on grayscale with OpenCV defaults. Matches are kept with Lowe's ratio test (0.75), and a similarity transform (rotation, uniform scale, translation) is fitted with RANSAC (4 px reprojection threshold, RNG seed 0).
4. **Alignment metrics.** For each flagged pair, panel A is warped into panel B's frame. Normalised cross-correlation (NCC) is computed inside a disk covering the inner 85% of the dish radius, on:
   - the crystal-violet stain channel, (B + R) / 2 − G, which is strong where the purple stain is and largely ignores neutral grey lighting;
   - high-pass grayscale (image minus a Gaussian blur, σ = 3);
   - raw grayscale, shown for reference.
5. **Figure 5.** The Control panels are aligned with ECC (affine motion model) and compared.

SIFT inlier counts depend on detector settings and crop boundaries. The rotation (about −88° and −90°) and the scale are stable across settings. An earlier internal pass with more sensitive SIFT settings counted 276/291 and 412/420 inliers for the same two pairs, with rotations of −88.28° and −90.20°. The numbers in this README are the ones the committed script produces.

## Reproduce

```bash
git clone https://github.com/mithril-logic/prasad-2026-discover-oncology-audit
cd prasad-2026-discover-oncology-audit
python3 -m pip install -r scripts/requirements.txt
python3 scripts/reproduce_fig6.py --check
```

The script checks the source hashes, prints every metric in this README, regenerates the images in `figures/`, writes `results/metrics.json`, and with `--check` exits non-zero if any value differs from `results/expected_metrics.json`. The source figures are committed in `data/`. To download them again from the publisher, see [`data/SOURCES.md`](data/SOURCES.md).

Tested with Python 3.13, OpenCV 5.1.0 and NumPy 2.5.5.

## Source files

| File | SHA-256 | Source |
|---|---|---|
| `data/Fig6_full.png` | `c5932c4476fcdb94e09355d62cd00691ecce66e0bae7d4ebf4237ae1e4cd7e1a` | [Springer Nature, Fig. 6 full size](https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs12672-026-04921-5/MediaObjects/12672_2026_4921_Fig6_HTML.png) |
| `data/Fig5_full.png` | `f7be8f83a44a75dfef4fa9b2159d7fde9c4126bb87f3680f4e9b3c27d519ab10` | [Springer Nature, Fig. 5 full size](https://media.springernature.com/full/springer-static/image/art%3A10.1007%2Fs12672-026-04921-5/MediaObjects/12672_2026_4921_Fig5_HTML.png) |
| `data/Fig6_PMC_lowres.jpg` | `132958dd5f492f8368c5bee84322859fb867be3341f0c63e2fbfafa20bb012b2` | [PMC CDN, Fig. 6](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/db54/13328698/1bb32da2f4f5/12672_2026_4921_Fig6_HTML.jpg) |

## Repository contents

```
README.md
data/        source figures, SHA256SUMS, SOURCES.md (official URLs)
figures/     annotated Fig. 6, proof comparisons, Fig. 5 control comparison
scripts/     reproduce_fig6.py, requirements.txt
results/     metrics.json (script output), expected_metrics.json (reference values)
```

## Licence note

The article is open access under [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). The source figures in `data/` are unmodified copies. The images in `figures/` are crops, alignments and annotations made for criticism and review.

---

lordmaster (mithril-logic)
