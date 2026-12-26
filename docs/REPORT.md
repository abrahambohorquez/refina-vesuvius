# REFINA: snapping a spiral fit onto the papyrus sheet with a graph cut

**Headline.** On two scrolls, a graph-cut refinement moves spiral-fit meshes closer to the sheet. The share of ATLAS reference points within 2 voxels of the surface goes from **40.4 % to 57.5 %** on PHerc1203, a sealed test set that we had never looked at. On PHerc1218 it goes from **37.8 % to 55.0 %**, on a test set we had already looked at once with another fit (A9a, 13 Dec). The two results come from tests of different kinds; we report them side by side and never pool them. On PHerc1203 the gain sits on top of a plain spiral fit (no field, no snap). REFINA-1218 starts from the A9a_s1 fit itself (the m7_1218_L2 field guided that fit; a surface snap of the same mesh, with the script of villa PR #2712, is reported as a separate column in Table 2 and is not REFINA's input). The jointly constrained variant, REFINA-K, extends this to the upper part of PHerc1203 (z 10240–12288): **39.85 % → 54.46 %** on 124 patches looked at once before with another fit (Section 3.1). About 42–46 % of the points are still more than 2 voxels away.

Code: https://github.com/abrahambohorquez/refina-vesuvius (MIT; includes REFINA-K as `--joint`). A tifxyz goes in and a tifxyz with the same grid comes out.

## 1. The problem

A spiral fit (`spiral-fitting/fit_spiral.py`) gets the winding order right over large areas. Locally, the mesh still sits a few voxels off the sheet: on PHerc1203, only 40 % of the test reference points lie within 2 voxels of it. Ink models read a thin slab around the surface. For reader-v3 a rigid offset of 2.8 to 3.9 voxels costs a tenth of what it reads, and an error that varies over 4 pixels costs the same tenth at 0.9 to 1.2 voxels (our measurement of 23 Dec on PHerc0306B, 0846B and 0343; an earlier measurement of 4 Dec on another reader, LimeGS, had an offset of ~2 voxels halving the output). Figure 1 shows three zones per scroll, chosen by a rule fixed beforehand (the 10th, 50th and 90th percentile of improvement), before and after REFINA.

![Figure 1](figs/fig1_cortes_xy.png)

**Figure 1.** XY cross-sections of the CT with the base mesh (blue, spiral fit) and the REFINA mesh (orange, after graph-cut refinement), three zones per scroll. Left pair of columns: PHerc1203 (9.362 µm/voxel). Right pair: PHerc1218 (8.64 µm/voxel). In each pair, the left panel shows 1280 × 1280 voxels (1.20 cm on PHerc1203, 1.11 cm on PHerc1218) centred on the patch, with both meshes drawn thin; the dashed square marks the right panel, a 192 × 192-voxel zoom (1.8 mm and 1.7 mm). Green dots: the patch's ATLAS reference points within ±0.75 voxels of the slice. Titles give the patch's share of ATLAS points within 2 voxels (le2) for Base → REFINA and the difference Δ in percentage points.

Zone selection rule, fixed before drawing. For every patch of the scroll's test set (67 on PHerc1203, 51 on PHerc1218), Δle2 = le2(REFINA) − le2(Base) over that patch's points. Patches are sorted by Δle2 (ascending, ties by name), and the target for percentile q ∈ {10, 50, 90} is the patch of rank round(q/100 · (n − 1)) + 1. The slice is at the median z of the patch's ATLAS points. No CT was downloaded for this figure: when the zoom square of the target patch is not fully covered by CT already stored on our machine, the nearest rank that is covered is used instead (rank +1, −1, +2, …). This moved four targets. PHerc1203: p10 from rank 8 to rank 6 (7.6th percentile), p50 from rank 34 to rank 32 (47th), p90 from rank 60 to rank 63 (94th). PHerc1218: p90 from rank 46 to rank 47 (92nd); p10 and p50 are the exact targets.

On PHerc1203 the stored CT consists of 256³ cubes from an earlier task. They cover 48–67 % of each left panel; flat dark grey means no local CT, while the zoom squares are fully covered. The p50 and p90 zones of PHerc1203 are neighbouring patches (x 3628 and 3751, z 6842 and 6846), so their left panels show largely the same area. No PHerc1203 slice or patch lies in z 4096–6144, which is reserved for a separate sealed test; all PHerc1203 slices are at z ≥ 6842. On PHerc1218 the p90 zone sits on a vertical seam of the mesh, where both meshes are jagged and the REFINA surface zig-zags across neighbouring windings (bottom-right zoom); the patch still gains +33.2 points.

In the PHerc1218 p10 zoom, several refined windings run along the same bright band (visual reading of the figure; the share of such nodes over the whole cut domain is in Section 6).

Zones (patch, slice z, Base → REFINA le2): PHerc1203 p10 x02418-y03345-z08184, z 8180, 72.9 → 77.2 %; p50 x03628-y03950-z06842, z 6842, 50.4 → 66.2 %; p90 x03751-y03946-z06846, z 6846, 30.0 → 68.0 %. PHerc1218 p10 x04148-y04343-z11278, z 11280, 53.7 → 58.5 %; p50 x02714-y03617-z09355, z 9357, 35.3 → 50.4 %; p90 x04080-y04698-z10981, z 10981, 41.7 → 74.9 %.

## 2. Method

For each winding of the fitted mesh, REFINA chooses a displacement d(p) along the mesh normal at every node p, from −5 to +5 voxels in steps of 0.5 (Figure 2). It does this by minimising

E(d) = Σ_p U_p(d(p)) + Σ_(p,q) ∞·[ |d(p) − d(q)| > 1 voxel ]

![Figure 2](figs/fig2_esquema.png)

**Figure 2.** Schematic, no data. (a) The 21 labels along the normal of a node, the m7 sheet prediction and the medial axis of the run that sets the unary cost. (b) The Ishikawa graph for three neighbouring nodes: one column of threshold nodes per node, with the unary cost on the column edges and infinite edges between neighbouring columns that enforce the smoothness limit (four levels drawn per pair).

- **Unary term.** U_p(s) = min(distance from p + s·n to the medial axis of the nearest m7 run, 6) + 0.01·|s|. m7 is the public surface prediction `surface_m7_nnunet`, thresholded. It is the nnU-Net component ("m7") of the first-place solution of the Kaggle *Vesuvius Challenge – Surface Detection* competition, released by the organizers under Apache-2.0.
- **Smoothness.** A hard limit of 1 voxel between neighbouring nodes, on a grid twice as fine as the mesh. The problem is solved exactly with Ishikawa's construction and a max-flow solver. All figures in this report were produced with PyMaxflow; the released solver (our own Dinic implementation, MIT) gives byte-identical labels on every winding of both scrolls (37.1 M nodes), so the figures are identical with the released solver. The repository also ships an optional MIT Boykov–Kolmogorov back end (mbk) that is exact and 13–15× faster on typical and large instances (11× on a small one).
- **Bounds.** The displacement stays within ±5 voxels. The median local separation between a winding and the next one is 11 voxels on the base of both scrolls (13.7 in the Fig. 4 region), so ±5 is below half of it for a typical node. With |δ| ≤ 5, a node can cross the midpoint to the neighbouring sheet only where the local spacing is below 2 × 5 = 10 voxels. Such places exist: the median local separation of a base block is 6.0 voxels in block 12 and 9.0 in block 4 of PHerc1203, and 9.5 in block 15 of PHerc1218 (16 blocks per scroll). The share of cut-domain nodes with local spacing below 10 voxels was not saved and is not reported. Section 6 measures how often nodes end up stuck against the next winding.
- **No reference data inside the cut.** ATLAS reference points only evaluate the result; they never enter it.

## 3. Quantitative result

**Metric.** le2 is the share of ATLAS points within 2 voxels of the surface, with a lateral tolerance and the minimum over windings. Everything was pre-registered:
- the metric, the rule and the null were written before any cut was run;
- each test set was looked at once with REFINA; the PHerc1218 set and the 124 patches of Section 3.1 had each been scored once before with another fit (Sections 3.1 and 6).

**Rule.** REFINA is confirmed if:
- it beats the base by at least U = 10 points;
- it beats the 95th percentile of a block-permutation null, in which the same cut is run 100 times with m7 taken from other spatial blocks;
- the numbering score S×4 on the development set does not drop by more than 2 points.

Scope in z. Test points count over z 6144–12288 on PHerc1203 and 9216–13312 on PHerc1218. The cut domain is z 6144–10240 on PHerc1203 and the whole mesh, z 9216–13312, on PHerc1218. No PHerc1203 test point lies above z = 10240 (0 of 821,815 points, counted from the test-patch coordinate lists alone), so every test point is inside the cut domain in z.

![Figure 3](figs/fig3_cdf_distancia.png)

**Figure 3.** Cumulative distribution of the distance between test ATLAS reference points and the recovered surface, before (Base, spiral fit) and after REFINA (graph-cut refinement). Left: PHerc1203, a sealed test set never seen before its single look on 17 Dec (67 patches in 4 spatial test blocks, 821,815 points counted over z 6144–12288; the cut itself covers z 6144–10240). Right: PHerc1218, a test set already seen with another fit (A9a) on 13 Dec (51 patches in 4 test blocks, 560,805 points, z 9216–13312, which is also the cut domain); REFINA was pre-registered for PHerc1218 on 18 Dec before any cut was run, and the test was looked at once that evening, but these patches were not new to us. The two scrolls are shown separately and are never summed or averaged.

For each ATLAS point, the distance d is |t − δ|, where t is the point's signed offset along the base-mesh normal at the nearest base-mesh location (lateral tolerance 0.6 grid cells, |t| ≤ 24 vx) and δ is the REFINA displacement at that location (δ = 0 for Base); the minimum is taken over windings. Points with no surface within reach (0.7 % of PHerc1203 points, 1.6 % of PHerc1218 points) count as misses; with the points farther than 8 vx, this keeps every curve below 100 % at the right edge (Base: 95.1 % and 94.7 %). Grey: block-permutation null (the same graph cut rerun 100 times with its input permuted across spatial blocks), median and 5th–95th percentile band. Dashed lines mark 1 and 2 vx; markers give the pre-registered score le2 (share within 2 vx): PHerc1203 40.4 % → 57.5 % (null p95 37.5 %), PHerc1218 37.8 % → 55.0 % (null p95 36.8 %). Within 1 vx: 20.7 % → 33.2 % and 19.1 % → 31.4 %. Beyond about 7 vx the REFINA curve falls slightly below Base on both scrolls (94.9 % vs 95.1 % and 94.3 % vs 94.7 % at 8 vx): a small share of points ends up farther from the refined surface than from the base one. Past 12 vx the count roughly doubles: among points that have a surface candidate, those farther than 12 vx go from 4,378 (Base) to 9,043 (REFINA) on PHerc1203 and from 1,967 to 3,972 on PHerc1218. Per-block values and the block-bootstrap interval are in Table 1 (appendix).

| | PHerc1203 (sealed, never seen) | PHerc1218 (seen once with A9a) |
|---|---|---|
| test patches / blocks / points | 67 / 4 / 821,815 | 51 / 4 / 560,805 |
| le2 base → REFINA | 40.4 % → 57.5 % | 37.8 % → 55.0 % |
| Δ, block-bootstrap 95 % interval | +17.1 [+14.1, +21.0] | +17.2 [+15.7, +20.7] |
| null p95 | 37.5 % | 36.8 % |
| within 1 voxel | 20.7 % → 33.2 % | 19.1 % → 31.4 % |
| S×4 numbering score, development set (1203: 219 patches, tolerance 6.5 vx; 1218: 207 patches, tolerance 7 vx) | 38.81 → 43.38 | 28.99 → 33.33 |
| verdict | CONFIRMS | CONFIRMS |

S×4 is each scroll's own pre-registered score (tolerance 6.5 vx on 1203, 7 vx on 1218); no common tolerance was computed. It rises by 4.6 and 4.3 points, so the rule's limit (a drop of at most 2) is met on both.

REFINA improves every one of the 8 test blocks (smallest Δ: +13.9 on PHerc1203, +15.5 on PHerc1218). With four blocks per scroll, the interval is coarse.

**Chance level.** The null (the same graph cut rerun 100 times with each block's m7 input taken from another block, the block-permutation null of Fig. 2; median of the 100 draws) scores 36.7 % on PHerc1203 and 35.9 % on PHerc1218 (95th percentiles 37.5 % and 36.8 %): with windings a median 11 voxels apart, a surface at a random depth lies within 2 voxels of some sheet about a third of the time, and le2 does not check that the sheet is the right one. Corrected for that level, (le2 − null)/(100 − null), the base goes from 6 % to 33 % on PHerc1203 and from 3 % to 30 % on PHerc1218: the starting fits were close to chance on this metric, and REFINA takes them a third of the way to the ceiling.

### 3.1 The rest of PHerc1203 with REFINA-K (z 10240–12288)

**Result.** REFINA-K refines three neighbouring windings jointly, with a penalised minimum separation between them (a soft cost of 1,000 per violated separation requirement, so the solver may still violate it where the sheet evidence demands; over the 85 distinct three-winding blocks of PHerc1203 the solver violates a median of 2,750 requirements per block, range 0–5,329, about 3.8 per 1,000 nodes; over the 84 blocks of PHerc1218, median 1,560, range 0–4,911, about 2.6 per 1,000 nodes). It is described in Section 6, where its development numbers are given. We ran it on the part of PHerc1203 that the cut above did not cover, z 10240–12288. On 124 test patches (1,428,707 ATLAS points), le2 goes from **39.85 % to 54.46 %**:

- Δ +14.61 points; paired patch bootstrap 95 % interval [+12.75, +16.57]; SE 0.98.
- le1 goes from 20.59 % to 30.54 %.
- S×4 on the 124 patches goes from 27.42 to 36.29.
- The gain holds in both halves of the band: +13.56 in z 10240–11264 and +15.37 in z 11264–12288. It is +17.69 on the 20 patches centred at z ≥ 12032.

The verdict is CONFIRMS. Physics verified the verdict on 22 Dec.

**Protocol.**

- The preregistration was sealed on 21 Dec, before the cut ran. It froze the code and changed only the node domain and the paths, each change checked by diff against the frozen files.
- The null is the REFINA single-winding cut run on m7 taken from other spatial blocks: 400 replicates, threshold at the 97.5th percentile, Bonferroni for two declared arms.

**Caveats.**

- These 124 patches are not fresh. They were looked at once on 15 Dec with another fit (G1203-B2, S×4 35.5 / 32.3); REFINA and REFINA-K had not touched them.
- The null threshold, 38.25 %, sits below the base le2 of 39.85 %, so that clause asked for nothing beyond Δ ≥ 10. The null does make the base worse (median 37.17 %), and REFINA-K beats the null maximum (39.02 %) by 15.4 points, so the gain comes from m7's information and not from the cut alone.
- On the 219 development patches, REFINA-K is not better than REFINA (−0.21 ± 0.23 points of le2). What it adds is fewer pinched and crossing windings, and it is the version that covers the whole fitted range of the scroll.

**Against the public reader-v5 refiner.** On the 219 development patches of PHerc1203, on which REFINA's settings were chosen, the public reader-v5 refiner (--refine-tifxyz, default settings) raises le2 from 38.7 % to 43.7 %, against 53.0 % for REFINA's exported mesh (REFINA higher on 86 % of patches). reader-v5 reversed the layer order on 224 of 628 crops (36 %), and its gain comes from the crops it read forward. Forcing the forward direction, its README's first step, lifts it to 48.3 %, 4.7 points below REFINA (our pre-registered prediction: 46–50 %, REFINA at least 3 points ahead). Run forward on top of REFINA's exported mesh it reaches 53.6 %, within one point of REFINA alone. The margin over reader-v5's default holds on both development scrolls: on the 207 development patches of PHerc1218 (sealed before the run, 25 Dec; 0 of 2,491,333 points excluded) REFINA's exported mesh reaches 53.1 % against 43.6 % for reader-v5 in its default direction (+9.5 points; base 39.2 %), the comparison that does not depend on the forced setting. The margin also holds against reader-v5 forced toward the axis on PHerc1218: REFINA's mesh 53.09 % against 47.85 % for forced reverse on the base (development points). On PHerc1218 the forced-forward run reads 32.4 %, below both the default (43.6 %) and the base, and run forward on top of REFINA's mesh it reads 38.8 %: the forced direction is defined relative to the mesh normal, which points toward the axis on the PHerc1203 fit and away from it on the PHerc1218 fit (98 % of nodes each), so the forced run on PHerc1218 read the opposite face (we had predicted 45–50 % and missed). The run forced toward the axis on PHerc1218, the one that matches the PHerc1203 forced run, has not been made. le2 is our metric and rewards lying on the ATLAS-traced sheet, not ink focus.

**With the CT alone as judge.** A check that uses the CT alone as judge, with neither m7 nor ATLAS (share of surface nodes whose level-0 CT value is above the Otsu threshold; development nodes; 26 % of them on PHerc1203, where local level-0 CT exists, and all on PHerc1218): base 66.4 % / 73.7 % (PHerc1203 / PHerc1218), REFINA 68.7 % / 76.0 %, REFINA run on m7 shifted ±200 voxels 66.3 % / 73.7 %; paired SE 0.2 points (the shifted-m7 runs move the nodes by 0.5–1.0 voxels median, REFINA by 1.5). Shifting the base by 3 voxels changes it by only 0.2–0.5 points and its mean CT profile along the normal is flat, so the base sits at the chance level of this measure; REFINA is 2.3 points above it and is the only surface with a CT peak at the surface (1 voxel outward). A null that displaces every node by REFINA's own offsets, permuted between development blocks (20 draws; mean displacement matched to within 0.01 voxels), gains −0.1 points on both scrolls against REFINA's +2.3, and none of the 20 draws reaches REFINA on either scroll (REFINA − null +2.4 points, block-and-draw bootstrap SE 0.13 / 0.17; sealed before the run, 25 Dec). The gain rises with REFINA's own displacement size (descriptive; the bins are selected by REFINA, so the nodes it moved far may be those where the base was worst): nodes it leaves in place gain 0, nodes it moves 0.5–1.0 voxels gain +0.3 / +0.3 points, 1.5–2.5 voxels +1.9 / +2.0, 3 voxels or more +6.7 / +6.1. Moving the nodes onto the ATLAS sheet instead (nodes with an ATLAS point of the held winding within 0.6 grid steps: 19,016 on PHerc1203, 75,642 on PHerc1218) gains +12.8 / +12.2 points, so on this measure REFINA covers 0.21 ± 0.03 / 0.25 ± 0.02 of the distance to ATLAS, in-sample on development nodes. m7 was trained on CT, so this check is not independent of REFINA's input.

## 4. Controls against an artefact of the metric

Both controls were run on development data only, with rules sealed before computing.

| | PHerc1203 dev | PHerc1218 dev | rule | result |
|---|---|---|---|---|
| base | 38.71 % | 39.22 % | — | — |
| REFINA | 54.06 % | 54.03 % | — | — |
| (a) best constant shift along the normal, chosen by leave-one-block-out | 38.73 % | 38.84 % | REFINA − (a) ≥ 5 | passes (+15.3, +15.2) |
| (b) REFINA with m7 displaced ±200 voxels in z, worst sign | 37.47 % | 37.52 % | (b) ≤ base + 2 | passes |

- **(a)** A constant offset gains nothing. The gain is not the removal of a constant bias between the reference and the m7 medial axis.
- **(b)** With m7 in the wrong place, the same cut makes the surface worse. The gain comes from m7 at the right location.
- **Edge saturation does not tell real from displaced m7.** The share of edges at the 1-voxel smoothness limit is 54.8 % in the real cut on 1203 against 55.7 % (dz +200) and 56.1 % (dz −200) in control (b); on 1218 it is 56.1 % against 59.3 % and 60.1 %. On PHerc1218 the real fit is below both controls, so there is no excess of bound-hitting edges. What differs is the share of nodes at the ±5-voxel bound: 2.85 % (1203) and 3.16 % (1218) in the real cut, against 0.20 % and 0.47 % in control (b).
- **(b), both signs.** dz = +200 / −200: 37.47 % / 37.39 % on 1203 and 37.52 % / 37.49 % on 1218; the table gives the worse sign. On 1218, with dz = +200, nodes at z ≥ about 13,240 read m7 outside the downloaded volume (filled with 0), about 2 % of the band; dz = −200 has no such gap and gives the same result.

**Ink control (one scroll, an upper bound).** In a transplant control on PHerc0306B (the error field of the 1203 fit grafted onto the human mesh), the oracle-relative ink score moved from 0.66 to 0.91 (+0.25 ± 0.17, 1.5 SE, not significant) and the letter count did not change (8/8 in both arms). The human mesh was grown on m7, which REFINA pulls towards (m7 medial-axis agreement 0.70 here against 0.64 on 1218), so this is an upper bound. We have no evidence that REFINA improves reading. On PHerc1203 itself, which has no ink labels, reader-v3 gives nearly the same ink map on the base and on the REFINA surface of the development patches: median contrast (p99 − p50 of the ink probability) 0.114 on the base and 0.118 on REFINA over 213 of the 219 patches, higher on REFINA in 118 of 213 (sign test p = 0.13), and the change does not follow the geometric gain (Spearman ρ = +0.03); on eight patches chosen by a fixed rule (three of them for the largest gain), the two maps correlate at r = 0.90–0.99. There was no positive control on PHerc1203, so this cannot separate "no ink there" from "the reader does not see it".

## 5. Side by side with existing surfaces

Figure 4 compares four surfaces on one 3 × 3 cm region of one winding of PHerc1203 (w075): the spiral fit, the fit after REFINA, the HerculeX hx6 mesh, and a GrowPatch surface grown by us on m7 with public parameters.

![Figure 4](figs/fig4_lado_a_lado_v4.png)

**Figure 4.** Side-by-side comparison on PHerc1203 (9.362 µm/voxel) of four surfaces over the same 3.00 × 3.00 cm region of one winding (w075 of the fit; z 8571–11111): (a) the spiral fit (base), (b) the spiral fit after REFINA graph-cut refinement, (c) the HerculeX hx6 mesh, and (d) a GrowPatch surface grown by us on m7. No output of the organizers' winding-inference model is public for PHerc1203 (S3 listing of 19/12/2026), so that column is absent.
- Top row (a–d): flattened render. The central CT layer is sampled trilinearly on each surface at about 2 voxels per pixel, with one common contrast stretch. z increases upward. In (c) and (d) the surface is drawn only where it lies within half the local sheet spacing of the base (blue-grey elsewhere): on 26 % (c) and 5 % (d) of the region.
- Second row (e–h): the 5 mm square dashed in the top row, enlarged and centred on the selected patch.
- Third row (i): one XY slice at z = 9904, with the intersection curves of the four surfaces drawn over the CT. Thin grey lines are the other windings of the base fit.
- Bottom row (j–l): three 192 × 192-voxel (1.8 mm) zooms of that slice, placed on the base curve at 1/4, 1/2 and 3/4 of its CT-covered extent.

No ATLAS reference points are shown. GrowPatch lies mostly on the fit's neighbouring winding (w076: 30.3 % of its nodes within 6.9 voxels; w075: 7.3 %). Where the HerculeX hx6 mesh is present (26 % of the region), it agrees with the base fit (median 0.5 voxels). Which surface is on the intended sheet elsewhere is not determined by this figure. The organisers' lasagna normal field is public for PHerc1203 and PHerc1218. Our base spiral fit agrees with it in orientation (median in-plane angle 4.4° on 1203, 3.6° on 1218; 78 % / 86 % of nodes within 10°; shuffled-pair null 15–35 %). REFINA moves nodes along the fit's fixed normal and so inherits this orientation (4.3° / 3.5°). HerculeX hx6 agrees more closely (2.2–2.4°). Lasagna is an alternative input to the refinement, not a competing surface.

Region selection. The rule was written before any image was drawn.
- For each of the 219 development patches of REFINA-1203, Δle2 = le2(REFINA) − le2(base) over that patch's ATLAS points. The per-patch figures reproduce the development totals exactly: base 38.71 %, REFINA 54.06 %. The exported tifxyz mesh, scored the same way, gives 52.97 % (coverage 97.9 % against 98.1 %); the 1.1-point difference comes from writing the per-node offsets onto the tifxyz grid, and 52.97 % is the number a user of the shipped file will measure. **Held to its own winding.** le2 takes the nearest surface of any winding, so a point can count as hit on the neighbouring sheet. Assigning each point once to the winding nearest on the base surface and measuring to that winding only: PHerc1203 development 38.71 % (base), 52.86 % (REFINA, against 54.06 % ordinary), 52.12 % (REFINA-K, against 53.84 %); PHerc1218 development 39.22 %, 52.74 % (54.03 %), 52.15 % (53.92 %). The ordinary scorer therefore inflates the gain by 1.2–1.3 points for REFINA and 1.7–1.8 for REFINA-K.
- Patches were sorted by Δle2 and tried in order of rank distance from the median (rank 110 of 219).
- The region is centred on the patch. The centre is the median grid position of the nodes nearest to the patch's points, on the winding that explains most of them. The region extends 1.5 cm of arc length on each side of the centre.
- A region had to meet all of the following:
  - (i) no node in a REFINA-1203 test block (0, 4, 11, 15);
  - (ii) the whole region inside the graph-cut domain (z ≤ 10240);
  - (iii) at least 50 % of the 1 × 1 cm square around the patch centre inside CT already stored on our machine;
  - no node in z 4096–6144, which is reserved for a separate sealed test;
  - no test-patch point within 64 voxels of a region node.
- No development patch meets (i), (ii) and (iii) together. Only 4 of 219 meet (i). All four sit at z ≈ 9800, so their regions cross z = 10240. The exact median therefore could not be used because of the test-block restriction.
- The region shown is centred on patch x02475-y02760-z09903: rank 130/219, Δle2 = +15.8 points (47.0 → 62.7 %), against a median of +13.4. It meets (i), (iii) and the other exclusions. Its CT coverage in (iii) is 68 %.
  - It fails (ii): the graph cut covers 63 % of the region, and the top third (z > 10240) has no REFINA displacement, so there panels a and b show the same surface.
  - The choice of this patch, with only (ii) waived, was made after the search above and is not part of the original rule.
- We checked again that none of the region's 56 025 nodes on each of the two surfaces falls in blocks 0, 4, 11 or 15. The block rule was applied to every node, including those above z 10240: azimuth 200–310°, blocks 12, 13 and 14 only.

Air. About a third of the region (34 % of the base render) lies at the grey level of air, not papyrus: the right edge and the upper right of panels (a) and (b). There the spiral fit, and REFINA with it, pass through empty space between parts of the scroll; the hx6 is absent there as well. In (j) the base fit and REFINA run through air, and neighbouring windings of the fit crowd into the same gap, closer than one sheet spacing. The region lies in block 12 of PHerc1203, the block with the most air among those with level-0 CT (51.5 % of its covered nodes; 9.6–23.8 % in the others); over all development blocks of the graph-cut band, 21.2 % of 14.1 million base nodes are in air (rule and a second rule in the appendix).

Two further numbers from the appendix. The CT under GrowPatch nodes is brighter than under the fit's nodes (median grey 120 against 112; 81.7 % of nodes above the air threshold against 68.7 %), which says the grown surface passes through papyrus-like material, not that it is on the right winding. GrowPatch places nodes only where m7 detects a sheet, so the comparison is not like-for-like. This is one scroll and one region, with condition (ii) waived. Table 2 gives the same comparison over every development patch of both scrolls.

**Table 2.** Share of ATLAS points within 2 voxels of each surface (le2, %), over all development patches. PHerc1203: 219 patches, 2,597,194 points. PHerc1218: 207 patches, 2,491,333 points. The two scrolls are never pooled.

| Scroll | Surface | (a) le2, one candidate per winding | (b) le2, all candidate sheets within 14 vx | (c) points with a candidate in reach |
|---|---|---:|---:|---:|
| PHerc1203 | Spiral-fit base (ALTA1203_s1) | 38.71 | 39.51 | 98.14 |
| PHerc1203 | REFINA | 54.06 | 54.93 | 98.14 |
| PHerc1203 | REFINA-K | 53.84 | 54.74 | 98.14 |
| PHerc1203 | HerculeX hx6 | n/a | 37.08 | 97.54 |
| PHerc1203 | HerculeX hx6 + REFINA (development only, 72 pieces; descriptive) | 52.28 | 57.17 | 97.36 |
| PHerc1218 | Spiral-fit base (A9a_s1) | 39.18 | 40.48 | 98.90 |
| PHerc1218 | REFINA | 54.00 | 55.36 | 98.90 |
| PHerc1218 | REFINA-K (development only, all 85 windings) | 53.88 | 55.27 | 98.90 |
| PHerc1218 | HerculeX hx6 (hx6_banda_theta) | 31.44 | 33.48 | 95.95 |
| PHerc1218 | HerculeX hx6 + REFINA (development only, 24 pieces; descriptive, no null) | 45.90 | 52.64 | 96.11 |
| PHerc1218 | Surface snap of A9a_s1 (snap_to_surface.py from villa PR #2712, closed unmerged) | 31.54 | 31.95 | 69.88 |

- (a) is the report's rule: minimum over windings, one candidate per winding. It is n/a for surfaces without separate windings.
- (b) is the minimum over all candidate sheets within 14 voxels; it adds 0.79 points (1203) and 1.30 points (1218) to the base, so compare (b) with (b).
- (c) is the share of points that have any candidate in reach; points without one count as misses in (a) and (b).

HerculeX hx6 is below the spiral-fit base overall on both scrolls (37.1 vs 39.5 on 1203; 33.5 vs 40.5 on 1218, rule b) and above REFINA in one of the three zones of the side-by-side figures (1203 p10; Figure 1). On the HerculeX hx6 surface of PHerc1203 (development patches only), REFINA raises the paper-rule ≤ 2 vx share from 36.3 % to 52.3 %. Run on the same 72 pieces with the m7 field shuffled by blocks, REFINA gives 34.0 %, below the unrefined surface: the gain requires m7 in its own position (one null replicate, no percentile claimed). On our own sheet-repeat measure (share of surface nodes with a node of another winding within 2 vx along the normal and 3 vx laterally; development domain of 1203), REFINA raises the base's 5.2 % to 13.8 % and REFINA-K to 6.4 %; hx6 sits at 5.2 % (4.5 % on CT-covered nodes) once coincident duplicates of overlapping HerculeX tiles are removed.[^c2] The definitions are ours and are not comparable with repeat or papyrus-proximity figures published by others. The 1218 HerculeX surface is hx6_banda_theta, the only one on disk. The surface snap (the `snap_to_surface.py` script of villa PR #2712, which was closed without being merged, run on A9a_s1 against m7_1218_L2) covers 69.9 % of the points and its le2 counts the uncovered ones as misses. 1218 base and REFINA reproduce the report's development values to 0.04 and 0.03 points (39.18 vs 39.22; 54.00 vs 54.03); the cause was not found. GrowPatch (one 8.29 cm² surface, 2.6 M points scored; removed from Table 2, kept in the appendix on Fig. 4 provenance): one run with public parameters, not the organizers' output. REFINA-K was run on PHerc1218 in development only (18 Dec, all 85 windings of the cut) and never on its test set; on 1218 development REFINA-K is not better than REFINA (53.92 vs 54.03 under the report's rule in the original run; 53.88 vs 54.00 in the Table 2 recomputation), matching 1203 (−0.21 ± 0.23). The snap exists only for 1218. The 1203 base was fitted with no field and no snap (`campo=ninguno`, 15 Dec); the 1218 base was fitted with the m7_1218_L2 field, and REFINA-1218 reads that fitted mesh, not the snapped one (the snap's own report names the fitted mesh as its input).

[^c2]: Before removing the duplicates the hx6 repeat share read 9.9 %: coincident duplicates inflate the repeat rate.

## 6. Limits and failure cases

- **Numbering diagnostics (development only, sealed before running).** Two tests on the fits themselves both came out mixed by their bars: missing m7 explains a small, reproducible part of the numbering breaks (odds ratio 1.59 on PHerc1203 across six seeds and 1.67 on PHerc1218, above the block-shuffled nulls and below 2), and fits differ in numbering by thousands of constant-offset regions, never by a few pieces and never beyond the structural bars that an Archimedean spiral does cross. Details and numbers in the appendix (Numbering diagnostics).
- **42–46 % of the points are still more than 2 voxels away.**
- **Tail.** Beyond about 7 voxels the REFINA curve drops slightly below the base: at 8 voxels, 94.9 % vs 95.1 % on 1203 and 94.3 % vs 94.7 % on 1218. Past 12 voxels, among points with a surface candidate, the count goes from 4,378 (base) to 9,043 (REFINA) on 1203 and from 1,967 to 3,972 on 1218 (Figure 3 caption).
- **Stability under domain truncation.** REFINA cuts solved separately on adjacent sectors agree within 1 voxel on 96.9 % of the 64-voxel overlap (309,798 nodes; permuted-unary floor 30.5 %). This is stability with the same m7 unary and normals, not agreement between independent data.
- **Patches that do not gain.** 11 of the 219 development patches of PHerc1203 have Δle2 ≤ 0; the lowest is −4.7 points (Figure 6).
- **Seams.** On a vertical seam of the base mesh (PHerc1218, Fig. 1, p90), REFINA zig-zags across neighbouring windings, even though that patch gains 33 points.
- **Merged windings and zig-zag.** Several refined windings can collapse onto the same bright band (PHerc1218, Fig. 1, p10 zoom). le2 does not penalise this, so we measured it on every node of the cut domain, with no reference data, using definitions sealed before measuring (md5 01a8fadf79a37d537be696655f5c82be, 18 Dec 19:33). A node is "stuck" if its separation from the next winding falls below half the local base separation; zig-zag is the share of nodes on edges in alternating saturated runs (|Δd| = 1 voxel) of length ≥ 2. Shares of nodes, in %:

  | Scroll, set | stuck, base | stuck, REFINA | stuck, null replicate r000 | zig-zag, REFINA | zig-zag, null r000 |
  |---|---|---|---|---|---|
  | 1203, development | 4.0 | 13.6 | 12.2 | 20.5 | 18.7 |
  | 1203, test | 5.5 | 14.2 | 12.6 | 22.5 | 20.3 |
  | 1218, development | 3.0 | 14.4 | 12.4 | 19.9 | 18.4 |
  | 1218, test | 3.4 | 13.7 | 12.4 | 21.5 | 18.9 |

  REFINA raises the stuck share 2.6 to 4.8 times over the base. The null replicate (m7 from other blocks) also rises, by 7.1 to 9.4 points against 8.7 to 11.4 for REFINA, so most of the rise does not depend on m7 being in the right place. Zig-zag is not defined for the base (no displacement). Figure 5 shows one example of each.
- **Part of the fit lies in air.** With a rule written before counting (level-0 CT below the highest threshold that leaves at most 2 % of development reference points under it), 20.6 % of the PHerc1203 development nodes with local level-0 CT are in air (threshold 71; the local CT covers 26 % of the development nodes, which is not a random sample) and 14.1 % on PHerc1218 (threshold 78; full coverage). REFINA moves a node by at most 5 voxels and cannot fix these.
- **Neighbouring windings are refined independently unless `--joint` is set.** Plain REFINA enforces no order or separation between surfaces. REFINA-K ships in the same package as `--joint` (off by default; recommended when neighbouring windings are refined together). In development, REFINA-K, which refines three neighbouring windings jointly with a penalised (soft) minimum separation, cuts absolute pinching from 12–13 % to 5–7 % of nodes (base 4–6 %) and crossings into the next winding from 2.5 % to 0.6–1.0 %, at a cost of 0.1–0.2 points of le2 and 1.0–1.2 points of le1; zig-zag is unchanged (~20 %). Its preregistered test on the upper part of PHerc1203 is in Section 3.1.
- **The PHerc1218 test was not fresh.** All 51 test patches had been scored with another fit on 13 Dec.
- **Fig. 4 is one scroll and one region.** The organizers' winding-inference model has no public output for PHerc1203 (S3 listing of 19/12/2026), so that column is absent. The GrowPatch column is one run of ours with the public parameters, not the organizers' output.
- **Shared reference data.** The ATLAS reference surfaces also entered the training of public models (ATLAS-H; winding_surface_model v3, whose author confirmed that everything below the reserved third was used). REFINA does not use those models. The m7 surface model itself was trained by the organizers on segments of several scrolls; by their statement of 3 Dec 2026 none of its training data intersects the reserved regions, and the competition scrolls contribute "a very small amount of PHerc1447 and PHerc0800". PHerc1203 and PHerc1218 are not named in that statement, and we hold no list of m7's training segments.

![Figure 5a](figs/fallos/fig8_pegada_ejemplo.png)

![Figure 5b](figs/fallos/fig8_zigzag_ejemplo.png)

**Figure 5.** Two REFINA failure examples from PHerc1218 development blocks, each chosen by a fixed rule without looking at images. (a) Stuck windings: XY slice of the CT at z = 11362, 256 × 256 voxels, base mesh at left, REFINA mesh at right. Circles mark REFINA nodes within ±1.5 voxels of the slice whose separation along the normal to the next winding falls below half the local base separation (median over an 8 × 8-node tile), while the same node is not stuck in the base. Rule: the (z/64, x/256, y/256) cell of development blocks with the most such nodes (2,479) that has local CT. In the two bands where the base already packs many windings into one dark gap, REFINA pulls neighbours onto the same sheet; lower down, saw-tooth excursions make adjacent windings touch. (b) Zig-zag: displacement d chosen by REFINA (left) and by the null replicate r000 (middle) on 64 × 64 nodes of winding w084, node spacing about 29 voxels here against a median of about 11 for this scroll; below, d along the dashed row. Rule: among development-block windows of 64 × 64 nodes (step 32) with more than 90 % of nodes in the domain, the one with the most nodes on edges in alternating saturated runs of length ≥ 3 (801 nodes).

![Figure 6](figs/fig6_galeria_menor_ganancia.png)

**Figure 6.** The six PHerc1203 development patches with the lowest Δle2 that pass the written exclusions, drawn like Figure 1 (XY slice at the median z of the patch, 384 × 384 voxels = 3.6 mm; blue base, orange REFINA, green ATLAS points within ±0.75 voxel of the slice); Δle2 and the patch's rank among the 219 are in each title. Rule, written before any image was drawn: order the 219 development patches by Δle2 = le2(REFINA) − le2(base) ascending (ties by name); skip a patch if any of its points lies within 64 voxels of a test-patch point or in z 4096–6144; skip a patch if its download box (the 384 × 384 voxel window times z ± 96) lies within 64 voxels of a test point, touches a test block, or needs a 256-voxel chunk with voxels in a test block for its central 192 × 192 voxels. The written rule first skipped all 11 development patches with Δle2 ≤ 0 (ranks 1–11, −4.7 to −0.0 points), nine for lack of local CT. For those nine we checked the download box: four passed and we downloaded their level-0 CT (18 chunks, 114 MB over the network, from the public PHerc1203 volume); five failed the box check and were dropped, and the rule moved on to the next patches by Δle2 (ranks 14 and 15, +0.6 and +0.7 points). Dropped at the box check: rank 1 x02870-y04353-z10146 (−4.66; a central chunk holds voxels of a test block), rank 5 x02793-y04370-z10061 (−0.75; same), rank 7 x03770-y04330-z06605 (−0.19; the box touches test block 0), rank 9 x05204-y03898-z08420 (−0.08; the box touches test block 15), rank 10 x03015-y03199-z08976 (−0.07; a test point 14 voxels from the box). The two patches excluded before any CT question are listed but not drawn: rank 2 x02926-y03799-z08975 (−2.77; a test point 51 voxels from the patch) and rank 11 x03236-y02346-z06218 (−0.04; touches the reserved band z 4096–6144). Encoding: blue lines are the base fit, orange lines the fit after REFINA, green dots the ATLAS reference points of the patch within ±0.75 voxel of the slice; every panel has local CT over its whole window. The points are from development patches only; no test point is drawn. Unlike Figure 4, which shows no reference points, this figure draws them so the reader can see where the surface is supposed to be. What the panels show: REFINA lowers le2 in the first four (−2.2, −0.9, −0.4, −0.2 points) and raises it in the last two. In panel 2 the orange curves zig-zag across several windings (the saturated-edge mode quantified in Section 6). In panels 3, 4 and 5 the reference points lie between the fit's windings, where neither the base nor the REFINA curve passes: in the slice plane their median distance to the nearest curve is 10.7, 11.4 and 11.5 voxels for the base and 11.4, 10.9 and 10.7 voxels for REFINA, beyond the ±5 voxel label range, so REFINA cannot reach them (this is a distance in the slice, not along the normal). Here the base fit is about half a winding away from the reference points (le2 0.5–5.5 %; the points sit at 0.36–0.43 of the in-slice gap between neighbouring base curves); a displacement bound of ±5 voxels cannot reach them, so REFINA neither helps nor is expected to. In panel 1 the 2.2-point loss is not visible at this scale.

- **Share on papyrus is a floor, not a score.** On one 3 × 3 cm region of PHerc1203 the share of nodes on papyrus-like CT is 68.7 % for the spiral fit, 70.1 % after REFINA, and 81.7 % for a grown surface that lies mostly on the neighbouring winding. A surface can sit on papyrus and on the wrong sheet. We report papyrus measures beside the distance to reference points, never instead of it, and we do not set numbers from one scroll against numbers from another.
- **Ceiling of the unary.** On the 219 development patches of PHerc1203 (17 Dec, development only), the best graph cut with the distance-to-m7 unary alone (U = 10) reaches 62.4 % of reference points within 2 voxels against the base's 38.7 %; with the m7 field mirrored about the fit (a post-hoc check, not preregistered) the ceiling falls to 43.8 %, so most of the attainable gain is information from m7's position, not smoothing.

## 7. Related work

- **recto-field-snap v2.0.3** (stephen-side, MIT; ScrollPrize/villa PR #2842), a CPU post-refiner of spiral fits. It reports ink coverage on PHerc Paris 4 gen-19 rising from 262.20 to 301.64 cm² (+15 %) over 4 bands. We do not compare against it on our patches, because its main preset requires the surface-recto prediction, which does not exist for PHerc1203 or PHerc1218 in the public bucket. A direct comparison is pending.
- **reader-v5 `--refine-tifxyz`** (Discord, Dec 2026), which moves a tifxyz mesh onto the ink it detects: a public tool for the same last-mile step, with the ink model itself as the witness. Compared on the development patches in §3 (43.7 % at default settings, 48.3 % with the forward direction forced, against 53.0 % le2).
- **Surfnet and a recto local solver** by Mihajlo Nestorović (November progress prize), which extends patches and snaps them to the surface.
- **HerculeX and HercUnwrap** (November progress prizes), which extract surfaces from CT and fit a winding field.

## 8. Use and reproduction

```
pip install .                 # numpy, scipy, tifffile, zarr, numba; builds the optional mbk extension if a C++ compiler is found
pip install .[remote]         # http(s):// and s3:// volumes
pip install .[test] && pytest
refina --tifxyz IN_DIR --m7 VOLUME.zarr --out OUT_DIR [--cap 1.0 --labels=-5:5:0.5 --grid 2]
```

- **Input.** `--tifxyz` takes one tifxyz directory (`x.tif`, `y.tif`, `z.tif`, `meta.json`) or a directory holding several; with several, each is written to `OUT_DIR/<name>/` and `--include` / `--exclude` select by name. `--m7` takes a zarr array indexed (z, y, x), local or URL; for an OME-Zarr group, `--level` picks the level (default 0). Values are divided by `--scale` (default 255) and the sheet threshold is 0.5 of that. `--zmin/--zmax` restrict the solved band.
- **Output.** A tifxyz with the input grid and invalid nodes (−1), so it opens in VC3D like any segment; `meta.json` is copied with its `bbox` recomputed and a `refina` entry with the parameters. `OUT_DIR/refina_summary.json` gives, per surface, the node count, the share of nodes with a sheet crossing, the share at the ±5-voxel bound and the share of neighbour pairs at the cap. `--save-labels DIR` writes the labels.
- **Back ends.** `--solver dinic` (default; our Dinic implementation compiled with numba, no compiler needed), `mbk` (Boykov–Kolmogorov, MIT, needs the compiled extension; stops with an error if it is missing, never falls back) and `pymaxflow` (optional, GPL, installed separately and not shipped). When two back ends return different labels at equal energy, the labels are alternative optima at ties.
- **Tests.** `tests/` checks the solver against exhaustive enumeration, the tifxyz round trip, and recovery of a synthetic flat sheet. Python ≥ 3.10, CPU only.
- **Limits of the package.** A node more than 5 voxels from the sheet cannot reach it; where m7 has no sheet within ±8 voxels the node stays put or follows its neighbours; normals are those of the input and are not recomputed; valid nodes next to invalid ones keep their position.
- **Time.** Solver time in the runs behind this report: 752.7 s on PHerc1203 (86 windings, 19.6 M nodes) and 1,387.9 s on PHerc1218 (85 windings, 17.5 M nodes).
- **Numbers.** `results.json` holds every number of this report.

Solver equivalence (reproducibility): md5 of the concatenated label arrays, identical for PyMaxflow and the released Dinic solver — PHerc1218 `247e5dac100e88a2e770f70d6a9e7006` (85 windings, 17,517,086 nodes), PHerc1203 `1df7f3fc335bb14911f1e282593ab2ca` (86 windings, 19,622,936 nodes); md5 of the per-winding label files concatenated in sorted order.

The REFINA unary uses the public full-volume m7 surface prediction for PHerc1203 and PHerc1218 (ScrollPrize, 9 µm, generated 2026-05-06, no TTA); the Grand Prize has no crop rule.

Its tests run on synthetic data: 473 passed and 40 skipped in 14.9 s on a laptop CPU (Python 3.12, 24 Dec). All 40 skips are one parametrized test (`tests/test_solver.py`, 40 seeds) that compares the optional C++ solver `refina._mbk_ext` with the released Dinic solver and is skipped when the extension is not built; the solver-equivalence md5 above covers the same comparison on the real scrolls.

## Appendix: protocol

- PHerc1203: PREREG with amendments 1 and 2. Test looked at once on 17 Dec (test-cut result file md5 45e74928…).
- PHerc1218: PREREG md5 22e53a8d…, written 18 Dec 09:04, before any cut. Null of 100 permutations with seed 1412. The test was looked at once on 18 Dec at 18:58 (test-cut result file md5 ff287553…).
- Red-team rules: 1218 16f1e4b8…; 1203 e9b14482….

## Appendix: numbering diagnostics (E1, E2)

Sealed tests on the fits themselves (development only, no ATLAS truth). Original wording of the Section 6 bullet of 24 Dec:

- **We do not claim the scroll is evidence-limited, nor the opposite.** Two sealed tests on the fits themselves (development only, no ATLAS truth) both came out mixed. E1: missing m7 explains a small, reproducible part of the numbering breaks (odds ratio 1.59 on PHerc1203 across six seeds, 1.67 on PHerc1218; all above their block-shuffled nulls, all below 2; among break pairs 21 % have a node without an m7 sheet against 14 % by chance). E2: between fitters and fit variants, winding numbering differs more than between seeds (constant-offset regions 4.2–9.9× the seed value, agreement 0.79–0.83 against 0.88), but in no case by few pieces and in no case beyond the structural bars; an Archimedean spiral at the fit's pitch does cross them (agreement 0.50), so the instrument separates a wrong numbering from a right one. The XL fit sits at the structural edge on both measures (0.7874 vs 0.7812; 67,617 vs 68,280 regions).

Read without the bars (descriptive): between fits, a few dozen constant-offset regions cover half the matched area (10–55 regions; 2–5 between two seeds of the same fit), and the 480 largest cover 73–80 % (88 % between seeds). The remaining ~10 % is fragmented even seed to seed (90 % needs 5,600–10,000 regions between seeds). Stitching integer offsets on the few dozen largest regions would therefore align most of the area; we have not tried it. Missing m7 is the excess in about 7 of the 21 % of break pairs with a missing node, so it is not the main cause of numbering breaks.

## Appendix: Table 1

Share of test ATLAS points within 2 voxels of the surface, per test block. Blocks are fixed spatial blocks (45° azimuth sector around the umbilicus × half of the z band), closed before REFINA was run. Interval: block bootstrap of the total Δ (2000 replicates, seed 20261218, percentile 95 %). The two scrolls are never pooled.

PHerc1203 — sealed test set, never seen before (17 Dec)

| Block | Azimuth sector | z half | Patches | Points | le2 base (%) | le2 REFINA (%) | Δ (points) | Null p50 (%) |
|---:|:---:|:---:|---:|---:|---:|---:|---:|---:|
| 0 | 0-45° | lower | 26 | 305,303 | 37.9 | 52.0 | +14.1 | 35.2 |
| 4 | 180-225° | lower | 13 | 152,192 | 42.0 | 55.9 | +13.9 | 37.9 |
| 11 | 135-180° | upper | 5 | 64,992 | 27.3 | 44.9 | +17.5 | 25.3 |
| 15 | 315-360° | upper | 23 | 299,328 | 44.9 | 66.6 | +21.8 | 40.8 |
| **All 4 blocks** | | | **67** | **821,815** | **40.4** | **57.5** | **+17.1** [+14.1, +21.0] | 36.7 (p95 37.5) |

PHerc1218 — test set already seen with another fit (A9a) on 13 Dec

| Block | Azimuth sector | z half | Patches | Points | le2 base (%) | le2 REFINA (%) | Δ (points) | Null p50 (%) |
|---:|:---:|:---:|---:|---:|---:|---:|---:|---:|
| 1 | 45-90° | lower | 9 | 89,597 | 37.0 | 55.4 | +18.4 | 33.9 |
| 4 | 180-225° | lower | 15 | 156,500 | 33.7 | 52.6 | +19.0 | 32.9 |
| 14 | 270-315° | upper | 1 | 12,064 | 44.2 | 72.1 | +27.9 | 43.6 |
| 15 | 315-360° | upper | 26 | 302,644 | 39.9 | 55.4 | +15.5 | 37.9 |
| **All 4 blocks** | | | **51** | **560,805** | **37.8** | **55.0** | **+17.2** [+15.7, +20.7] | 35.9 (p95 36.8) |

Four test blocks per scroll. Patch-level bootstrap of Δ (secondary, ignores the spatial blocking): [+14.4, +20.0] on PHerc1203, [+14.1, +20.6] on PHerc1218. PHerc1218 block 14 holds a single patch. With four blocks the block bootstrap can draw few distinct resamples, so its interval is coarse.

## Appendix: Fig. 4 provenance

Everything below belongs to Fig. 4.

### Surfaces, sources and versions
- Spiral fit (base): ALTA1203_s1 (our fit), winding w075. REFINA: our graph-cut refinement of that fit. HerculeX hx6: `PHerc1203-hx6-20250820131727` tifxyz. All three unchanged from version 3.
- GrowPatch on m7 (ours, new in version 4): `vc_grow_seg_from_seed` and `vc_gen_normalgrids` from the ScrollPrize/villa release tag `latest` (2026-12-18), asset `VC3D-728f25b-2026-12-18-linux-x86_64.AppImage`, sha256 c1d48d6e8c8ce1e95960c402e84526fee4328cd269bf678673cdb67ef02c0267.
- The organizers' winding model (`winding_surface_model`, public checkpoint since 8 Dec 2026): no output of it is public for PHerc1203 (S3 listing of 19/12/2026) and we did not run it, so that column is absent.
- The organisers' lasagna normal field is public for PHerc1203 and PHerc1218. Our base spiral fit agrees with it in orientation (median in-plane angle 4.4° on 1203, 3.6° on 1218; 78 % / 86 % of nodes within 10°; shuffled-pair null 15–35 %). REFINA moves nodes along the fit's fixed normal and so inherits this orientation (4.3° / 3.5°). HerculeX hx6 agrees more closely (2.2–2.4°). Lasagna is an alternative input to the refinement, not a competing surface.
- The 22 public GrowPatch segments of PHerc1203 (`segments/raw/auto_grown_*`, September–October 2025, seeded on a structure-tensor field, not on m7) are not drawn: one has 0.65 % of the region's nodes within 40 voxels, the other 21 have none.

### GrowPatch run (one run, no tuning)
- Input: our local copy of the public m7 surface prediction of PHerc1203 (`20250820131727-surface-20260413222639-surface-m7-L0-th0.2`): the chunk box z 44–58 × y 10–17 × x 7–20 (voxels z 8448–11327, y 1920–3455, x 1344–4031) holds 15 × 8 × 14 = 1680 chunks of 192³ voxels; 1638 were on our machine and 42 were read as empty.
  - All 42 lie in x chunks 7–10 and y chunks 10–13 (the north-west corner of the box). Their voxel boxes are listed in `figs/fig4_m7_missing_chunks.txt`. None contains a node of the region on w075; the nearest is 276 voxels from a base node and 285 voxels from a node of the grown surface. All 42 also return HTTP 404 on the public bucket (empty chunks are not stored), so downloading them would add nothing and the run was not repeated.
- Normal grids: `vc_gen_normalgrids` on that window, all defaults (level 0, spiral step 20, grid step 64, threshold 1, three directions), generated by us: 32 665 slices, 1.2 GB; no public grid was used.
- Seed (x y z) = (2480, 2760, 9904): the region's centre node on w075 snapped to the nearest m7 voxel (1 voxel away). Parameters: 75 generations, `min_area_cm` 0.3, one thread, `--rng-seed 1`, voxel size 9.362. Generations, minimum area and thread count are those of the organizers' public run `auto_grown_20250923163217042`; their structure-tensor direction field (weight 0.05) was not available and was not used. CPU only; 988 s wall time (the tool reports 981 s).
- Startup repair: the first launch failed because the tool needs a pyramid level 1 in the volume; we added empty arrays for levels 1–5 and relaunched with the same parameters and seed. The first launch produced no surface.
- Result: one surface of 8.29 cm², 21 904 valid nodes at 20-voxel spacing, saved as `auto_grown_20261220165127513`.
- Position relative to w075 (densified surfaces, 19 309 nodes inside the region's bounding box): median distance to w075 34.6 voxels (quartiles 15.3 and 161.3). Two reference surfaces for w075 give two shares of those same nodes within 6.9 voxels of it: 6.2 % against the region's patch of w075 (densified sixfold), 7.3 % against all of w075 within the bounding box plus 80 voxels (densified fourfold, the same pass as for the other windings). Share of those nodes within 6.9 voxels of each winding, with the second reference: w076 30.3 %, w077 8.0 %, w075 7.3 %, w078 4.1 %, w074 3.8 %. Even the first generations (0–30) have a median distance of 15–19 voxels to w075. The coverage figure of the caption (5 %) is the share of base pixels with a grown-surface point within half a sheet spacing (6.9 voxels): 4.8 % of pixels, 4.9 % of base nodes. Where present, the grown surface sits a median 1.6 voxels from the base along the normal (90th percentile of the absolute offset 6.0).
- Resampling on the base grid is the one used for hx6: each base pixel takes the nearest point of the surface, drawn only within half the local sheet spacing.
- Exclusions applied node by node to the grown surface: 1 841 nodes in REFINA test blocks 0, 4, 11 and 15, 0 in z 4096–6144, 66 within 64 voxels of a test point (1-in-7 subsample); 1 843 of 21 904 nodes masked in total, 540 of them inside the region's bounding box. Masked nodes are neither drawn nor used for the resampling. Local CT in test blocks is treated as missing.
- Level-0 CT at the nodes (tiebreaker, seen data only, CPU): trilinear sampling in the local level-0 cubes, the same function for all rows, CT inside REFINA test blocks treated as missing; air rule 2 for PHerc1203 (threshold 71, described below).

  | Nodes | n | with local CT | CT > 71 | CT ≤ 71 | median grey |
  |---|---|---|---|---|---|
  | w075 base nodes of the region | 14 125 | 100 % | 68.7 % | 31.3 % | 112 |
  | REFINA nodes (same grid) | 14 125 | 100 % | 70.1 % | 29.9 % | 115 |
  | GrowPatch nodes inside the region's bounding box, after the exclusions | 18 808 | 81.6 % | 81.7 % | 18.3 % | 120 |
  | GrowPatch nodes within 13.7 voxels of w075 (one sheet spacing) | 4 000 | 100 % | 83.3 % | 16.7 % | 122 |

  The fractions are over nodes with local CT. The box set includes nodes on other windings and 18 % of it has no local CT, so it is not a like-for-like sample of the base set; the second GrowPatch row is closer to the base footprint. The numbers say that the grown surface passes through brighter (papyrus-like) CT than the fit at its nodes; they do not say which of the two is on the intended sheet. GrowPatch only places nodes where m7 detects a sheet, so its nodes sit on papyrus partly by construction, while the fit covers the whole region; the comparison is therefore not like-for-like.
- An earlier version of this appendix estimated the share of nodes on w076 at 6.6 %; that figure used the coarse base nodes (about 26 voxels apart) and was wrong. The 30.3 % above uses surfaces densified fourfold (other windings) and sixfold (w075).

### Details of the earlier versions (unchanged)
XY slice.
- The slice is taken at whichever of two planes gives more CT along the base curve: the region's central z (9904) or the stored full plane at z = 9216. Both now have CT on 100 % of the curve; the rule keeps the first on a tie, which is the central z, 9904. (In the version without downloaded CT the slice was at 9216.)
- To keep test patches out of view, the slice shows CT only within 48 voxels of the region's base curve (light grey elsewhere). The code checks that no test point within ±32 voxels of the slice falls inside that band.

Coverage.
- For this version we downloaded the level-0 CT around the region: 190 cubes of 256³ voxels from the public PHerc1203 volume (20250820131727, 9.362 µm), 0.89 GB over the network and 3.2 GB on disk. They are added to the 92 cubes already stored from an earlier task. The cubes cover the region's surface with a 64-voxel margin, plus the slice boxes of the XY panels of Fig. 4.
- Two cubes in that set contain voxels of REFINA test block 15 and were not downloaded. Wherever CT from older cubes falls in a test block, it is treated as missing. None of the rendered pixels or slice pixels shown falls in a test block.
- Local CT now covers 100 % of the region in the base and REFINA renders, and 100 % of the XY curve.
- About a third of the region (34 % of the base render) lies at the grey level of air, not papyrus: the right edge and the upper right of panels a and b. There the spiral fit, and REFINA with it, pass through empty space between parts of the scroll; the hx6 is absent there as well.

How common this is (air).
- Rule 1 (PHerc1203 only). Level-0 CT below 85, the threshold of this figure, transferred to level-3 CT (75 µm) by calibration in this region. Result: 21.2 % of 14.1 million development nodes are in air.
- Rule 2 (both scrolls, written after the first rule failed on PHerc1218). Level-0 CT only. The threshold is the highest value that leaves at most 2 % of the development ATLAS reference points below it.
  - On PHerc1203 the threshold is 71 and the local level-0 CT covers 26 % of the development nodes. Of those nodes, 20.6 % are in air: 12.3 % with an m7 sheet within ±8 voxels, 35.5 % without one.
- The two numbers use different thresholds and different node sets and are not comparable. On the same 3.7 million nodes as rule 2, level-0 CT below 85 gives 25.6 % in air.
- This region lies in block 12 of PHerc1203. Among the blocks with level-0 CT, block 12 has the most air (51.5 % of its covered nodes), so the region shown is the worst case. The other covered blocks range from 9.6 % to 23.8 %.

- The hx6 mesh is resampled onto the base grid: each base pixel takes the nearest hx6 point. It is drawn only where it lies within half the local sheet spacing of the base (6.9 of 13.7 voxels).
  - That holds on 26 % of the region (blue-grey elsewhere).
  - Where it holds, the hx6 sits a median 0.5 voxels from the base along the normal; the 90th percentile of the absolute offset is 4.6 voxels.
- REFINA moved 46 % of the region's nodes, by at most 5 voxels (90th percentile 3 voxels).
