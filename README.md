# REFINA

REFINA moves every node of a tifxyz surface along its normal onto the nearest sheet of a binary sheet
prediction (for example the m7 surface model), under a hard smoothness cap. The problem is solved as a minimum
cut on an Ishikawa graph. A tifxyz goes in and a tifxyz with the same grid comes out, so the result opens in
VC3D like any other segment.

It was written to pull the windings of a spiral fit onto the papyrus, but it works on any tifxyz folder.

Full report with every figure, control and null: [docs/REPORT.md](docs/REPORT.md). What changed this month: [docs/updates/2026-12.md](docs/updates/2026-12.md).

## Results and side-by-side comparisons with existing surfaces (December 2026)

On PHerc1203, a sealed test set of 67 patches (821,815 ATLAS points), the share of ATLAS reference points within 2 voxels of the surface (le2) goes from 40.4 % (spiral-fit base) to 57.5 % with REFINA, Δ +17.1 points with a block-bootstrap 95 % interval of [+14.1, +21.0], against a block-permutation null with median 36.7 % and 95th percentile 37.5 %. On PHerc1218, a test set of 51 patches (560,805 points) that had been scored once before with another fit, le2 goes from 37.8 % to 55.0 %, Δ +17.2 [+15.7, +20.7], null median 35.9 % and 95th percentile 36.8 %; the two scrolls are never pooled ([report](docs/REPORT.md), Section 3, Table 1).


### Comparison table over all development patches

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


The compared surfaces, as the report describes them:

- **Spiral fit (base).** A fit from `spiral-fitting/fit_spiral.py`. ALTA1203_s1 on PHerc1203 was fitted with no field and no snap (`campo=ninguno`, 15 Dec); A9a_s1 on PHerc1218 was fitted with the m7_1218_L2 field, and REFINA-1218 reads that fitted mesh, not the snapped one.
- **HerculeX hx6.** The HerculeX surface. On PHerc1218 it is `hx6_banda_theta`, the only one on disk.
- **Surface snap of A9a_s1.** The `snap_to_surface.py` script of villa PR #2712 (closed without being merged), run on A9a_s1 against m7_1218_L2. It covers 69.9 % of the points, and its le2 counts the uncovered ones as misses. It exists only for PHerc1218.
- **REFINA-K.** REFINA with `--joint`: three neighbouring windings refined together with a penalised (soft) minimum separation. It was run on PHerc1218 in development only, and on 1218 development it is not better than REFINA (53.88 vs 54.00 in Table 2).


In this table HerculeX hx6 is below the spiral-fit base overall on both scrolls (37.1 vs 39.5 on 1203; 33.5 vs 40.5 on 1218, rule b) and above REFINA in one of the three zones of the side-by-side figures (1203 p10; Figure 1). 1218 base and REFINA reproduce the report's development values to 0.04 and 0.03 points (39.18 vs 39.22; 54.00 vs 54.03); the cause was not found.


### XY cross-sections, two scrolls

![Figure 1: XY cross-sections with the base mesh and the REFINA mesh](docs/figs/fig1_cortes_xy.png)

**Figure 1.** XY cross-sections of the CT with the base mesh (blue, spiral fit) and the REFINA mesh (orange, after graph-cut refinement), three zones per scroll. Left pair of columns: PHerc1203 (9.362 µm/voxel). Right pair: PHerc1218 (8.64 µm/voxel). In each pair, the left panel is 1280 × 1280 voxels (1.20 cm on PHerc1203, 1.11 cm on PHerc1218) centred on the patch, with both meshes drawn thin; the dashed square marks the right panel, a 192 × 192-voxel zoom (1.8 mm and 1.7 mm). Green dots are the patch's ATLAS reference points within ±0.75 voxels of the slice. Panel titles give the patch's le2 for Base → REFINA and the difference Δ in percentage points. The three zones per scroll were chosen by a rule fixed before drawing (the patches at the 10th, 50th and 90th percentile of Δle2, with a nearest-covered-rank fallback described in the report). On PHerc1203, flat dark grey means no local CT: the stored CT covers 48–67 % of each left panel and all zoom squares. On PHerc1218, the p90 zone sits on a vertical seam of the mesh, where both meshes are jagged and the REFINA surface zig-zags across neighbouring windings.


### Side by side with HerculeX hx6 and GrowPatch on one region

![Figure 4: four surfaces over the same 3 x 3 cm region of PHerc1203](docs/figs/fig4_lado_a_lado_v4.png)

**Figure 4.** Four surfaces over the same 3.00 × 3.00 cm region of one winding of PHerc1203 (9.362 µm/voxel; w075 of the fit; z 8571–11111): (a) the spiral fit (base), (b) the spiral fit after REFINA graph-cut refinement, (c) the HerculeX hx6 mesh, and (d) a GrowPatch surface grown by us on m7 with public parameters.

- Top row (a–d): flattened render. The central CT layer is sampled trilinearly on each surface at about 2 voxels per pixel, with one common contrast stretch; z increases upward. In (c) and (d) the surface is drawn only where it lies within half the local sheet spacing of the base (blue-grey elsewhere): on 26 % (hx6) and 5 % (GrowPatch) of the region.
- Second row (e–h): the 5 mm square dashed in the top row, enlarged and centred on the selected patch.
- Third row (i): one XY slice at z = 9904, with the intersection curves of the four surfaces drawn over the CT. Thin grey lines are the other windings of the base fit.
- Bottom row (j–l): three 192 × 192-voxel (1.8 mm) zooms of that slice, placed on the base curve at 1/4, 1/2 and 3/4 of its CT-covered extent.

Papyrus fibres are visible in the flattened CT panels (a), (b), (e) and (f). The XY slice (i)–(l) shows each surface as a traced line, so sheet jumps would be visible there.

Coverage on this region: hx6 is present on 26 % of it and GrowPatch on 5 %. Where hx6 is present it agrees with the base fit (median 0.5 voxels). GrowPatch lies mostly on the fit's neighbouring winding (w076: 30.3 % of its nodes within 6.9 voxels; w075: 7.3 %). Which surface is on the intended sheet elsewhere is not determined by this figure. About a third of the region (34 % of the base render) lies at the grey level of air, the right edge and upper right of panels (a) and (b), where the spiral fit, and REFINA with it, pass through empty space. This is one scroll and one region, chosen by a rule written before any image was drawn; no development patch met all its conditions, and the region shown has the graph-cut-domain condition waived (the top third, z > 10240, has no REFINA displacement, so panels (a) and (b) coincide there). No ATLAS reference points are drawn in Figure 4.


### Head-to-head with GrowPatch on all 219 development patches of PHerc1203

We grew one GrowPatch surface per development patch of PHerc1203 (219 patches, 2,597,194 ATLAS points) and scored it against REFINA's exported mesh with the same rule. The rule was sealed before any GrowPatch output existed. Seeding was mechanical: one seed per patch, the m7 voxel nearest the base-fit centre node along its normal within ±7 voxels. 212 of 219 patches got a seed; the other 7 count as no surface. Another 7 seeded runs grew a surface with no candidate near their patch's points, and count as no surface too. GrowPatch used the parameters of our Figure 4 run (75 generations, min area 0.3 cm², one thread, `--rng-seed 1`) on the m7 prediction, with normal grids we generated. There was no tuning and no retouching. A point is a hit if a surface lies within 2 voxels of it along the normal, among candidates within 14 voxels (rule (b) of Table 2, the same absolute lateral tolerance for both meshes). Standard errors come from a block bootstrap over 118 spatial blocks (256-voxel cubes, 2,000 resamples).

| Surface | le2, all development points (%) | Points covered (%) | le2 on the points GrowPatch covers (%) |
|---|---:|---:|---:|
| REFINA, exported mesh | 53.68 | n/a | 56.80 |
| GrowPatch, one seed per patch | 32.18 | 74.13 | 43.41 |
| Difference (REFINA − GrowPatch) | +21.51 (block SE 1.78) | | +13.39 |

The REFINA row of Table 2 (54.93 %) is the label field. The exported mesh scores 53.68 % under the same rule; the 1.24-point gap comes from exporting to a tifxyz grid.

REFINA leads by 21.51 points (12.1 times its block SE of 1.78). With 512-voxel blocks, or allowing for correlation between neighbouring blocks, the SE is 1.9–2.3 points (9.5–11.2 times the SE). It also leads on the points GrowPatch covers, by 13.39 points. Per patch, REFINA scores higher on 173 of 219 and GrowPatch on 46. Where GrowPatch grows over its whole patch the gap is small: on the 117 patches where it covers at least 95 % of the points, REFINA has 60.80 % and GrowPatch 55.91 %, and GrowPatch is higher on 46 of the 117.

The first run of the sealed verdict script crashed before printing any number: the scorer had no case for a patch whose GrowPatch surface has no candidate near its points. A one-line fix, written down with a timestamp (26 December 2026, 19:27:02 −05:00) before the rerun, scores such points as uncovered, the treatment the sealed rule gives a patch without a surface. On synthetic input the fixed scorer reproduces the original's output exactly wherever the original ran. The verdict above comes from the rerun.

REFINA's settings were chosen on these development patches; GrowPatch was not tuned. GrowPatch was confined to a window of m7 chunks around the development points, which, if anything, helps it. le2 rewards lying on the ATLAS winding, not on the ink. A GrowPatch run can jump to a neighbouring winding (Figure 4). Under this rule a jump costs coverage of the true winding, with no other penalty. 0 runs were deleted by the tool's own minimum-area check and count as no surface. Per-patch tables: `docs/h2h_growpatch/`.

### The same comparison on PHerc1218 (development patches, descriptive)

We ran the same comparison on the 207 development patches of PHerc1218 (2,491,333 ATLAS points, 109 spatial blocks). Seeding, GrowPatch parameters, the scoring rule and the bootstrap were those of the PHerc1203 run, unchanged. Our forecasts were written down before any GrowPatch surface existed (26 December 2026, 21:58:41 −05:00). This row is descriptive: no rule was sealed for it, and REFINA's settings and the base fit were made on these same development patches.

| Surface | le2, all development points (%) | Points covered (%) | le2 on the points GrowPatch covers (%) |
|---|---:|---:|---:|
| REFINA, exported mesh | 54.77 | n/a | 55.67 |
| GrowPatch, one seed per patch | 32.66 | 78.50 | 41.61 |
| Difference (REFINA − GrowPatch) | +22.11 (block SE 1.91) | | +14.06 |

The 94 patches where GrowPatch covers less than 95 % of the points hold 46 % of the points and account for 91 % of the gap. Counted by points, half of the gap (11.07 of 22.11) comes from points GrowPatch does not reach and half from points it does. On the 113 patches where it covers at least 95 % of the points (a subset chosen after the fact on GrowPatch's own coverage), REFINA has 58.63 % and GrowPatch 55.08 %, a gap of 3.55 points (block SE 1.74), and GrowPatch is higher on 43 of the 113. Over all patches GrowPatch is higher on 46 of 207.

199 of 207 patches got a seed; the other 8 count as no surface. 4 seeded runs grew a surface with no candidate near their patch's points (1.47 % of the points) and count as no surface too. The minimum-area check deleted no surface; the 199 grown surfaces measure 6.5–7.5 cm² at the scan's 8.64 µm. GrowPatch ran with the PHerc1203 voxel size (9.362 µm) on this 8.64 µm scan, which affects the areas the tool reports (7.6–8.8 cm² as reported) and its minimum-area cut. Per-patch table: `docs/h2h_growpatch/per_patch_PHerc1218.csv`.


### Provenance of the compared surfaces

The spiral fit (base) is ALTA1203_s1, winding w075; REFINA is our graph-cut refinement of that fit; the HerculeX hx6 surface is the `PHerc1203-hx6-20250820131727` tifxyz, resampled onto the base grid by taking, for each base pixel, the nearest hx6 point. GrowPatch was run once, with no tuning, using `vc_grow_seg_from_seed` and `vc_gen_normalgrids` from the ScrollPrize/villa release tag `latest` (2026-12-18), asset `VC3D-728f25b-2026-12-18-linux-x86_64.AppImage` (sha256 c1d48d6e8c8ce1e95960c402e84526fee4328cd269bf678673cdb67ef02c0267). Its input was our local copy of the public m7 surface prediction of PHerc1203 (`20250820131727-surface-20260413222639-surface-m7-L0-th0.2`); the normal grids were generated by us with `vc_gen_normalgrids` at all defaults (level 0, spiral step 20, grid step 64, threshold 1, three directions), and no public grid was used. The seed is (x y z) = (2480, 2760, 9904), the region's centre node on w075 snapped to the nearest m7 voxel. Parameters: 75 generations, `min_area_cm` 0.3, one thread, `--rng-seed 1`, voxel size 9.362 — the generations, minimum area and thread count of the organizers' public run `auto_grown_20250923163217042`; their structure-tensor direction field (weight 0.05) was not available and was not used. The run took 988 s on CPU and produced one surface of 8.29 cm² with 21,904 valid nodes at 20-voxel spacing. Of the 1680 m7 chunks in the input box, 42 were read as empty (all return HTTP 404 on the public bucket); none contains a node of the region on w075. The GrowPatch column is one run of ours with public parameters, not the organizers' output. GrowPatch places nodes only where m7 detects a sheet, so comparing it with the fit, which covers the whole region, is not like-for-like.


### Fibre traces and winding model

The organizers' winding model (`winding_surface_model`, public checkpoint since 8 Dec 2026) has no public output for PHerc1203 (S3 listing of 19/12/2026) and we did not run it, so that column is absent from Figure 4. The organisers' lasagna normal field is public for PHerc1203 and PHerc1218. Our base spiral fit agrees with it in orientation (median in-plane angle 4.4° on 1203, 3.6° on 1218; 78 % / 86 % of nodes within 10°; shuffled-pair null 15–35 %). REFINA moves nodes along the fit's fixed normal and so inherits this orientation (4.3° / 3.5°). HerculeX hx6 agrees more closely (2.2–2.4°). Lasagna is an alternative input to the refinement, not a competing surface. The 22 public GrowPatch segments of PHerc1203 (`segments/raw/auto_grown_*`, September–October 2025, seeded on a structure-tensor field, not on m7) are not drawn either: one has 0.65 % of the region's nodes within 40 voxels, the other 21 have none. The report contains no comparison against the project's fibre traces.

## Method

For each surface:

1. The native tifxyz grid is densified bilinearly by `--grid` (default ×2). Every dense node `p` gets the
   normal `n(p)` of its bilinear quad. A dense node is valid when the four corners of its native quad are valid.
2. The volume is sampled at `p + s·n(p)` for `s` from −8 to +8 voxels in steps of 0.5 (trilinear, value/255).
3. Along that profile, each run of consecutive samples ≥ 0.5 that does not touch the window border and is at
   most 8 voxels long is a sheet crossing. Its medial axis is the mass-weighted centroid of the run.
4. Each displacement label `d ∈ {−5, −4.5, …, +5}` voxels gets the unary cost

   `U_p(d) = min(distance from d to the nearest run centroid, 6) + 0.01·|d|`

5. The labels are chosen to minimise `Σ_p U_p(d(p))` subject to `|d(p) − d(q)| ≤ cap` (default 1 voxel) for
   every pair of 4-neighbours on the dense grid, by a minimum cut on the Ishikawa construction. Each node gets one
   graph node per threshold `[d(p) ≥ k]`. Column edges carry the unary, and infinite edges
   `[d(p) ≥ k] → [d(q) ≥ k − cap]` enforce the cap.

   The default max-flow solver (`--solver dinic`) is the package's own implementation of Dinic's algorithm. It
   uses float64 capacities and is compiled with numba; the first call compiles it, which takes a few seconds, and
   the compiled code is cached. The returned cut is the largest minimum-cut source set, which is unique for a
   given graph.

   `--solver mbk` uses `mbk_r.h` (a reimplementation of the Boykov–Kolmogorov algorithm, float64 capacities)
   through an optional compiled extension, `refina._mbk_ext`. It is the recommended back end when the extension is
   built: end to end it was 13 to 15 times faster than Dinic on typical and large instances (about 225 000 and 410 000
   nodes, 20 label steps, cap 2; median of 5 runs on a shared 32-core CPU), with the same cut value and the same
   labelling energy. If the extension is not built, `--solver mbk` stops with an error; it never falls back to
   another solver. `dinic` stays the default because it needs no compiler.

   `--solver pymaxflow` uses PyMaxflow (Boykov–Kolmogorov, float capacities) instead, if it is installed. It is
   faster than Dinic, and its cut is the same up to exact ties.
   When two solvers reach the same energy but return different labels (as happened with a scipy back end that was
   tried and dropped), the labels are alternative optima at ties, not an error.
6. Each native node moves by the label of its dense node, along that node's normal.

## Installation

```
pip install .                 # numpy, scipy, tifffile, zarr, numba (+ the optional mbk extension if a C++ compiler is found)
pip install .[remote]         # adds fsspec/aiohttp/s3fs for http(s):// and s3:// volumes
pip install .[pymaxflow]      # optional GPL back end for --solver pymaxflow
pip install .[test] && pytest
```

The `mbk` back end is a compiled extension (C++14, pybind11). `pip install .` builds it when pybind11 and a C++
compiler are available and installs the package without it otherwise; `python -c "import refina._mbk_ext"` tells
which case you are in. Everything except `--solver mbk` works without it.

Python ≥ 3.10. CPU only.

## Usage

```
refina --tifxyz IN_DIR --m7 VOLUME.zarr --out OUT_DIR [--cap 1.0 --labels=-5:5:0.5 --grid 2]
```

- `--tifxyz` takes a single tifxyz directory (`x.tif`, `y.tif`, `z.tif`, `meta.json`) or a directory that
  contains several. With several, each one is written to `OUT_DIR/<name>/`. Use `--include` / `--exclude` (globs
  on directory names) to choose surfaces, e.g. `--exclude '*_spliced'`.
- `--m7` takes a zarr array indexed `(z, y, x)`, as a local path or URL. For an OME-Zarr multiscale group, the
  level is chosen with `--level` (default `0`). Values are divided by `--scale` (default 255), and the sheet
  threshold is 0.5 of that.
- `--labels` takes `start:stop:step` in voxels, inclusive. It starts with a minus sign, so write it with `=`.
- `--zmin/--zmax` limit the solved domain to a z band. Nodes outside it are not moved.
- `--solver` chooses the max-flow back end: `dinic` (default), `mbk` (needs the compiled extension, see Installation) or
  `pymaxflow` (optional, installed separately).
- `--joint` turns on the REFINA-K constraint between neighbouring windings (see below). Recommended when consecutive windings
  are given; without it a warning is printed.
- `--nproc` sets the number of processes for volume sampling. `--jobs` sets how many surfaces are solved in parallel.
- `--save-labels DIR` also writes the labels (`<name>.npy`, int8 on the dense grid, −1 outside the domain).

The output keeps the input grid and invalid nodes (−1). `meta.json` is copied, with its `bbox` recomputed and a
`refina` entry holding the parameters. `OUT_DIR/refina_summary.json` lists, per surface, the number of nodes,
the fraction of nodes with at least one sheet crossing, the fraction of nodes at the label bound (±5 voxels) and
the fraction of neighbour pairs at the cap.

Example on a remote volume:

```
refina --tifxyz paths/ --m7 https://example.org/scroll/m7.zarr --level 0 --out refined/ --nproc 8 --jobs 4
```

Measured on one public PHerc1203 segment (`auto_grown_20251005231446963`, cut to 9,406 vertices, 3.3 cm² at
9.362 µm) with an m7 prediction volume on local disk: 30 s wall time with `--nproc 4` (16 s in the solver, including
the numba compilation of the first call), 0.73 GB peak memory. 83 % of the vertices moved, median |d| 1.0 voxel,
1.5 % at the ±5 voxel bound; 265 vertices with no complete quad were left in place.

The same is available from Python:

```python
from refina.pipeline import Params, refine
refine("paths/", "m7.zarr", "refined/", Params(cap=1.0), nproc=8)
```

## REFINA-K: joint constraint between windings

With `--joint`, each surface is solved together with its neighbouring windings (w-1, w, w+1; the surface names must
end in the winding number, e.g. `w041`) in a single Ishikawa graph, and only the central winding's labels are kept.
For every node p of winding w with a partner q on winding w+1 (nearest node of w+1 within 64 voxels,
|n.m| >= 0.7), the cut must satisfy s(p) >= 0.5 x S_loc(p), where s is the distance along the normal between p moved
and the tangent plane of w+1 moved, and S_loc is the median input separation over the 8 x 8 tile of the refined grid
(tiles with fewer than 16 partnered nodes impose nothing). The requirement is encoded as extra implication arcs of
capacity BIG = 1e3. **It is a soft penalty, not a hard constraint**: each violated requirement costs 1e3 in the
objective, so the solver violates it wherever the unary saving is larger, and where it cannot be met at all. The
run summary and log report, per surface (its block), `joint.violated_in_block` (requirements violated, counted on the
labels) and `joint.big_arcs_paid` (= (flow - energy) / 1e3, the penalties paid). The neighbour cap, the unary and the labels are those of the
plain solve; a partner outside the solved domain is held at d = 0. The constraint is off by default (`--joint`
absent, or `Params(joint=True)` in Python) and works with all three `--solver` back ends. `--jobs` runs the blocks in
parallel. All surfaces are kept in memory at once (the `--batch-nodes` batching is bypassed).

**Recommended when several neighbouring windings are refined together.** On the development domain of PHerc1203, plain REFINA raises our sheet-repeat measure (share of nodes with a node of another winding within 2 voxels along the normal and 3 voxels laterally) from 5.2 % to 13.8 %; REFINA-K keeps it at 6.4 %, at a cost of 0.1-0.2 points of the within-2-voxel share. Zig-zag between neighbouring windings (~20 % of nodes) is unchanged.

Cost: about 1.2-1.5x the plain solve. On PHerc1203 (86 windings, 2 blocks in parallel) the full run took 4,435 s.

Development result: REFINA-K extends this to the upper part of PHerc1203 (z 10240-12288): 39.85 % -> 54.46 % on 124 patches looked at once before with another fit.

## Limits

- **±5 voxel reach.** A node more than 5 voxels from the sheet cannot reach it. It stops at the bound, or
  moves to whatever crossing lies within the window. The summary reports the fraction of nodes at the bound.
- **Holes in the prediction.** Where the volume has no sheet crossing within ±8 voxels, the unary is flat
  apart from the 0.01·|d| pull towards zero. Such nodes stay put, or follow their neighbours only as far as the
  cap forces them to. REFINA does not fill in missing prediction.
- **Neighbouring windings.** The unary only sees the nearest crossing. If the input surface is closer to the
  adjacent winding than to its own, REFINA snaps it onto the wrong sheet, and two input surfaces can end up on
  the same sheet. By default nothing in the cut enforces order or separation between surfaces; the optional
  `--joint` constraint (REFINA-K, below) does, and is off unless requested.
- **Cap saturation.** With a 1 voxel cap on the dense grid, steep corrections are spread over several nodes.
  The summary reports the fraction of neighbour pairs at the cap.
- **Nodes next to invalid ones.** A native node moves only if the native quad of which it is the first corner
  has four valid corners. Valid nodes just above or to the left of an invalid node therefore keep their input
  position.
- The normals are those of the input surface and are not recomputed during the solve.

## Layout

```
refina/      tifxyz I/O, densification, volume sampling, unary, Ishikawa solver, REFINA-K, exporter, pipeline, CLI
tests/       solver vs exhaustive enumeration, tifxyz round trip, synthetic flat-sheet recovery, REFINA-K vs enumeration
```

## Acknowledgements and data

- **m7 surface model.** The binary sheet volume used in development is the output of
  [`scrollprize/surface_m7_nnunet`](https://huggingface.co/scrollprize/surface_m7_nnunet) (Vesuvius Challenge,
  Apache-2.0). It is the nnU-Net component ("m7") of the 1st-place solution of the Kaggle *Vesuvius Challenge – Surface
  Detection* competition; credit goes to its original authors. REFINA works with any binary sheet volume.
- **ATLAS-15k.** [`Qualzz20/ATLAS-15k`](https://huggingface.co/datasets/Qualzz20/ATLAS-15k) (revision `fabd0c5`,
  built from the Vesuvius Challenge open data) served only as an evaluation reference. The package never reads it.
  REFINA's free parameters were chosen on PHerc1203 development patches scored against ATLAS points; the test blocks
  were not used.
- **Method.** The graph construction is that of H. Ishikawa, "Exact optimization for Markov random fields with
  convex priors", *IEEE Transactions on Pattern Analysis and Machine Intelligence* 25(10):1333–1336, 2003
  (doi:10.1109/TPAMI.2003.1233908). The hard smoothness constraint follows the optimal-surface formulation of K. Li,
  X. Wu, D. Z. Chen and M. Sonka, "Optimal surface segmentation in volumetric images — a graph-theoretic approach",
  *IEEE TPAMI* 28(1):119–134, 2006 (doi:10.1109/TPAMI.2006.19).
- **Max-flow.** The default solver implements E. A. Dinic, "Algorithm for solution of a problem of maximum flow
  in a network with power estimation", *Soviet Mathematics Doklady* 11:1277–1280, 1970 (English translation of
  *Doklady Akademii Nauk SSSR* 194(4):754–757, 1970, where the author is spelled Dinitz). It is compiled with
  [numba](https://numba.pydata.org) (BSD licence).
- **mbk back end.** `mbk_r.h` from [patmjen/maxflow_algorithms](https://github.com/patmjen/maxflow_algorithms)
  (MIT, Patrick M. Jensen & Niels Jeppesen; copyright line and licence text in `refina/_mbk/LICENSE.txt`, upstream
  commit in `refina/_mbk/UPSTREAM.txt`), a reimplementation of Boykov–Kolmogorov; Jensen et al. 2022 review. The
  header is included unmodified; `refina/_mbk/mbk_ext.cpp` is REFINA's own binding.
- **Optional back end.** [PyMaxflow](https://github.com/pmneila/PyMaxflow) by Pablo Márquez Neila wraps the max-flow
  code of Y. Boykov and V. Kolmogorov, "An experimental comparison of min-cut/max-flow algorithms for energy
  minimization in vision", *IEEE TPAMI* 26(9):1124–1137, 2004. PyMaxflow is distributed under the GPL. It is not
  a dependency of REFINA and is not included in this repository. It is imported only when `--solver pymaxflow`
  is requested.
- Data: Vesuvius Challenge open data (scrollprize.org).

## Continuous integration

`.github/workflows/ci.yml` installs the package with the optional C++ extension and runs the test suite (including the 40 cross-checks of `--solver mbk` against the Dinic solver, which are skipped where the extension is not built), and builds the Docker image with `docker/build_and_test.sh`.

## Licence

MIT (see `LICENSE`). Dependencies keep their own licences.
