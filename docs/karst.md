# Karst tools (dolines)

The group **Karst landforms (dolines)** of the TopoToolbox QGIS plugin has
three tools:

| Tool | What it does |
|---|---|
| [Detect dolines and measure their morphometry](#1-detect-dolines-and-measure-their-morphometry) | finds the dolines (closed depressions) in a DEM and measures each of them |
| [Doline morphometry (from outlines)](#2-doline-morphometry-from-outlines) | the same measurements for doline outlines you already have |
| [Doline wall asymmetry by bands](#4-doline-wall-asymmetry-by-bands) | percentage of dolines with a steeper northern than southern wall in bands (e.g. 12 bands south → north), and rose diagrams with circular statistics by groups of bands |

These tools are implemented in this plugin (not part of TopoToolbox); the
detection uses TopoToolbox for sink filling. The calculations are in
[`topotoolbox_qgis/karst.py`](../topotoolbox_qgis/karst.py) (numpy / scipy
only, tested on synthetic DEMs) and the QGIS tools in
[`topotoolbox_qgis/algorithms/karst_algs.py`](../topotoolbox_qgis/algorithms/karst_algs.py).
The same descriptions are shown in the help panel of each tool in QGIS.

Lengths are in map units, angles in degrees and azimuths clockwise from
north. The DEM must be in a projected CRS (metres).

---

## 1. Detect dolines and measure their morphometry

Finds dolines in a DEM and measures, for each one:

1. outline, area, depth and volume;
2. the major and minor axes and their azimuths (shape asymmetry);
3. the nadir (lowest point) and its displacement from the geometric centre —
   how far and in which direction;
4. the slopes of opposite walls along every diameter and whether they differ
   significantly, including north versus south.

### How it works, step by step

**1. Reading the DEM.** The whole DEM, or only the
[study area](#study-area-optional) plus a margin. Optionally the DEM is
smoothed first (Gaussian, σ in cells; off by default).

**2. Sink filling.** The DEM is filled with TopoToolbox `fillsinks`, as if
water were poured until every depression overflows. For every cell:

> **depth = filled DEM − DEM**

**3. Doline cells.**

* A cell belongs to a depression when its depth is larger than the
  **rim tolerance** (default 0.1). This keeps DEM noise on flat ground
  around the rim (tiny noise pits) from joining the doline into one huge
  irregular shape. Use about 2–3 × the vertical noise of the DEM.
* Neighbouring cells (8 neighbours) belong to the **same** doline only if
  they have **the same spill (overflow) level**, so that two adjacent dolines
  with different spill points are not merged.

**4. Filters.** A depression is kept only if:

* its depth (spill level − lowest cell) ≥ the *minimum depth* (default 1);
* its area ≥ the *minimum area* (default 10 cells, i.e. 250 m² on a 5 m DEM)
  and ≤ the *maximum area* (if set);
* (by default) it does not touch the edge of the DEM read or NoData, where it
  would be incomplete.

**5. Nested dolines (optional).** With *Split compound depressions*, a
compound depression (uvala) is divided:

1. **h-minima** (Soille 2003) find the minima inside it that are deeper than
   h = the minimum depth, so that a 20 cm pit in the floor does not count as
   a doline;
2. a **marker-controlled watershed** floods the depression upwards from these
   minima and gives every cell to the basin of the minimum that reaches it
   first;
3. each basin's **pour level** is its lowest saddle towards a neighbouring
   basin;
4. a nested doline is made of the cells below its pour level that are
   connected to its lowest cell.

The depression is split only if at least 2 nested dolines result. The
compound depressions can be written to a separate layer.

**6. Outline.** The **closed contour at the spill level minus the rim
tolerance**, interpolated on the DEM (contourpy): sub-cell accuracy instead
of pixel steps (if it fails, the outline of the cells is used). This is the
"filling" definition of the doline boundary of Telbisz et al. (2009).

**7. Morphometry** of every doline — see
[what is measured](#3-what-is-measured-for-every-doline).

### Study area (optional)

* **Extent** — type it, draw a rectangle on the map, use the map view, or
  take the extent of any layer.
* **Polygons** — any polygon layer, e.g. one you draw in a temporary scratch
  layer (*Layer → Create Layer → New Temporary Scratch Layer*); tick
  *Selected features only* to use some of its polygons.
* With both, their intersection is used.
* Only the part of the DEM around the area is read, plus a margin (default
  500 map units, advanced parameter) so that dolines crossing the edge of the
  area keep their full outline. Increase it for very large dolines.
* **Dolines on the edge of the study area**: *centre inside* (default — no
  doline is counted twice in adjacent areas), *completely inside*, or *any
  part inside*.

### Outputs

See [Outputs](#outputs-tools-1-and-2); in addition a **depth raster** and,
when splitting, the **compound depressions**.

---

## 2. Doline morphometry (from outlines)

Measures dolines whose outlines you **already have** (mapped in the field,
digitised on a hillshade, or from another program such as WhiteboxTools):
the same measurements as *Detect dolines*.

1. The polygons are transformed to the CRS of the DEM if needed.
2. The DEM cells whose **centre is inside** the outline belong to the doline
   (holes are excluded).
3. The DEM is sampled every half cell along the outline (bilinear
   interpolation): the rim level `z_rim`, used for depth and volume, is the
   **lowest point of the outline** — the spill point, the same definition as
   in *Detect dolines*. `z_rim_max` and `z_rim_mean` are the highest and mean
   elevations along it.
4. All the measurements of [section 3](#3-what-is-measured-for-every-doline)
   are computed. On outlines produced by *Detect dolines* they give exactly
   the same values.
5. **All original attributes** of your layer are kept, followed by
   `doline_id` and the new fields. Outlines outside the DEM or covering fewer
   than 3 cells are skipped (with a warning).

---

## 3. What is measured for every doline

(*Detect dolines* and *Doline morphometry*)

### a) Size and shape

| Field | Meaning |
|---|---|
| `area`, `perimeter` | area and perimeter of the outline |
| `circ` | circularity 4πA/P² (1 = circle) |
| `dia_eq` | diameter of the circle of equal area |
| `cent_x`, `cent_y` | **geometric centre** of the outline (Green's theorem): the centre of the shape, not a depth-weighted centre |

### b) Axes (shape asymmetry)

| Field | Meaning |
|---|---|
| `fer_len`, `fer_az` | **major axis** = longest distance between two points of the outline (maximum Feret diameter) and its azimuth, 0–180° (an axis has no direction) |
| `fer_wid`, `fer_waz` | **minor axis** = longest chord inside the doline **perpendicular** to the major axis (searched every ¼ cell along the major axis) |
| `elong` | fer_len / fer_wid |
| `ell_maj`, `ell_min`, `ell_az`, `ell_ratio` | axes of the **equivalent ellipse** (same second moments of area), steadier than the Feret axes for irregular outlines |

### c) Elevations, depth, volume

| Field | Meaning |
|---|---|
| `z_rim` | rim level used for depth and volume: the spill level (*Detect dolines*) or the lowest point of the outline (*Doline morphometry*) |
| `z_rim_max`, `z_rim_mean` | highest and mean elevation sampled along the outline |
| `z_nadir` | lowest cell; with a *Nadir tolerance* (e.g. 0.2) the nadir is the **centre** of all connected cells up to 0.2 above the lowest one — useful for flat (sediment-filled) floors, where a single lowest cell is random |
| `depth` | z_rim − z_nadir |
| `volume` | Σ(z_rim − z) × cell area |
| `mean_depth` | volume / area |
| `n_cells` | number of cells |

### d) Nadir displacement from the centre

The vector **centre → nadir**:

| Field | Meaning |
|---|---|
| `nadir_x`, `nadir_y` | position of the nadir |
| `off_dist` | distance centre → nadir |
| `off_az` | direction **towards which** the nadir is displaced (0–360°, 0 = north) |
| `off_rel` | off_dist / (dia_eq / 2): 0.2 = a displacement of 20 % of the radius |
| `off_major`, `off_minor` | components along the major axis (towards fer_az) and the minor axis (towards fer_az + 90°) |

The north–south displacement is `nadir_y − cent_y`.

### e) Slopes of opposite walls

1. The slope gradient of every cell is computed with Horn's 3×3 operator.
2. It is projected **radially**, along the line from the nadir through the
   cell: the **radial slope** is the inclination of the wall along the
   diameter, in degrees, positive where the ground rises away from the nadir.
   Cells closer to the nadir than the minimum radius (default one cell) are
   ignored.
3. The cells are grouped in **azimuth sectors** around the nadir (default
   30°) centred on 0° (north), 30°, 60° … — the 0° sector covers 345°–15°.
   Per sector: mean radial slope S, standard deviation s and number of
   cells n.
4. Every sector is compared with the **diametrically opposite** one
   (azimuth + 180°):
   * D = S₁ − S₂;
   * relative difference = |D| / mean(S₁, S₂) × 100;
   * σ_D = √(s₁²/n₁ + s₂²/n₂) (standard errors, default) or √(s₁² + s₂²)
     (standard deviations, stricter);
   * the difference is **significant** when the relative difference
     ≥ **10 %** **and** |D| ≥ **2σ_D** (both thresholds adjustable);
   * a pair is valid only when **both** walls have at least the minimum
     number of cells (default 5).

*Why two criteria:* in large dolines with thousands of cells the standard
error becomes tiny, so that even 0.5° passes 2σ — the 10 % threshold keeps
negligible differences out. In small, noisy dolines the 2σ criterion keeps
random differences out.

| Field | Meaning |
|---|---|
| `n_pairs`, `n_sig` | valid and significant opposite pairs |
| `slp_mean` | mean radial slope of the doline |
| `asym_az` | azimuth of the **steeper** wall of the most asymmetric pair |
| `steep_slp`, `gentle_slp`, `d_slp`, `rel_d_pct`, `z_score`, `asym_sig` | that pair's slopes, difference, relative difference, D/σ_D and significance |
| `slp_n`, `slp_s` (`sd_n`, `sd_s`, `cells_n`, `cells_s`) | **north and south walls** (sectors centred on 0° and 180°) |
| `d_ns` | slp_n − slp_s |
| `rel_ns_pct`, `z_ns` | relative difference and D/σ_D of the north–south pair |
| `ns_valid` | 1 = both walls valid |
| `ns_steeper` | N, S or = |
| `ns_sig` | 1 = significant (10 % and 2σ) |
| `vec_az`, `vec_r` | resultant of all sector slopes: the direction in which the walls are steeper overall, and its strength from 0 (symmetric) to 1 (all the slope on one side) |

> ⚠ **Convention:** `slp_n` is the wall **north of the nadir**, which
> **faces south**; `slp_s` is the wall south of the nadir, which faces north.
> A "north-facing wall" (aspect classes) is therefore `slp_s`.

### Outputs (tools 1 and 2)

* doline polygons with all the fields above;
* axes as lines (Feret and equivalent ellipse, major and minor);
* nadirs as points; centre → nadir displacement lines;
* optional: one line per sector, from the nadir to the rim, with its slope
  statistics;
* a CSV table of all sectors;
* three **rose diagrams**: (1) major-axis azimuths; (2) direction of nadir
  displacement, only where off_rel ≥ 0.1 so that negligible displacements do
  not count; (3) vec_az of the dolines with at least one significant opposite
  pair.

---

## 4. Doline wall asymmetry by bands

Divides the study area into parallel **bands** (by default 12 bands from
south to north) and gives, for each band, the **percentage of dolines whose
northern wall is steeper than the southern wall**, considering only dolines
with valid slope measurements for both walls.

1. **Input:** the dolines of *Detect dolines* or *Doline morphometry*
   (fields `slp_n`, `slp_s`, `ns_valid`, `ns_sig`; other fields can be
   chosen).
2. The **centre** of every doline is projected on the **band direction**
   (0° = bands from south to north; 90° = from west to east).
3. The bands have **equal widths** over the study area polygon (if given) or
   over the extent of the dolines, or contain **equal numbers of dolines**
   (quantiles). Each doline goes to the band of its centre.
4. Per band:

| Field | Meaning |
|---|---|
| `n_dolines` | dolines in the band |
| `n_valid` | dolines with valid slopes for **both** walls (and valid flag = 1) |
| `n_n_steep`, `n_s_steep`, `n_equal` | northern wall steeper / southern wall steeper / equal |
| **`pct_n`** | percentage of the valid dolines with a steeper northern wall (d_ns > 0) — every difference counts |
| **`ci95_low`, `ci95_high`** | 95 % confidence interval of that percentage (Wilson 1927): how uncertain it is for the given n |
| **`p_binom`** | two-sided binomial test against 50 %; with p > 0.05 the band does not differ from chance |
| `n_sig_n`, `n_sig_s`, `pct_sig_n`, `pct_sig_s` | the same, only for dolines whose difference is **significant** (10 % and 2σ) |
| `mean_d_ns`, `median_dns` | mean and median of slope(N) − slope(S) in **degrees** |
| `lim_from`, `lim_to` | band limits along the band direction (for 0°: northing) |

> ⚠ **Convention:** by default N = `slp_n`, the wall north of the nadir,
> which faces south. To count **north-facing** walls (aspect convention) as
> "N", choose `slp_s` as the northern-wall field and `slp_n` as the
> southern-wall field.

### Rose diagrams by groups of bands

A rose diagram of all the bands hides a change from one end of the area to
the other, so the bands are also merged into **groups of consecutive bands**
(default 3: with 12 bands, bands 1–4, 5–8 and 9–12, e.g. south, centre,
north) and a rose diagram is drawn for all the bands and for every group.

* **Direction field** (default `vec_az`, the direction in which the walls are
  steeper overall). Any azimuth field can be used: `off_az` (nadir
  displacement), `asym_az` (steeper wall of the most asymmetric pair) or
  `fer_az` (major axis). Tick *Directions are axes* for axes (0–180°,
  `fer_az`, `ell_az`).
* **Filter** (default `n_sig` ≥ 1: only dolines with at least one
  significantly different pair of opposite walls). For the major axes use
  e.g. `elong` ≥ 1.3: on nearly round dolines the axis azimuth is noise.
  Leave the field empty to use all dolines.
* Per rose:
  * **n**;
  * **mean direction**;
  * **R** = mean resultant length, from 0 (directions spread all around) to
    1 (all the same direction), drawn as the arrow;
  * circular standard deviation √(−2 ln R);
  * **Rayleigh test**: Z = n·R², p = probability that the directions are
    uniformly distributed, i.e. have no preferred direction. With p < 0.05
    the group has a preferred direction.

  Each doline counts once (not weighted).
* **Axes** (0–180°) are treated by doubling the angles, computing the
  statistics and halving the mean direction (Mardia and Jupp 2000). R and
  the Rayleigh test then refer to the doubled angles.

> *Note:* the Rayleigh test assumes one preferred direction. Two opposite
> modes (e.g. half of the dolines with steeper N walls and half with steeper
> S walls) give a small R and a large p although the directions are not
> random. Look at the rose as well as at p.

The p value is the approximation given by Zar (2010, chapter 27); checked
in this plugin against simulations (error < 0.01).

**Outputs:**

* the bands as polygons (clipped to the study area) with the fields above;
* optional: the dolines (centres) with their band and group numbers;
* a plot of the percentage per band with its confidence band, the 50 % line
  and n of each band, and the table as CSV;
* the rose diagrams (PNG) and a CSV table with, per group: the bands, n,
  mean direction, R, circular standard deviation, Rayleigh Z and p, and the
  counts in 10° classes (the data of the roses);
* the band polygons and the points carry the `group` number; the points also
  the direction used (`rose_az`, empty if the doline was filtered out).

---

## When you describe the method

* **DEM resolution:** on a 5 m DEM a doline of 250 m² has 10 cells. With 30°
  sectors and at least 5 cells per wall, small dolines get `ns_valid = 0` and
  are left out of the wall comparison — as they should be.
* **Radial slopes are not aspect classes:** the mean radial slope of sectors
  around the nadir differs from the mean slope of the north-facing and
  south-facing cells (aspect classes). The results are similar, not
  identical.
* **The centre depends on the doline boundary** (here: the spill level).
  Telbisz et al. (2009) show that the displacement of the deepest point is
  much larger when the watershed is used as the boundary.
* **The nadir from a single cell** is sensitive to DEM noise and to flat
  floors: use the nadir tolerance.
* **Defined by this plugin:** the nadir displacement and the opposite-walls
  test (radial slopes in sectors around the nadir, relative difference and
  k·σ criteria) are not taken from a published method: describe them in the
  methods of your study.

## References

* Detection — depressions as the difference between the sink-filled DEM and
  the DEM, outlined from the rim: Pardo-Igúzquiza, E., Durán, J. J. and
  Dowd, P. A. (2013): Automatic detection and delineation of karst terrain
  depressions and its application in geomorphological mapping and
  morphometric analysis. *Acta Carsologica* 42(1), 17–24,
  doi:[10.3986/ac.v42i1.637](https://doi.org/10.3986/ac.v42i1.637).
  Sink filling by TopoToolbox: Schwanghart, W. and Scherler, D. (2014),
  *Earth Surf. Dynam.* 2, 1–7,
  doi:[10.5194/esurf-2-1-2014](https://doi.org/10.5194/esurf-2-1-2014).
* Nested depressions — h-minima transform and marker-controlled watershed:
  Soille, P. (2003): *Morphological Image Analysis: Principles and
  Applications*, 2nd ed., Springer, Berlin,
  doi:[10.1007/978-3-662-05088-0](https://doi.org/10.1007/978-3-662-05088-0).
* Slopes — Horn, B. K. P. (1981): Hill shading and the reflectance map.
  *Proc. IEEE* 69(1), 14–47,
  doi:[10.1109/PROC.1981.11918](https://doi.org/10.1109/PROC.1981.11918).
* Doline boundaries and shape parameters — Telbisz, T., Dragušica, H. and
  Nagy, B. (2009): Doline morphometric analysis and karst morphology of
  Biokovo Mt (Croatia) based on field observations and digital terrain
  analysis. *Hrvatski geografski glasnik* 71(2), 5–22,
  doi:[10.21861/hgg.2009.71.02.01](https://doi.org/10.21861/hgg.2009.71.02.01);
  Šegina, E., Benac, Č., Rubinić, J. and Knez, M. (2018): Morphometric
  analysis of dolines – the problem of delineation and calculation of basic
  parameters. *Acta Carsologica* 47(1), 23–33,
  doi:[10.3986/ac.v47i1.4941](https://doi.org/10.3986/ac.v47i1.4941) (their
  "asymmetry" is the distance between the centroid and the centre of the
  largest inscribed circle, not the nadir displacement used here).
* Circular statistics — Mardia, K. V. and Jupp, P. E. (2000): *Directional
  Statistics*. Wiley, Chichester,
  doi:[10.1002/9780470316979](https://doi.org/10.1002/9780470316979);
  Zar, J. H. (2010): *Biostatistical Analysis*, 5th ed. Pearson, Upper
  Saddle River, NJ (chapter 27: Rayleigh test).
* Confidence interval — Wilson, E. B. (1927): Probable inference, the law of
  succession, and statistical inference. *J. Am. Stat. Assoc.* 22(158),
  209–212,
  doi:[10.1080/01621459.1927.10502953](https://doi.org/10.1080/01621459.1927.10502953).
