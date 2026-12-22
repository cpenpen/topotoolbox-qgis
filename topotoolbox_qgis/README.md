# topotoolbox-qgis — TopoToolbox for QGIS (QGIS 3.44 – 4.x)

An **unofficial** QGIS plugin built on
[pytopotoolbox](https://github.com/TopoToolbox/pytopotoolbox), the Python
version of TopoToolbox. All the scientific algorithms come from TopoToolbox (except the
visualisation, knickzone and doline tools, see Credits);
this plugin only connects them to QGIS. It is not affiliated with or endorsed
by the TopoToolbox developers. The plugin code was written with the help of an
AI assistant (Claude).

> **Download:** get [`dist/topotoolbox_qgis.zip`](dist/topotoolbox_qgis.zip)
> and install it with *Install from ZIP*. (GitHub's "Download ZIP" button
> **cannot** be installed directly; the plugin source is in the
> `topotoolbox_qgis/` folder.)

A QGIS Processing plugin that brings **all the tools** of
[pytopotoolbox](https://github.com/TopoToolbox/pytopotoolbox) (TopoToolbox for
Python, 0.0.12) to the QGIS Processing Toolbox.

## Installation

1. QGIS → **Plugins → Manage and Install Plugins → Install from ZIP** →
   select `dist/topotoolbox_qgis.zip` → *Install Plugin*.
2. If the Python library is missing, a message appears. Click **Install**, or
   use **Plugins → TopoToolbox → Install / check Python dependencies** →
   *Install / update dependencies* (needs internet access; runs `pip`).
3. **Restart QGIS.**
4. The tools are in **Processing Toolbox → TopoToolbox**.

### macOS notes

* **Safari unzips downloads automatically**, so there is no zip file to pick
  in *Install from ZIP*. Either use the plugin repository below (recommended),
  download the zip with another browser, or right-click the link →
  *Download Linked File* and turn off Safari → Settings → General →
  *Open "safe" files after downloading*.
* The dependencies are installed into your user folder
  (`~/Library/Python/3.x` or `~/.local`), never into the signed `QGIS.app`.

### Automatic updates

Every published GitHub release also provides a QGIS plugin repository. In
QGIS go to **Plugins → Manage and Install Plugins → Settings → Add…** and enter

```
https://github.com/cpenpen/topotoolbox-qgis/releases/latest/download/plugins.xml
```

QGIS will then offer every new version of the plugin as an update.

### Manual dependency installation (if the button fails)

* **Windows (OSGeo4W / QGIS installer):** open the *OSGeo4W Shell* as
  administrator and run `python -m pip install topotoolbox opensimplex`
* **macOS (QGIS.app):** the app usually has no separate `python3` program,
  so the dialog runs pip *inside* QGIS. To do it by hand, open
  **Plugins → Python Console** and paste the lines shown by the dialog, e.g.

  ```python
  from pip._internal.cli.main import main as pip
  pip(['install', '--user', '--only-binary', ':all:', 'topotoolbox', 'opensimplex'])
  ```

  (if QGIS ships numpy 1.x the dialog shows a two-line variant that keeps it).
* **Linux:** `python3 -m pip install --user topotoolbox opensimplex`
  (on Debian/Ubuntu you may need `--break-system-packages`)
* **conda:** `pip install topotoolbox opensimplex` inside the QGIS environment.

### Important limitations (from the library, not the plugin)

* `topotoolbox` 0.0.12 ships prebuilt wheels only for **Python 3.11, 3.12 and
  3.13**. If your QGIS runs Python 3.14, pip will try to compile it (this
  needs a C/C++ compiler and CMake). The Python version is shown in
  *Install / check Python dependencies*.
* It declares **numpy ≥ 2**. QGIS builds that ship numpy 1.24 – 1.26 (for
  example QGIS 3.44 for macOS) keep their numpy: the plugin installs
  topotoolbox in a numpy-1 compatibility mode instead, because upgrading numpy
  would break GDAL and other libraries inside QGIS.
* **Python 3.9** (old macOS QGIS packages): topotoolbox cannot be installed
  at all (it needs Python ≥ 3.10). Use a recent QGIS build (Python 3.11 –
  3.13) or QGIS from conda-forge.
* "Download DEM from OpenTopography" needs a free API key from
  opentopography.org.

## Tools (59)

| Group | Algorithms |
|---|---|
| DEM analysis | Fill sinks, Identify flats & sills, Excess topography, Filter (mean/median/sobel/scharr/wiener/std), Gradient8, Curvature, Dilate, Erode, Evans slope, Aspect, Peak prominence, Hillshade, Z-score, Shuffle labels, Crop, Resample, Reproject, Auxiliary topography |
| Flow | Flow accumulation, Drainage basins (raster + polygons), Outlets, Flow path from points, Flow distance, HAND, Dependence map, Influence map, Impose minimum gradient |
| Stream network | Extract stream network (lines/nodes/raster, trunk, k-largest, upstream/downstream of, channel heads), Points of interest, Stream attribute to raster, Stream order, Stream distance, Stream gradient, ksn, Chi transform, Connected components |
| River profiles | Smooth profiles (quantcarve, crs, crslin, imposemin), Knickpoint finder (TopoToolbox lower envelope), **Knickpoints and knickzones** (χ–ksn total variation denoising: lips, knickzone lines, excess height, denoised ksn), Longitudinal profile (plot/table) |
| Point patterns | PPS on stream networks (ksdensity, rhohat) |
| GraphFlood | GraphFlood (static/dynamic graph), Input discharge from area threshold |
| Swath profiles | Transverse swath, Longitudinal swath, Swath distance map & centre line, Swath cells of one point, Simplify line, Rasterize path |
| Visualization | Topographic openness (positive/negative, ridge–valley index), Red Relief Image Map (classic red RRIM or slope/openness RGB) — no SAGA needed |
| Karst landforms (dolines) | **Detect dolines and measure their morphometry** (outlines, depth, volume; nested dolines in compound depressions), **Doline morphometry** of mapped outlines, **Doline wall asymmetry by bands** (e.g. 12 bands south → north) |
| Data | Example DEMs, OpenTopography, Random DEM, Cache manager, Grid information |

Every tool that draws a plot (PPS, smooth profiles, knickpoint finder,
longitudinal profile, knickzones, chi transform, transverse and longitudinal
swath) can also save the plotted data as a CSV file (optional output *Plot
data (CSV)*).

### Dolines

**Full, step-by-step description of the karst tools:
[docs/karst.md](https://github.com/cpenpen/topotoolbox-qgis/blob/main/docs/karst.md)**
(the same text is shown in the help panel of each tool in QGIS, and the
*Help* button of the tool opens this page).

For every doline the karst tools give:

1. **Outline, area, depth, volume** — closed depressions below their spill
   level (sink filling), outlined by the interpolated contour at the spill
   level minus a small *rim tolerance* that keeps DEM noise out. Compound
   depressions (uvalas) can be split into nested dolines.
2. **Shape asymmetry: major and minor axes and their azimuths** — major axis
   = longest diameter (Feret), minor axis = longest perpendicular chord,
   elongation; also the axes of the equivalent ellipse.
3. **Nadir versus geometric centre** — lowest point, centroid, displacement
   distance and direction, relative displacement and its components along
   the axes.
4. **Slopes of opposite walls** — radial slope (along the diameter, from the
   nadir) in azimuth sectors; each sector is compared with the opposite one
   (azimuth + 180°). A difference is significant when it is ≥ 10 % (relative)
   **and** ≥ 2σ (both thresholds adjustable). North vs south walls are
   reported separately (`slp_n`, `slp_s`, `d_ns`, `ns_valid`, `ns_steeper`,
   `ns_sig`).

**Study area.** *Detect dolines* can work on part of the DEM only: an
**extent** (typed, drawn on the map, the map view, or the extent of any
layer) and/or **polygons** (any polygon layer, a polygon you draw in a
temporary scratch layer, or only the selected features of a layer). Only the
DEM around the area is read (plus a margin, so that dolines crossing its edge
keep their full outline), and you choose which dolines on the edge are kept:
centre inside (default), completely inside, or any part inside.

*Doline wall asymmetry by bands* then divides the study area into bands
(default 12, from south to north) and gives, per band, the percentage of
dolines with a steeper northern than southern wall (only dolines with valid
slopes for both walls), with a 95 % confidence interval and a binomial test.
It also draws rose diagrams of a direction field (default `vec_az`, the
direction of the steeper walls) for all the bands and for groups of
consecutive bands (e.g. south, centre, north), with the mean direction, the
mean resultant length R and the Rayleigh test.

### Saving outputs in a folder

Every tool has, after its inputs, **Save all outputs in a folder (one
subfolder per tool)**. When it is ticked, every output left as a temporary
layer is saved in

`<location>/<folder name>/<tool name>/`

* **Folder name** — empty = the name of the QGIS project (e.g. a project
  `Lefka_Ori.qgz` gives a folder `Lefka_Ori`); or type your own.
* **Create the folder in** — empty = the folder of the QGIS project file; or
  choose another folder.
* Running a tool again creates `<tool name> (2)`, `(3)` … so earlier results
  (possibly still open in QGIS) are never overwritten.
* Outputs for which you choose a file yourself are kept there, and optional
  outputs you switched off stay off.
* Each tool folder also gets `run_info.txt` with the date, the plugin and
  QGIS versions and all parameter values (handy for the methods section).
* Your last choice is remembered for all tools. Scripts and models that do
  not set these parameters keep their usual outputs.

All algorithms also work in Processing models, batch mode and Python
(`processing.run("topotoolbox:fillsinks", {...})`).

### Notes

* The DEM must be in a **projected CRS in metres** with square pixels
  (e.g. UTM). For DEMs in degrees, run *Reproject grid* first.
* NoData cells are treated as flow boundaries, as in the library.
* Vector inputs (outlets, channel heads, swath lines) are reprojected
  automatically to the DEM's CRS.

## Testing

Tested headless on QGIS 3.44.14 (Python 3.12, Qt 5) and QGIS 4.4.0
(Python 3.13, Qt 6): every algorithm runs, and the main results are identical
to direct pytopotoolbox calls.

## Releasing a new version (maintainers)

1. Change `version=` in `topotoolbox_qgis/metadata.txt` and add a line to
   `changelog=`.
2. Push a tag `vX.Y.Z` (the same version), or on GitHub use
   **Releases → Draft a new release**, create the tag `vX.Y.Z` and publish it.
3. The *Release plugin* workflow attaches the plugin zip and `plugins.xml` to
   the release and, if the repository secret `QGIS_PLUGIN_TOKEN` is set,
   uploads the new version to [plugins.qgis.org](https://plugins.qgis.org).

## Credits

Almost all the analysis in this plugin is done by **TopoToolbox**. Full credit goes to
its authors and contributors:

* **pytopotoolbox** (TopoToolbox for Python) and **libtopotoolbox** —
  Wolfgang Schwanghart, Dirk Scherler, Will Kearney, Theo Bringezu and the
  [TopoToolbox contributors](https://github.com/TopoToolbox/pytopotoolbox/graphs/contributors).
  <https://github.com/TopoToolbox/pytopotoolbox> ·
  <https://github.com/TopoToolbox/libtopotoolbox> ·
  documentation: <https://topotoolbox.github.io/pytopotoolbox/>
* **GraphFlood** — Boris Gailleton and co-authors.
* **Topographic openness** — Ryuzo Yokoyama, Michio Shirasawa and Richard J. Pike;
  **Red Relief Image Map** — Tatsuro Chiba and co-authors (Asia Air Survey).
  These two visualisation tools are implemented in this plugin, not in TopoToolbox.
* **Knickpoints and knickzones** — implemented in this plugin following the
  segmentation approach of Gailleton et al. (2019), with the total variation
  denoising algorithm of Condat (2013) and the χ transform of Perron and
  Royden (2013).
* **Dolines (karst)** — implemented in this plugin: depressions from
  TopoToolbox sink filling (as in Pardo-Igúzquiza et al. 2013), nested
  depressions with the h-minima transform and a marker-controlled watershed
  (Soille 2003), slopes with Horn's (1981) operator, Wilson (1927) confidence
  intervals. The nadir displacement and the opposite-walls test are this
  plugin's own definitions.

Tools implemented in this plugin (not in TopoToolbox) have a **purple icon**
in the Processing Toolbox; tools based on TopoToolbox have the green icon.

### How to cite

If you publish results obtained with this plugin, please cite the original
methods (not this plugin):

* pytopotoolbox software: <https://doi.org/10.5281/zenodo.16742408>
* Schwanghart, W. and Scherler, D. (2014): TopoToolbox 2 – MATLAB-based
  software for topographic analysis and modeling in Earth surface sciences.
  *Earth Surface Dynamics*, 2, 1–7. <https://doi.org/10.5194/esurf-2-1-2014>
* Schwanghart, W. and Kuhn, N. J. (2010): TopoToolbox: a set of Matlab
  functions for topographic analysis. *Environmental Modelling & Software*,
  25, 770–781. <https://doi.org/10.1016/j.envsoft.2009.12.002>
* For topographic openness: Yokoyama, R., Shirasawa, M. and Pike, R. J.
  (2002): Visualizing topography by openness: a new application of image
  processing to digital elevation models. *Photogrammetric Engineering and
  Remote Sensing*, 68(3), 257–265.
* For the Red Relief Image Map: Chiba, T., Kaneta, S. and Suzuki, Y. (2008):
  Red Relief Image Map: new visualization method for three dimensional data.
  *ISPRS Archives*, XXXVII(B2), 1071–1076. The RRIM method was developed by
  Asia Air Survey Co., Ltd., which holds rights on it; check the conditions
  before commercial use.
* For the knickzone tool: Gailleton, B., Mudd, S. M., Clubb, F. J., Peifer, D.
  and Hurst, M. D. (2019): A segmentation approach for the reproducible
  extraction and quantification of knickpoints from river long profiles.
  *Earth Surface Dynamics*, 7, 211–230.
  <https://doi.org/10.5194/esurf-7-211-2019>; Condat, L. (2013): A direct
  algorithm for 1-D total variation denoising. *IEEE Signal Processing
  Letters*, 20(11), 1054–1057.
* For the doline tools: Pardo-Igúzquiza, E., Durán, J. J. and Dowd, P. A.
  (2013): Automatic detection and delineation of karst terrain depressions and
  its application in geomorphological mapping and morphometric analysis.
  *Acta Carsologica*, 42(1), 17–24. <https://doi.org/10.3986/ac.v42i1.637>
  (detection by sink filling); Soille, P. (2003): *Morphological Image
  Analysis: Principles and Applications*, 2nd ed., Springer.
  <https://doi.org/10.1007/978-3-662-05088-0> (nested depressions: h-minima
  and watershed); Horn, B. K. P. (1981): Hill shading and the reflectance map.
  *Proceedings of the IEEE*, 69(1), 14–47.
  <https://doi.org/10.1109/PROC.1981.11918> (slopes); Wilson, E. B. (1927):
  Probable inference, the law of succession, and statistical inference.
  *Journal of the American Statistical Association*, 22(158), 209–212.
  <https://doi.org/10.1080/01621459.1927.10502953> (confidence intervals of
  the band percentages). For doline shape parameters see e.g. Telbisz, T.,
  Dragušica, H. and Nagy, B. (2009), *Hrvatski geografski glasnik*, 71(2),
  5–22, <https://doi.org/10.21861/hgg.2009.71.02.01>, and Šegina, E., Benac,
  Č., Rubinić, J. and Knez, M. (2018), *Acta Carsologica*, 47(1), 23–33,
  <https://doi.org/10.3986/ac.v47i1.4941>. The nadir displacement and the
  opposite-walls slope test are defined by this plugin (not a published
  method): describe them in your methods.
* For GraphFlood: Gailleton, B., Steer, P., Davy, P., Schwanghart, W. and
  Bernard, T. (2024): GraphFlood 1.0: an efficient algorithm to approximate 2D
  hydrodynamics for landscape evolution models. *Earth Surface Dynamics*, 12,
  1295–1313. <https://doi.org/10.5194/esurf-12-1295-2024>

Please check the [pytopotoolbox repository](https://github.com/TopoToolbox/pytopotoolbox)
for the current recommended citation.

## License

GPL-3.0, the same license as pytopotoolbox.
