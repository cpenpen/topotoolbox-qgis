# topotoolbox-qgis — TopoToolbox for QGIS (QGIS 3.44 – 4.x)

this is a claude vibecoding tool for Qgis based entirely on py-topotoolbox from https://github.com/TopoToolbox/pytopotoolbox

> **Λήψη:** κατεβάστε το [`dist/topotoolbox_qgis.zip`](dist/topotoolbox_qgis.zip)
> και εγκαταστήστε το με *Install from ZIP*. (Το «Download ZIP» του GitHub
> **δεν** εγκαθίσταται απευθείας· ο κώδικας του plugin είναι στον φάκελο
> `topotoolbox_qgis/`.)

QGIS Processing plugin που φέρνει **όλα τα εργαλεία** του
[pytopotoolbox](https://github.com/TopoToolbox/pytopotoolbox) (TopoToolbox for
Python, 0.0.12) στο Processing Toolbox του QGIS.
*English summary at the end.*

## Εγκατάσταση

1. QGIS → **Plugins → Manage and Install Plugins → Install from ZIP** →
   επιλέξτε `dist/topotoolbox_qgis.zip` → *Install Plugin*.
2. Αν λείπει η βιβλιοθήκη, εμφανίζεται μήνυμα. Πατήστε **Install** ή
   **Plugins → TopoToolbox → Install / check Python dependencies** →
   *Install / update dependencies* (χρειάζεται internet, εκτελεί `pip`).
3. **Επανεκκινήστε το QGIS.**
4. Τα εργαλεία βρίσκονται στο **Processing Toolbox → TopoToolbox**.

### Χειροκίνητη εγκατάσταση εξαρτήσεων (αν αποτύχει το κουμπί)

* **Windows (OSGeo4W / QGIS installer):** ανοίξτε το *OSGeo4W Shell* ως
  διαχειριστής και τρέξτε `python -m pip install topotoolbox opensimplex`
* **macOS (επίσημο QGIS.app):**
  `/Applications/QGIS.app/Contents/MacOS/bin/python3 -m pip install --user topotoolbox opensimplex`
* **Linux:** `python3 -m pip install --user topotoolbox opensimplex`
  (σε Debian/Ubuntu ίσως χρειαστεί `--break-system-packages`)
* **conda:** `pip install topotoolbox opensimplex` μέσα στο περιβάλλον του QGIS.

### Σημαντικοί περιορισμοί (από τη βιβλιοθήκη, όχι από το plugin)

* Το `topotoolbox` 0.0.12 έχει έτοιμα wheels μόνο για **Python 3.11, 3.12 και
  3.13**. Αν το QGIS σας τρέχει με Python 3.14, το pip θα προσπαθήσει να το
  μεταγλωττίσει (χρειάζεται C/C++ compiler και CMake).
  Δείτε την έκδοση στο *Install / check Python dependencies*.
* Απαιτεί **numpy ≥ 2**. Αν το QGIS έχει numpy 1.x, ο διάλογος σας
  προειδοποιεί πριν εγκαταστήσει numpy 2.
* Το «Download DEM from OpenTopography» χρειάζεται δωρεάν API key από το
  opentopography.org.

## Εργαλεία (53)

| Ομάδα | Αλγόριθμοι |
|---|---|
| DEM analysis | Fill sinks, Identify flats & sills, Excess topography, Filter (mean/median/sobel/scharr/wiener/std), Gradient8, Curvature, Dilate, Erode, Evans slope, Aspect, Peak prominence, Hillshade, Z-score, Shuffle labels, Crop, Resample, Reproject, Auxiliary topography |
| Flow | Flow accumulation, Drainage basins (raster + polygons), Outlets, Flow path from points, Flow distance, HAND, Dependence map, Influence map, Impose minimum gradient |
| Stream network | Extract stream network (γραμμές/κόμβοι/raster, trunk, k-largest, upstream/downstream of, channel heads), Points of interest, Stream attribute to raster, Stream order, Stream distance, Stream gradient, ksn, Chi transform, Connected components |
| River profiles | Smooth profiles (quantcarve, crs, crslin, imposemin), Knickpoint finder, Longitudinal profile (plot/table) |
| Point patterns | PPS σε δίκτυα ρεμάτων (ksdensity, rhohat) |
| GraphFlood | GraphFlood (static/dynamic graph), Input discharge from area threshold |
| Swath profiles | Transverse swath, Longitudinal swath, Swath distance map & centre line, Swath cells of one point, Simplify line, Rasterize path |
| Data | Example DEMs, OpenTopography, Random DEM, Cache manager, Grid information |

Όλοι οι αλγόριθμοι λειτουργούν και σε Processing models, batch mode και
Python (`processing.run("topotoolbox:fillsinks", {...})`).

### Χρήσιμες σημειώσεις

* Το DEM πρέπει να είναι σε **προβολικό CRS με μέτρα** και τετράγωνα pixels
  (π.χ. UTM, ΕΓΣΑ87). Για DEM σε μοίρες χρησιμοποιήστε πρώτα το *Reproject grid*.
* Κελιά NoData αντιμετωπίζονται ως όρια ροής, όπως στη βιβλιοθήκη.
* Τα διανυσματικά δεδομένα (outlets, channel heads, γραμμές swath)
  μετασχηματίζονται αυτόματα στο CRS του DEM.

---

## English summary

Processing provider exposing all pytopotoolbox 0.0.12 tools (53 algorithms)
for QGIS 3.44 LTR (Qt5) up to QGIS 4.x (Qt6). Install from ZIP, then use
*Plugins → TopoToolbox → Install / check Python dependencies* to pip-install
`topotoolbox` (needs numpy ≥ 2; binary wheels exist for Python 3.11–3.13
only) and restart QGIS. Tested headless on QGIS 3.44.14 (Python 3.12, Qt 5)
and QGIS 4.4.0 (Python 3.13, Qt 6): every algorithm runs, and the main results
are identical to direct pytopotoolbox calls.

License: GPL-3.0 (same as pytopotoolbox).
