# User-guide figures

Scripts that rebuild the figures and numbers in `help/user-guide.html`. None of this is packaged
(`tools/` is `export-ignore`).

| Script | What it makes | Runs in |
|---|---|---|
| `cases.py` | the Nyando and Mai Mahiu runs, with the numbers quoted in the guide | Python with GDAL + NumPy |
| `derive.py` | the "Rasters and polygons for other work" recipes, run once to check they work as written | QGIS (Docker or OSGeo4W) |
| `layouts.py` | the A4 case maps (`case_*.png`) | QGIS |
| `shot_dialog.py` | the tool-dialog screenshots (`dialog_*.png`; saved as JPEG in help/figures) | QGIS, offscreen |
| `make_cover.py` | the cover image (3D scene of the Nyando run, captured with headless Chrome) | Python + google-chrome |

Paths come from environment variables:

- `FD_DATA`: the root that holds the case data in the same folders as on the author's laptop (see `cases.py`);
  `FD_CLIPS` overrides the DEM-clip folder.
- `FD_CASES`: where `cases.py` writes the runs and where `derive.py` / `layouts.py` read them.
- `FD_OUT`: where figures are written.

Order: `cases.py nyando fabdem`, `cases.py maimahiu`, then `derive.py`, `layouts.py`, `shot_dialog.py`,
`make_cover.py`. Copy the PNGs into `help/figures/`.

The case data (Sentinel-2 downloads, DEM clips) is not in the repository.
