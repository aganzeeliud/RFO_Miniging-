analyze_hansen.py — README

Purpose
-------
This folder contains a reusable script to compute forest-loss area within a buffer around point coordinates using the Hansen Global Forest Change rasters (lossyear). The script does not download Hansen rasters — you must obtain them and place them locally.

Requirements
------------
Install Python dependencies (recommended in a virtualenv):

pip install rasterio numpy shapely pyproj

Note: installing rasterio may require system packages (libgdal). On Ubuntu/Debian: sudo apt-get install gdal-bin libgdal-dev. If you can't install rasterio in this environment, run the script on a machine with rasterio installed.

Hansen data
-----------
Download the Hansen Global Forest Change files (lossyear, treecover2000). Sources:
- Google Earth Engine (export)
- or the public mirror used by Earth Engine partners. Place the GeoTIFFs somewhere accessible and note their paths.

Usage
-----
Example:

python3 scripts/analyze_hansen.py \
  --points "Mining activites  RFO_.csv" \
  --lossyear /path/to/Hansen_lossyear.tif \
  --treecover /path/to/Hansen_treecover2000.tif \
  --buffer-km 1 \
  --years 2021 2026 \
  --output results/hansen_point_summary.csv

Outputs
-------
- CSV summarizing area (m2 and hectares) of loss within each buffer for the requested year range.
- The script prints progress and writes the CSV in the path you specify.

Notes on accuracy
-----------------
- The script clips small windows and then reprojects those windows to an Azimuthal Equidistant (AEQD) projection centered on each point to measure area in meters — this yields accurate local area estimates.
- Accuracy depends on the quality and CRS of the Hansen rasters and the resolution used during reprojection (default 30 m).

If you want, I can try to run this script here after you place the Hansen lossyear raster into the workspace (provide path) and allow package installation.