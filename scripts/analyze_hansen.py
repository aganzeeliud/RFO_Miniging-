#!/usr/bin/env python3
"""

analyze_hansen.py

Reads a CSV of points (lat,lon) and computes forest-loss area within a buffer using local Hansen Global Forest Change rasters:
- treecover2000 (not used directly here but kept for extension)
- lossyear (integer raster where value is year of loss, 1..n, 0=no loss)

This script clips the lossyear raster to a small window around each point, reprojects that window to an Azimuthal Equidistant projection centered on the point (meters), and computes the area (m^2 and ha) of pixels with loss year in the requested range.

Usage (example):
 python3 scripts/analyze_hansen.py \
   --points "Mining activites  RFO_.csv" \
   --lossyear /path/to/ Hansen_lossyear.tif \
   --treecover /path/to/Hansen_treecover2000.tif \
   --buffer-km 1 \
   --years 2021 2026 \
   --output results/hansen_point_summary.csv

Notes:
- The script assumes the Hansen rasters are in EPSG:4326 or have a valid CRS.
- It only reads small windows around each point (efficient) but requires the local Hansen files (not downloaded by this script).
- Requires: rasterio, shapely, pyproj, numpy
"""

import csv
import os
import argparse
from math import radians, cos

import numpy as np
import rasterio
from rasterio.mask import mask
from rasterio.warp import calculate_default_transform, reproject, Resampling
from shapely.geometry import Point, mapping
from shapely.ops import transform as shp_transform
from pyproj import Transformer, CRS


def buffer_point_wgs84(lon, lat, buffer_m):
    """Return a WGS84 (lon/lat) polygon representing a buffer of buffer_m meters
    around the point by: (1) projecting to an Azimuthal Equidistant centered on the
    point, buffering in meters, then reprojecting the polygon back to EPSG:4326.
    """
    # create transformers
    aeqd_crs = CRS.from_proj4(f"+proj=aeqd +lat_0={lat} +lon_0={lon} +units=m +no_defs")
    proj_to_aeqd = Transformer.from_crs("EPSG:4326", aeqd_crs, always_xy=True).transform
    proj_to_wgs = Transformer.from_crs(aeqd_crs, "EPSG:4326", always_xy=True).transform

    pt = Point(lon, lat)
    pt_aeqd = shp_transform(proj_to_aeqd, pt)
    buf_aeqd = pt_aeqd.buffer(buffer_m)
    buf_wgs84 = shp_transform(proj_to_wgs, buf_aeqd)
    return buf_wgs84


def analyze_point_loss(loss_ds_path, polygon_wgs84, start_year, end_year):
    """Clip lossyear raster by polygon (WGS84), reproject clipped window to AEQD (meters),
    and compute total area (m2) of pixels with value between start_year and end_year.

    Returns: dict with area_m2, area_ha, count_pixels, bbox
    """
    with rasterio.open(loss_ds_path) as src:
        src_crs = src.crs
        if src_crs is None:
            raise RuntimeError("lossyear raster has no CRS defined")

        # Clip to polygon in source CRS (assume polygon is WGS84)
        geom = [mapping(polygon_wgs84)]
        out_image, out_transform = mask(src, geom, crop=True, all_touched=True)
        out_meta = src.meta.copy()

    # out_image has shape (bands, rows, cols) - Hansen lossyear often single-band
    data = out_image[0]

    # If the clipped window is empty (all masked), return zeros
    if data.size == 0 or np.all(data == src.nodata):
        return {"area_m2": 0.0, "area_ha": 0.0, "pixel_count": 0}

    # Compute bounds of the clipped window in source CRS
    rows, cols = data.shape
    # compute source bounds
    left, top = out_transform * (0, 0)
    right, bottom = out_transform * (cols, rows)
    src_bounds = (min(left, right), min(bottom, top), max(left, right), max(bottom, top))

    # Define AEQD centered on polygon centroid to measure area in meters
    centroid = polygon_wgs84.representative_point()
    lon0, lat0 = centroid.x, centroid.y
    dst_crs = CRS.from_proj4(f"+proj=aeqd +lat_0={lat0} +lon_0={lon0} +units=m +no_defs")

    # Calculate default transform and dimensions for destination with desired resolution (~30 m)
    dst_transform, dst_width, dst_height = calculate_default_transform(
        src_crs, dst_crs, cols, rows, *src_bounds, resolution=30
    )

    dst_shape = (dst_height, dst_width)
    dst_array = np.zeros(dst_shape, dtype=np.float32)

    # Reproject clipped raster data to destination AEQD
    reproject(
        source=data,
        destination=dst_array,
        src_transform=out_transform,
        src_crs=src_crs,
        dst_transform=dst_transform,
        dst_crs=dst_crs,
        resampling=Resampling.nearest,
    )

    # Mask nodata (if any) - treat zeros as no-loss if lossyear uses 0 as no loss
    # We compute pixels that fall between start_year and end_year inclusive
    mask_pixels = (dst_array >= start_year) & (dst_array <= end_year)
    pixel_count = int(np.sum(mask_pixels))

    # Pixel area in m^2 is |a * e| where dst_transform.a is pixel width and dst_transform.e is negative pixel height
    pixel_area_m2 = abs(dst_transform.a * dst_transform.e)
    area_m2 = pixel_count * pixel_area_m2
    area_ha = area_m2 / 10000.0

    return {"area_m2": float(area_m2), "area_ha": float(area_ha), "pixel_count": int(pixel_count)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--points", required=True, help="CSV with points (header with Lat_dd,Long_dd or similar).")
    p.add_argument("--lossyear", required=True, help="Path to Hansen lossyear GeoTIFF (integer years, 0=no loss)")
    p.add_argument("--treecover", required=False, help="(Optional) Hansen treecover2000 GeoTIFF path")
    p.add_argument("--buffer-km", type=float, default=1.0, help="Buffer radius in kilometers")
    p.add_argument("--years", type=int, nargs=2, metavar=("START","END"), help="Start and end year (inclusive) e.g. 2021 2026", required=True)
    p.add_argument("--output", default="hansen_point_summary.csv", help="Output CSV path")
    args = p.parse_args()

    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)

    start_year, end_year = args.years
    buffer_m = int(args.buffer_km * 1000)

    results = []

    with open(args.points, newline='') as csvfile:
        reader = csv.DictReader(csvfile)
        for i, row in enumerate(reader, start=1):
            try:
                lat = float(row.get('Lat_dd') or row.get('lat') or row.get('latitude'))
                lon = float(row.get('Long_dd') or row.get('lon') or row.get('longitude'))
            except Exception as e:
                print(f"Skipping row {i}, invalid coordinates: {e}")
                continue

            site = row.get('Lieu') or row.get('Site') or row.get('name') or ''
            poly = buffer_point_wgs84(lon, lat, buffer_m)
            res = analyze_point_loss(args.lossyear, poly, start_year, end_year)
            print(f"Point {i} ({site}) -> area_ha={res['area_ha']:.4f} (pixels={res['pixel_count']})")

            results.append({
                'index': i,
                'site': site,
                'lat': lat,
                'lon': lon,
                'buffer_km': args.buffer_km,
                'start_year': start_year,
                'end_year': end_year,
                'area_m2': res['area_m2'],
                'area_ha': res['area_ha'],
                'pixel_count': res['pixel_count'],
            })

    # Write output CSV
    with open(args.output, 'w', newline='') as outcsv:
        fieldnames = ['index','site','lat','lon','buffer_km','start_year','end_year','area_m2','area_ha','pixel_count']
        writer = csv.DictWriter(outcsv, fieldnames=fieldnames)
        writer.writeheader()
        for r in results:
            writer.writerow(r)

    print(f"Wrote summary to {args.output}")


if __name__ == '__main__':
    main()
