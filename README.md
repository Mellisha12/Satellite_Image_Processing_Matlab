# Satellite Image Processing with MATLAB

A small, open-source remote sensing toolkit for reproducible, script-based satellite raster preprocessing. It is intended for students, educators and researchers in geospatial science, hydrology and environmental engineering who want to inspect and adapt the underlying processing steps instead of relying solely on graphical GIS tools.

**Project status:** Initial public-release candidate (0.1.0). The implementation has been reviewed statically; MATLAB regression tests are included but have not yet been executed. No adoption, download or validation claims are made.

## Features

| Function | Purpose |
| --- | --- |
| `task1_mosaicking.m` | Merge tiles with optional cutline polygons, distance-based feathering and opt-in overlap mean/standard deviation matching. |
| `task2_clipping.m` | Crop by a bounding box or polygon shapefile (including multipart geometry and holes). |
| `task3_layer_stacking.m` | Align and stack single-band rasters, with nearest-neighbour or bilinear sampling and RGB/NIR composites. |
| `task4_surface_reflectance.m` | Convert Landsat 8/9 Level-1 DNs into TOA reflectance and a simplified dark-object-subtraction (DOS) estimate; extract spectral signatures. |

All four functions accept explicit inputs and return numerical arrays. They can be called independently. The `+rs` package contains shared coordinate, raster I/O, polygon and interpolation routines; keep this folder with the four main functions.

## Requirements

- MATLAB R2021a or newer (intended compatibility; not runtime-verified).
- Mapping Toolbox for geospatial raster and vector I/O.
- Image Processing Toolbox for mosaicking (`bwdist`).
- No Statistics and Machine Learning Toolbox dependency.
- Standard EPSG-coded, regular cell-referenced GeoTIFF inputs. Use polygon shapefiles with their `.shp`, `.shx`, `.dbf` and `.prj` files together.

MATLAB and its toolboxes require separate licenses. This repository does not redistribute them or depend on QGIS.

## Getting started

Download the repository or clone it from GitHub. Open MATLAB, change the Current Folder to the repository root and run:

```matlab
addpath(pwd, fullfile(pwd,'examples'));
run_demo
```

The example generates small synthetic projected GeoTIFFs and synthetic metadata locally, runs all four operations and opens visualizations. Generated files are placed under `examples/generated/`. These are illustrative fixtures, not actual satellite observations or validated land-cover spectra. No internet access or external dataset is required for the demo.

## Usage with your own data

Run from the repository root (or add that root to the MATLAB path). Replace filenames with your own file paths. An empty output filename (`""`) returns results without writing a GeoTIFF.

### 1. Mosaicking

```matlab
[M,R] = task1_mosaicking(["tile1.tif","tile2.tif"],"mosaic.tif", ...
    'FeatherWidth',30,'Balance',false,'Visualize',true);
```

Input tiles must have the same CRS, band count, band order and compatible units. The target grid uses the smallest input cell spacing in each dimension and covers the union of tile bounds. Optional cutlines: `'Cutlines',["cut1.shp",""]`. `Balance=true` applies overlap-based gain/offset matching in input order; at least `MinOverlap` (default 50) valid pixels are required. Balancing and feathering can change pixel values. Use for continuous imagery or visualization, not categorical maps or raw DNs destined for radiometric calibration. `Method='linear'` (default) or `'nearest'` controls resampling only, not blending.

### 2. Clipping

```matlab
[C,R] = task2_clipping("image.tif","study_area.shp","clipped.tif");
[C2,R2] = task2_clipping("image.tif", ...
    [500000 520000 3100000 3120000],"subset.tif");
```

Bounding-box order is `[xmin xmax ymin ymax]`: easting/northing for projected grids, longitude/latitude for geographic grids. The subset uses a cell-center inclusion rule; pixels outside the polygon are NaN. Shapefile and raster must share a CRS; equivalent but differently encoded CRS objects can be rejected conservatively. If a `.prj` is missing, use `'AllowMissingShapeCRS',true` only after independently confirming coordinate compatibility. Polygon rings are retained instead of concatenated. Polygon operations are planar, so antimeridian-crossing geographic polygons are unsupported.

### 3. Layer stacking

```matlab
files = ["B2.tif","B3.tif","B4.tif","B5.tif","B6.tif","B7.tif"];
[S,R] = task3_layer_stacking(files,"stack.tif",'Visualize',true);
```

The first band's grid is the target. Input files must each contain a single band. Nearest-neighbour resampling is the default to preserve input DN values; `'Method','linear'` is available for continuous data. NoData remains NaN and bilinear interpolation does not bridge missing neighbours. RGB previews assume blue, green, red and optionally NIR are the first bands in that order. Scientific output is not display-stretched.

### 4. TOA reflectance and simplified DOS

Use **unbalanced, single-scene Landsat 8/9 Collection 2 Level-1** bands B2–B7 in order, along with the original scene's `MTL.txt` file. Do not supply Level-2 surface reflectance or a mosaic of raw DNs from different scenes. The caller must ensure the band order and metadata really correspond to the image; they cannot be inferred reliably from the stack alone.

```matlab
coords = struct('Vegetation',[120 150],'Water',[240 310]);
[SR,TOA,spectra] = task4_surface_reflectance("stack.tif", ...
    "LC08_example_MTL.txt","estimated_sr.tif", ...
    'TOAFile',"toa.tif",'SampleCoordinates',coords,'Visualize',true);
```

Replace the coordinates with known representative pixels within the raster. `Interactive=true` allows selecting four sample classes on the image. Each spectrum is the mean of valid pixels within a 3-by-3 neighbourhood, expressed in percent. The returned structure includes class names, wavelengths and values.

The TOA equation is `rho_TOA = (M_rho * DN + A_rho) / sin(sun_elevation)`, using required scene-specific metadata. The simplified DOS offset is `max(0, percentile_0.1(rho_TOA) - 0.01)` and the estimated reflectance is `rho_TOA - offset`. This is an educational DOS-style approximation, not a full radiative-transfer atmospheric correction. No clipping of reflectance values occurs by default; `ClipReflectance=true` clips the estimate to [0,1], not the TOA values.

Pass an aligned logical `QAMask` (true = valid) constructed from scene QA flags to exclude clouds, cloud shadows and saturated pixels. QA decoding and alignment are not automated. Without a QA mask the function warns. For quantitative scientific studies, use or compare with official USGS Level-2 surface reflectance and validate your workflow independently.

## CRS, NoData and limitations

- Projected and geographic cell references have separate coordinate conversions. Reprojection is deliberately not performed; mismatched raster CRS codes are rejected. Only standard EPSG CRS codes below 32767 are currently accepted. Output CRS is set explicitly when exporting.
- Missing values recorded in input metadata are converted to NaN; valid zeros are kept by default except in Landsat DN calibration, where zero is fill. Specify additional numeric sentinels using `'NoData',-9999` in tasks 1–3. Output rasters are float32, with NaN pixels; a separate GDAL NoData tag is not guaranteed. Some GIS applications may need their NaN display setting adjusted.
- Resampling assumes regular, rectilinear grids, and does not support rotated grids or raster postings. Geographic mosaics spanning more than 180 degrees or crossing the antimeridian are unsupported. No geodesic polygon operations are performed.
- The implementation is in-memory. Mosaic and stacking target grids are limited to 10 million pixels and 30 million samples; these limits do not guarantee available memory. Crop or tile full Landsat scenes first. Clipping and calibration also read full inputs into memory.
- Mosaicking uses a common valid mask across bands; calibration also requires all six DN bands to be valid. Spectral labels and selection are user-provided, not classified automatically.
- The functions reject identical input/output filename strings, but do not resolve symbolic links or path aliases. Always use distinct output paths; existing output files may be overwritten.
- Outputs and numerical methods have not yet been benchmarked or validated against real-world datasets. Report issues with a small reproducible example.

## Testing

```matlab
addpath(pwd);
results = runtests('tests');
disp(results);
assert(all([results.Passed]),'At least one test did not pass.');
```

The supplied synthetic regression suite covers mosaic values, cutlines, optional balancing and CRS round-trip, clipping extents, stacking and coarse-band alignment, reflectance scaling, invalid metadata, CRS mismatch, geographic coordinates, polygon holes and missing-data interpolation. Tests require the toolboxes above and are pending execution in MATLAB. Please run them before relying on the release.

## Repository layout

```text
Satellite-Image-Processing-MATLAB/
├── task1_mosaicking.m
├── task2_clipping.m
├── task3_layer_stacking.m
├── task4_surface_reflectance.m
├── +rs/                 # Shared helpers (MATLAB package)
├── examples/            # Synthetic data generator and demo
├── tests/               # MATLAB regression tests
├── README.md
├── CONTRIBUTING.md
├── CHANGELOG.md
├── LICENSE
└── .gitignore
```

## References and data sources

- [USGS: Using the Landsat Level-1 data product](https://www.usgs.gov/landsat-missions/using-usgs-landsat-level-1-data-product) — calibration equations.
- [USGS: Landsat surface reflectance](https://www.usgs.gov/landsat-missions/landsat-surface-reflectance) — operational surface reflectance products.
- [USGS EarthExplorer](https://earthexplorer.usgs.gov/) — obtain your own Landsat imagery and metadata.
- [MathWorks: readgeoraster](https://www.mathworks.com/help/map/ref/readgeoraster.html) and [geotiffwrite](https://www.mathworks.com/help/map/ref/geotiffwrite.html) — raster I/O.
- Chavez, P. S. (1996). Image-based atmospheric corrections—revisited and improved. *Photogrammetric Engineering & Remote Sensing*, 62(9), 1025–1036. The toolkit uses a simplified DOS-style approach, not a complete implementation of that paper.

## Contributing and citation

Issues, reproducible examples, improvements to numerical methods and test contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md). If you use this work in a report or publication, cite the GitHub repository URL, release version or commit hash, and access date.

## License

MIT — see [LICENSE](LICENSE). The license applies to the project code, not third-party software, satellite imagery or external datasets.
