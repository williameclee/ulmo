# Functions

## Overview

The public functions in ULMO are organised into several categories based on their purpose. Each function is documented with its name, a brief description, any package dependencies, and data dependencies.

Shared helpers live in `aux/`. Namespace-specific helpers live in the corresponding `private/` folder.

Many functions have been modified from their original versions in the dependent packages (notably [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) and [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git)).
The ultimate goal is to drop the `_new` suffixes and replace the original functions with the modified, name-spaced ones. While these functions should be mostly backward-compatible, they are only tested for geographic domains, and may not work as expected for, eg circular caps.

## Functions by Category

### Region Processing

| Function name | Description | Package dependencies | Data dependencies |
| :--- | :--- | :--- | :--- |
| `ulmo.region.GeoRegion` (class) | Stores geographical region parameters and provides boundary coordinates, area and cache identifiers. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git), MATLAB Mapping Toolbox | none |
| `ulmo.region.regionmask` | Computes a logical mask on a longitude–latitude grid. | Depends on the specified boundary | Boundary data for named regions |
| `ulmo.region.regionname` | Returns the abbreviated, short or long display name of a region as a scalar string. | none | none |
| `ulmo.region.region2geopoly` | Converts a boundary to a polygon geoshape and returns its longitude and latitude. | MATLAB Mapping Toolbox | Boundary data for named regions |
| `ulmo.region.regionspecs` | Normalises positional region and buffer arguments into a specification with scalar string region names. | none | none |
| `ulmo.region.icesheetPoly` | Returns an approximate ice sheet polygon and its longitude–latitude vertices. | none | none |
| `ulmo.region.gshhscoastline` | Returns coastline vertices, the clipped land polygon and individual coastline structures. | MATLAB Mapping Toolbox, slepian_alpha for optional spline interpolation | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/) |
| `ulmo.region.geometry.bezier` | Interpolates each line segment with a cubic spline using cumulative great-circle distance. | MATLAB Mapping Toolbox, slepian_alpha (`grcdist`) | none |
| `ulmo.region.geometry.splitxy` | Splits a two-column curve at rows of NaNs into a cell vector of segments. | MATLAB Mapping Toolbox | none |
| `ulmo.region.geometry.joinxy` | Joins curve segments with one row of NaNs between successive segments. | none | none |
| `ulmo.region.geometry.closecoastline` | Closes each coastline segment separately. | MATLAB Mapping Toolbox | none |
| `ulmo.region.geometry.addanchors` | Adds vertices to long, nearly horizontal or vertical segments. | MATLAB Mapping Toolbox | none |
| `ulmo.region.geometry.poly2xy` | Converts a polygon to closed clockwise outlines with optional anchors. | MATLAB Mapping Toolbox | none |
| `ulmo.region.geometry.removeduplicatevertices` | Removes consecutive duplicate vertices while preserving segment separators and closed outlines. | none | none |
| `mass2weq` | Converts total mass change to water-equivalent height over the specified region or area. | | |
| `ulmo.region.oceans` | Returns the boundary of the global analysis region for GMOM computation as used in Lee & Harig. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.alloceans` | Returns the whole-ocean boundary used to solve the SLE in Lee & Harig. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.npacific` | Returns the boundary of the North Pacific Ocean as used in Lee & Harig. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.spacific` | Returns the boundary of the South Pacific Ocean as used in Lee & Harig. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.natlantic` | Returns the boundary of the North Atlantic Ocean as used in Lee & Harig. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.satlantic` | Returns the boundary of the South Atlantic Ocean as used in Lee & Harig. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.indian` | Returns the boundary of the Indian Ocean as used in Lee & Harig. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.earthquakes` | Returns the boundary of the megathrust earthquake mask as used in Lee & Harig. | MATLAB Mapping Toolbox, slepian_alpha (`grcdist`) | none |
| `ulmo.region.arctic` | Returns the boundary of the Arctic Ocean. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.pacific` | Returns the boundary of the Pacific Ocean. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.atlantic` | Returns the boundary of the Atlantic Ocean. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.gulf` | Returns the boundary of the Gulf of Mexico. | MATLAB Mapping Toolbox | [GSHHG](https://www.ngdc.noaa.gov/mgg/shorelines/data/gshhg/latest/), [Limits of oceans and seas](https://doi.pangaea.de/10.1594/PANGAEA.777975) |
| `ulmo.region.nonicesheetland` | Returns the land boundary outside the Greenland and Antarctic ice sheets. | MATLAB Mapping Toolbox, slepian_alpha | GSHHG |

### Spherical Harmonic/Slepian Function Processing

| Function name | Description | Package dependencies | Data dependencies | Notes |
| :--- | :--- | :--- | :--- | :--- |
| `glmalpha_new` | Computes a Slepian basis for a polar cap or geographical concentration region. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git), [EfficientSlepian](https://github.com/williameclee/EfficientSlepian.git) (optional) | none | Replacement for `glmalpha` in [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git), with support for `ulmo.GeoRegion` objects. |
| `ulmo.sh.shlmcs2shmode` | Converts degree-major `[l, m, C, S]` rows to one column of signed-order modes per epoch. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | none | |
| `ulmo.sh.shmode2shlmcs` | Restores `[l, m, C, S]` rows from one column of signed-order modes per epoch. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | none | |
| `ulmo.slepian.rotateGp` | Rotates the spherical harmonic coefficients of each Slepian mode. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | none | |
| `integratebasis_new` | Integrates Slepian modes over a specified integration region. | [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git) | none | Replacement for `integratebasis` in [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git), with support for `ulmo.GeoRegion` objects. |
| `kernelcp_new` | Computes the localisation kernel for a patch, named concentration region or longitude–latitude outline. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | none | Replacement for `kernelcp` in [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git), with support for `ulmo.GeoRegion` objects. |
| `plm2slep_new` | Projects spherical harmonic coefficients onto the Slepian basis for a concentration region. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | none | Replacement for `plm2slep` in [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git), with support for `ulmo.GeoRegion` objects. |
| `plm2avgp` | Computes the integral of spherical harmonics over a domain in parallel. | [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git) | none | Replacement for `plm2avgp` in [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git). |
| `plm2xyz` | Projects spherical harmonics onto latitude-longitude grids/points. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | none | Replacement for `plm2xyz` in [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git). |
| `slep2plm_new` | Reconstructs spherical harmonic coefficients from the Slepian basis for a concentration region. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | none | Replacement for `slep2plm` in [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git), with support for `ulmo.GeoRegion` objects. |
| `xyzs2slep` | Fits scalar fields on shared coordinates to a Slepian basis for a polar cap or geographical region. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | | |
| `slep2xyz` | Reconstructs a longitude–latitude grid from Slepian coefficients for a concentration region. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | none | WIP |
| `slept2resid_new` | Fits Slepian coefficient time series and integrates them over the specified region. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | none | Replacement for `slept2resid` in [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git), with support for `ulmo.GeoRegion` objects. |
| `sphgaussfilt` | Apply Gaussian filter to spherical harmonics | none | none | |

### GRACE Data Processing

| Function name | Description | Package dependencies | Data dependencies | Notes |
| :--- | :--- | :--- | :--- | :--- |
| [`download_grace_l2.py`](../tools/download_grace_l2.py) | Downloads monthly GRACE RL06 and GRACE-FO RL06.3 Level-2 fields for one processing centre. | `podaac-data-subscriber` (Python) | PO.DAAC | Pass `CSR`, `GFZ` or `JPL` followed by the final directory for that centre. |
| `ulmo.grace.gracedeg1` | Reads and converts GRACE TN-13 degree-1 data to appropriate field and format. | | GRACE | Replacement for `gracedeg1` in [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git). |
| `ulmo.grace.gracedeg2` | Reads full normalised C20 and C30, their standard deviations and epoch midpoints. | | GSFC TN14 or CSR TN11e | Replacement for `gracedeg2` in [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git). |
| `ulmo.grace.graceepochs` | Returns GRACE and GRACE-FO epoch bounds, flags synthetic epochs and optionally reads the reference radius. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | GSM or CSR mascon GSU files | |
| `ulmo.grace.grace2plmt` | Reads and corrects GRACE spherical harmonic time series and their standard deviations. | Slepian packages | GSM or CSR mascon GSU files, optional Technical Notes | |
| `grace2slept_new` | Projects GRACE fields onto a Slepian basis for the specified concentration region. | slepian_alpha | GRACE | Returns the resolved region as its fourth output. |
| `grace2trend` | Computes a regional GRACE mass time series and its trend. | slepian_delta | GRACE, optional GIA model | Records the configured region in `G2T.Region`. Remove outdated trend files containing `G2T.Domain` before rerunning. |
| `ulmo.grace.aod1b2plmt` | Reads GRACE GAC or GAD spherical harmonic coefficients. | slepian_alpha, slepian_delta | GAC or GAD files | |
| `ulmo.seismic.evaluateFitFunctions` | Evaluates unit steps and exponential relaxation at observation times or as epoch means. | none | none | |
| `ulmo.seismic.slept2seismic` | Fits co-seismic steps and post-seismic relaxation to Slepian coefficient time series. | none | none | |
| `ulmo.seismic.grace2seismic` | Fits co-seismic steps and post-seismic relaxation in independent caps. | Slepian packages | GRACE, optional GLDAS Noah 2.1 on CSR RL06 degree-60 epochs | |

### ESM Data Processing

| Function name | Description | Package dependencies | Data dependencies | Notes |
| :--- | :--- | :--- | :--- | :--- |
| `ulmo.esm.importEsm` | Imports ESAESM2 GFC files into one netCDF file per component. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | ESAESM2 six-hour GFC files | |
| `ulmo.esm.esm2plmt` | Loads ESAESM2 fields. | | Prepared ESAESM2 NetCDF files | [Download, processing and plotting guide](earth-system-model-data.md). |

### Sea Level Fingerprint/Geocentric Motion Computation

| Function name | Description | Package dependencies | Data dependencies | Notes |
| :--- | :--- | :--- | :--- | :--- |
| `grace2fingerprint` | Solves the SLF from GRACE data on land. | | GRACE | |
| `lovenumber` | Reads the elastic Love numbers for geoid/VLM/HLM. | | [ISSM](https://github.com/ISSMteam/ISSM.git), [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git), or [ALMA3](https://github.com/danielemelini/ALMA3.git) | Replacement for `lovenums` in [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git). |
| `slfa2plmt` | Reads and converts the *RSL* SLF calculated by [Adhikari et al. (2019)](https://doi.org/10.5194/essd-11-629-2019) to spherical harmonic fields. | | [Adhikari et al. (2019)](https://doi.org/10.5194/essd-11-629-2019) | WIP |
| `slfa2slept` | Projects the *RSL* SLF calculated by [Adhikari et al. (2019)](https://doi.org/10.5194/essd-11-629-2019) to Slepian coefficients. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | See `slfa2plmt` | WIP |
| `solvesle` | Solves the fixed-ocean elastic SLE with full-response uncertainty propagation. | | Love numbers, ocean geometry | [Linear solver guide](linear-sle.md). |
| `solvedegree1` | Estimates degree 1 and optional low-degree coefficients through a prepared linear response map. | | GRACE, GIA, Love numbers, ocean geometry | [Linear solver guide](linear-sle.md). |

### GIA Model Processing

Use the qualified names below. The arguments and output order are unchanged.

| Previous name | Qualified name | Purpose | Input data |
| :--- | :--- | :--- | :--- |
| `gia2plmt` | `ulmo.gia.gia2plmt` | Reads GIA surface load or geoid height as spherical harmonic coefficients. | GIA model coefficients |
| `gia2slept` | `ulmo.gia.gia2slept` | Projects GIA surface load or geoid height onto a regional Slepian basis. | Same as `ulmo.gia.gia2plmt`, plus region geometry |
| `giaz2plmt` | `ulmo.gia.giaz2plmt` | Reads GIA vertical displacement as spherical harmonic coefficients. | Vertical displacement coefficients or model grids |
| `giaz2slept` | `ulmo.gia.giaz2slept` | Projects GIA vertical displacement onto a regional Slepian basis. | Same as `ulmo.gia.giaz2plmt`, plus region geometry |
| `caron18` | `ulmo.gia.preprocess.caron18` | Prepares surface load and vertical displacement coefficients and their bounds. | Caron et al. (2018) text file |
| `caron19` | `ulmo.gia.preprocess.caron19` | Prepares surface load and vertical displacement coefficients and their bounds. | Caron and Ivins (2019) text file |
| `lm17_sd` | `ulmo.gia.preprocess.lm17_sd` | Converts geoid height to surface load coefficients. | LM17.3 geoid grid |
| `lm17_vup` | `ulmo.gia.preprocess.lm17_vup` | Loads or computes vertical displacement coefficients. | LM17.3 uplift grid or saved coefficients |

The first two readers extend `correct4gia` from [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git).
Run the Caron scripts without parentheses. They use the caller's workspace, overwrite the model's `_SD.mat` and `_VLM.mat` files and redraw figures 1 and 2.

### Hydrology

| Function name | Description | Package dependencies | Data dependencies |
| :--- | :--- | :--- | :--- |
| `ulmo.hydrology.gldas2lonlatt` | Reads GLDAS surface load on a longitude-latitude grid. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) for GRACE epochs | Monthly Noah 2.1 files and, for the GRACE schedule, CSR RL06 degree-60 solutions. |
| `ulmo.hydrology.gldas2plmt` | Computes spherical harmonic coefficients from native GLDAS grids. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git), Signal Processing Toolbox (`sinc`), [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git) for Wahr Love numbers | Same data as the grid reader. Conversions also require `Earth.mat` and loading Love numbers. |

### Altimetric/Steric Data Processing

| Function name | Description | Package dependencies | Data dependencies |
| :--- | :--- | :--- | :--- |
| [`ulmo.ssh.ssh2lonlatt`](../toolbox/+ulmo/+ssh/ssh2lonlatt.m) | Reads netCDF SSH grids and averages samples over target epochs. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) for GRACE epochs | Native SSH grid, such as `NASASSH.nc` from [`ulmo.ssh.importNasassh`](../toolbox/+ulmo/+ssh/importNasassh.m). For GRACE epochs, CSR RL06 degree-60 solutions. |
| [`ulmo.ssh.ssh2slept`](../toolbox/+ulmo/+ssh/ssh2slept.m) | Fits monthly NASA-SSH anomalies to a regional Slepian basis. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | Monthly means from [`ulmo.ssh.ssh2lonlatt`](../toolbox/+ulmo/+ssh/ssh2lonlatt.m) |
| [`ulmo.steric.buildFilePath`](../toolbox/+ulmo/+steric/buildFilePath.m) | Returns the path to a native or derived steric MAT file without creating files or folders. | | |
| [`ulmo.steric.inspectProduct`](../toolbox/+ulmo/+steric/inspectProduct.m) | Reports the native depth range, available fields and depth splits without loading the grids. | | Prepared native steric MAT file |
| [`ulmo.steric.steric2lonlatt`](../toolbox/+ulmo/+steric/steric2lonlatt.m) | Loads and resamples gridded steric sea level. The sixth output gives the global mean halosteric sea level. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) for GRACE epochs | Prepared steric MAT file. For GRACE epochs, CSR RL06 degree-60 solutions. |
| [`ulmo.steric.steric2gmsl`](../toolbox/+ulmo/+steric/steric2gmsl.m) | Returns global mean steric sea level at native timestamps, with one column per component and depth pair. | | Prepared native steric MAT file |
| [`ulmo.steric.steric2slept`](../toolbox/+ulmo/+steric/steric2slept.m) | Fits steric sea level to regional Slepian functions and returns uncorrected coefficients. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) | Grid reader inputs and boundary data for named regions. |

#### Data Pre-Processing

| Function name | Description | Package dependencies | Data dependencies |
| :--- | :--- | :--- | :--- |
| [`download_nasa_ssh.py`](../tools/download_nasa_ssh.py) | Downloads weekly NASA-SSH grids from 1992 onwards into the directory supplied to `ulmo.ssh.importNasassh`. | `podaac-data-subscriber` (Python) | [NASA-SSH Simple Grids v1](https://doi.org/10.5067/NSREF-SG0V1) |
| [`download_steric_cmems.py`](../tools/download_steric_cmems.py) (Python script) | Downloads global monthly 3D temperature and salinity subsets from CMEMS. | `copernicusmarine` (Python) | [CMEMS](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/) |
| [`ulmo.ssh.importMeasures`](../toolbox/+ulmo/+ssh/importMeasures.m) | Imports native sea level anomalies and kriging standard errors into one netCDF file. | | [JPL MEaSUREs v2205](https://doi.org/10.5067/SLREF-CDRV3) |
| [`ulmo.ssh.importNasassh`](../toolbox/+ulmo/+ssh/importNasassh.m) | Imports native NASA-SSH grids into one netCDF file. | | [NASA-SSH reference-mission simple grid](https://doi.org/10.5067/NSREF-SG0V1) |
| `ulmo.steric.processStericDataCmems` | Processes steric sea level, density variations, and thermosteric/halosteric components from CMEMS ocean reanalysis data. | [Gibbs Seawater Toolbox (GSW)](https://www.teos-10.org/software.htm), MATLAB Parallel Computing Toolbox (optional) | [CMEMS](https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/) |
| `ulmo.steric.processStericDataEN4` | Same as above, but for the Met Office EN4 objective analyses. | [Gibbs Seawater Toolbox (GSW)](https://www.teos-10.org/software.htm), MATLAB Parallel Computing Toolbox (optional) | [Met Office EN4](https://www.metoffice.gov.uk/hadobs/en4/) · [EN4 c14 download URLs](../tools/steric-EN4c14.txt) |

### Visualisation

| Function name | Description | Package dependencies | Data dependencies |
| :--- | :--- | :--- | :--- |
| `ulmo.plot.formatlonticks` | Formats longitude labels on the x-axis or returns them to the caller. | none | none |
| `ulmo.plot.formatlatticks` | Formats latitude labels on the y-axis or returns them to the caller. | none | none |
| `eigenwmesh` | Returns a mesh of the eigenvalue-weighted power map of the given Slepian functions. | | |
| `loadbasemap` | Loads an `axesm`-based map of the given geographic domain. | | |
| `ulmo.plot.plotqdm` | Plots a geographical outline from coordinates, a polygon or a region on Cartesian axes. | | |

### netCDF Helpers

| Function name | Description | Package dependencies | Data dependencies |
| :--- | :--- | :--- | :--- |
| `ulmo.nc.createVariable` | Defines a netCDF-4 variable. | None | None |
| `ulmo.nc.writeVariable` | Writes a variable and its attributes to a netCDF-4 file. | None | None |
| `ulmo.nc.readVariable` | Reads and decodes a numeric variable or slice. | None | None |
| `ulmo.nc.writeCoordinate` | Writes a coordinate variable with optional units, description, and standard name. | None | None |
| `ulmo.nc.readTimeCoordinate` | Reads the time coordinate values and optionally epoch bounds. | None | None |
| `ulmo.nc.readTimeBound` | Reads epoch bounds. | None | None |
| `ulmo.nc.writeTimeCoordinate` | Writes the `time` coordinate variable and optional epoch bounds. | None | None |
| `ulmo.nc.writeShCoordinate` | Writes the `sh_mode` coordinate variable, the auxiliary coordinate variables `sh_degree` and `sh_order`, and the maximum degree. | None | None |
| `ulmo.nc.createShmodeVariable` | Defines a signed-order variable using the existing `sh_mode` and `time` dimensions. | None | None |
| `ulmo.nc.writeShmodeVariable` | Defines and writes a complete signed-order array with one column per timestamp. | None | None |
| `ulmo.nc.readShmodeVariable` | Reads a SH coefficient variable. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) for `"lmcs"` | None |
| `ulmo.nc.hasVariables` | Checks whether a file contains the required netCDF variables. | None | None |
| `ulmo.nc.writeCreationTime` | Records the UTC cache creation time in the ISO 8601 global attribute `date_created`. | None | None |
| `ulmo.nc.readCreationTime` | Reads the UTC creation time from the required global attribute `date_created`. | None | None |

### Time Series Processing

| Function name | Description | Package dependencies | Data dependencies | Notes |
| :--- | :--- | :--- | :--- | :--- |
| `ulmo.time.averageTemporal` | Averages gridded samples with equal weights or epoch means by overlap duration. | none | none | |
| `ulmo.time.averageTemporalToFile` | Writes a mean or root mean square to an existing netCDF variable one target epoch at a time. | none | none | |
| `ulmo.time.buildEpochBounds` | Builds the time bounds of epochs. | [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git) for GRACE epochs | CSR RL06 degree-60 solutions for GRACE epochs | Selects monthly and GRACE epochs by midpoint and fixed-step epochs by start time. |
| `ulmo.time.mustBeTimeBounds` | Checks epoch bounds and optionally matches their time type and row count to the observations. | none | none | |
| `ulmo.time.selectTimeRange` | Selects timestamps or epochs that intersect inclusive time limits and returns their original indices. | none | none | |
| `fittimeseries` | Fits polynomial, periodic, step and relaxation terms to time series sharing a time axis. | | | |

## Appendices

### Acronyms and Abbreviations

| Abbreviation | Definition |
| :--- | :--- |
| CMEMS | Copernicus Marine Environment Monitoring Service |
| GIA | glacial isostatic adjustment |
| GLDAS | Global Land Data Assimilation System |
| GMOM | global mean ocean mass |
| GSW | Gibbs SeaWater |
| SLE | sea level equation |
| SLF | sea level fingerprint |
| SSH | sea surface height |
| TN | GRACE Technical Note |

---

Last modified: 2026/12/25, [@williameclee](mailto:williameclee@gmail.com)
