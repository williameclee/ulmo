# ESAESM2 Fields and Monthly Means

`esm2plmt` returns six-hour ESAESM2 fields or calendar-month means for
land-only, ocean-only and combined synthetic recovery experiments.
Both the prepared input and monthly cache store dimensionless Stokes coefficients.

The [ESAESM2 archive](https://isdc-data.gfz.de/future_missions/esaesm/ESAESM2/)
contains six-hour Stokes fields through degree/order 180 for 1995–2006.
Component identifiers are

- A (IB-corrected atmosphere)
- H (terrestrial hydrology)
- I (land ice)
- O (ocean)
- S (solid Earth)
- AOHIS (their sum)

See the [archive README](https://isdc-data.gfz.de/future_missions/esaesm/ESAESM2/README.txt) and [Dobslaw et al. (2015)](https://doi.org/10.1007/s00190-014-0787-8).

## Download the Full Record

The downloader stores GFC files under `$IFILES/ESM/ESAESM2/raw/COMPONENT/`.
Run:

```sh
# All six components, every six-hour sample from 1995 through 2006.
python3 data/download_esm.py
# Full time record for the components used in ocean/land recovery experiments.
python3 data/download_esm.py --components H I O
```

The separate three-hour, degree-360 product and other ESAESM2 variants are not included.

GFZ packages the samples in yearly `.tar.gz` archives.
The downloader streams one component-year at a time, retaining every expected sample without saving the archive itself.

`$IFILES/ESM/ESAESM2/manifests/ESAESM2_YEAR.json` is saved after each component completes.
Restarting verifies all recorded sizes and hashes before skipping completed component-years.
Missing samples trigger another archive read; modified files raise an error and are preserved.
A failed component-year is retried from its archive start, reusing matching files already saved.
Completed years/components survive later failures.
Adding components preserves existing manifest entries.

## MATLAB Processing

Configure ULMO and its dependencies on the MATLAB path, including `data/`
and the usual Earth constants and Love-number data. Raw GFC ingestion is a
separate operation:

```matlab
% ESM_SOURCE identifies the extracted files, possibly on an external drive.
sourceFolder = getenv("ESM_SOURCE");
for component = ["H", "I", "O"]
    prepareesm(sourceFolder, component);
end
% Return every available monthly epoch from the prepared ocean record.
[monthly, monthlyDates] = esm2plmt("O", [], "midmonth", "Loutput", 60);
```

`prepareesm` searches the supplied folder recursively for the requested
component across all years, sorts timestamps, validates sampling and harmonic rows, and writes
`$IFILES/ESM/ESAESM2/ESAESM2_O.nc`. It reads at most 32 files per batch and
writes a temporary NetCDF-4 file, replacing the destination only on success.
An existing destination requires `ForceNew=true`. Reimport the entire desired
collection when adding data; imports replace rather than append. The original
GFC files are never modified and can be kept offline after preparation. Neither
the importer nor the production loader restricts data to one GRACE epoch.

### Prepared input and reader interface

Prepared files and temporal caches store dimensionless Stokes coefficients
in signed order. Within each degree, negative orders identify cosine
coefficients, positive orders identify sine coefficients, and zero identifies
the zonal coefficient.

| Variable | Contents |
| --- | --- |
| `esm_stokes` | Double coefficients on `(time, sh_mode)`, read in MATLAB as modes by time |
| `sh_mode`, `sh_degree`, `sh_order` | One-based mode index, degree and signed order |
| `max_sh_degree` | Maximum stored degree |
| `time` | Seconds since 2000-01-01 00:00:00 UTC |
| `time_bounds` | Start and exclusive end of each epoch, for means only |
| `equator_radius` | Equatorial reference radius in metres |
| `creation_time` | UTC creation time in seconds since 1970-01-01 |

`prepareesm` checks that all source files use the same reference radius.
`esm2plmt` uses `ulmo.nc.readShmodeVariable` to read the coefficients.

`esm2plmt` expects the fixed prepared NetCDF file and never searches for or
reads GFC files, even with `ForceNew=true`.

The interface is `esm2plmt(comp, timeRange, timeStep, ...)`. Specify the
component explicitly, for example `esm2plmt("O")` for the ocean. The time
range and time step both default to `[]`. Text inputs accept both char and
string scalars.

```matlab
timeRange = [datetime(2003, 1, 1), datetime(2003, 1, 31, 23, 59, 59)];
[raw, rawDates] = esm2plmt("O", timeRange);
[esm, time] = esm2plmt("O", timeRange, "midmonth", ...
    Quantity="SD", Loutput=60);
```

`timeRange` accepts two finite, unzoned `datetime` values in UTC, with the
start at or before the end. Both endpoints are inclusive. Use `[]` for the
full record. Native reads allow gaps. The loader reads the time coordinate
and reference radius, then reads only the requested dates and degrees.
Empty selections skip the coefficient read.

`'midmonth'` selects calendar months whose midpoints fall between the first
and last native timestamps, inclusive. Each coefficient uses all nonmissing
samples in the selected month, even when `timeRange` covers only part of it.
An empty interior month keeps its midpoint and has NaN coefficients.
If the record spans no monthly midpoint, the loader returns empty arrays
and skips the cache write.

### Averaged caches

Each component has one monthly cache in `$IFILES/ESM/ESAESM2/`. All output
quantities share that cache.

| Ocean product | Filename |
| --- | --- |
| Prepared six-hour Stokes coefficients | `ESAESM2_O.nc` |
| Monthly mean Stokes coefficients | `ESAESM2_O-Tmidmonth.nc` |

The reader requires `time`, `esm_stokes` and `equator_radius` in both the
prepared file and each cache, including for `Quantity="GRAV"`. A complete
cache supports all quantities without the prepared file. If the cache is
incomplete or `ForceNew=true`, the loader resamples the prepared record and
saves all epochs at native degree when saving is enabled.

Raw and cached reads load only the selected dates and degrees. For newly
computed means the loader applies `timeRange` and `Loutput` after saving the
full record. All three paths convert only the selected coefficients in memory.

The loader ignores older filenames that include a quantity, such as
`ESAESM2_O-SD-Tmidmonth.nc`. A successful reimport with
`prepareesm(..., "ForceNew", true)` replaces the prepared input and removes
both current and older averaged caches for that component.
`esm2plmt(..., "ForceNew", true)` only recomputes averages from the prepared
NetCDF file. If replacing a NetCDF file manually, force a rebuild of affected
averaged caches. `SaveData=false` prevents cache writes, while allowing reads;
combine with `ForceNew=true` to recompute without changing disk products.
Neither option changes the prepared input. `BeQuiet=true` suppresses messages.

Existing MAT files are not read or deleted. Run `prepareesm` to generate
NetCDF inputs; averaged `.nc` caches are built on demand. The importer only
invalidates derived NetCDF caches for the component it replaces.

### Epoch averaging

`ulmo.time.buildEpochBounds(inTime, "midmonth", [])` builds the monthly
epochs for the full record. The loader reads one month at a time. Both the loader and
the demo call `[values, time] = ulmo.time.averageTemporal(inTime, inValues, timeBound)`
with time along the third dimension. Each epoch includes its start and excludes
its end. The demo uses the reporting interval from the supplied GRACE file.

### Output Representation

| Output | Default representation |
| --- | --- |
| `esm` | N-by-M-by-4, columns degree, order, C and S |
| `time` | N-by-1 MATLAB `datetime` values at sample times or epoch midpoints |

M is `(Loutput+1)*(Loutput+2)/2`, giving 16,471 rows at degree 180 or 1,891
at degree 60. `Loutput` defaults to 180, the native degree of the six-hour
ESAESM2 product. MATLAB validates that it is a scalar integer from 0 to 180
before the loader accesses any files.
Options also support `OutputFormat="traditional"` (M-by-4-by-N)
and `Quantity="GRAV"`, `"POT"` or `"SD"` (default).

`GRAV` returns dimensionless Stokes coefficients without requiring gravity
conversion data. `SD` returns surface load using `convertgravity`, the source
radius, project density of 5517 kg/m³, and ISSM load Love numbers
with CF degree 1. Its units are kg/m², numerically equal to mm
of fresh water. `POT` returns geoid height in metres by multiplying the Stokes
coefficients by the reference radius.
Descriptive header metadata are not checked or returned; inputs are assumed
to follow ESAESM2's fully normalized coefficient convention. The importer
rejects missing or duplicate harmonic rows.

## Plot Components

The demo reads prepared inputs from the same fixed location and averages the
exact GRACE reporting window, including windows that differ from calendar months:

```matlab
graceFile = string(getenv("GRACE_FILE"));
esm2plmt_demo(graceFile);
esm2plmt_demo(graceFile, "Loutput", 45, "ColorLimits", [500, 500, 100]);
```

It displays native and truncated H/I/O fields without saving data, caches or
figures. The default truncated degree is 60. Fields are synthesized on a
0.5-degree grid without a coastal mask. Each row shares a symmetric color
scale; values beyond the display limits saturate.

The figure requires `plm2xyz` dependencies and MATLAB's `coastlines` example
data. Plotting does not change the coefficients or the source data.

## Scientific Conventions

- ESM fields are anomalies. No WGS84 subtraction, temporal demeaning, filtering,
  real-data low-degree replacement, de-aliasing or GIA removal is applied.
- C00 and degree 1 are retained for every component. Individual components
  need not have zero total mass.
- ESAESM2 supplies no formal uncertainties. The loader computes no uncertainty
  estimates for monthly means.
- ISSM conversion matches the ULMO processing convention; it does not prove
  exact inversion of the Love-number spectrum used to generate ESM.
- The supplied ocean field retains its uniform mass-compensation layer. No
  SLE-based redistribution is introduced.
- HIO omits atmosphere and solid Earth and is not a closed whole-Earth mass
  budget. It is also not a GSM-like residual: no DEAL has been subtracted.
- SD conversion of S describes equivalent mass, not a physical surface load.
- The single-epoch proof of concept demonstrates ingestion and spatial recovery. Trend experiments need
  a multi-epoch record and a fixed truth across the candidate buffers.

## Validation

```sh
python3 -B -m pytest tests/test_esm_download.py
```

The downloader tests require pytest and run offline using temporary directories
and mocked archive responses. They check full-record scheduling, leap years,
resumable annual downloads, local corruption detection, and component selection.

Run the MATLAB regression tests with:

```matlab
assertSuccess(runtests(["tests/esm2plmtTest.m", "tests/epochAveragingTest.m", ...
    "tests/averageTemporalTest.m", "tests/shncTest.m"]));
```

They exercise inclusive time selection, calendar boundaries and leap years,
prepared NetCDF and monthly cache reuse, full cache coverage before truncation, forced
refresh and invalidation, disabled saving, missing months, quantity conversion,
low degrees, layouts, degree limits, malformed inputs and the GRACE epoch demo.
NetCDF tests check signed-order storage, singleton dimensions, and the time
and degree subsets read from prepared files and temporal caches.
