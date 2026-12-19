# ESAESM2 Fields and Monthly Means

`esm2plmt` returns six-hour ESAESM2 fields or calendar-month means, with time
selection and the coefficient layout and units used by `grace2plmt_new`. Both
the native inputs and monthly products use NetCDF files on disk. It supports land-only, ocean-only
and combined synthetic recovery experiments.

The [ESAESM2 archive](https://isdc-data.gfz.de/future_missions/esaesm/ESAESM2/)
contains six-hour Stokes fields through degree/order 180 for 1995–2006. Component
identifiers are A (IB-corrected atmosphere), H (terrestrial hydrology), I (land
ice), O (ocean), S (solid Earth) and AOHIS (their sum). See the
[archive README](https://isdc-data.gfz.de/future_missions/esaesm/ESAESM2/README.txt)
and [Dobslaw et al. (2015)](https://doi.org/10.1007/s00190-014-0787-8).

## Download the Full Record

Export `IFILES` with the staging data root, which may be on an external drive.
The downloader stores GFC files under `$IFILES/ESM/ESAESM2/raw/COMPONENT/`.
This root can differ from the MATLAB `IFILES` used for prepared NetCDF files.
Run from the repository root with Python 3.9 or newer; no third-party Python
packages are needed:

```sh
# All six components, every six-hour sample from 1995 through 2006.
python3 data/download_esm.py
# Full time record for the components used in ocean/land recovery experiments.
python3 data/download_esm.py --components H I O
```

Every run covers all 17,532 samples per component in the six-hour,
degree-180 `mtmshc` product. The separate three-hour, degree-360 product and
other ESAESM2 variants are not included. No GRACE file or epoch is required.
The programmatic entry point is
`download_dataset(components, data_root)` with explicit inputs;
CLI/environment parsing is separate.

GFZ packages the samples in yearly `.tar.gz` archives. The downloader streams
one component-year at a time, retaining every expected sample without saving
the archive itself. Members need not be chronologically ordered. Each saved
file has a local SHA-256 hash and source URL/member record. These are local
integrity records, not publisher-supplied digests; the full gzip archive is
not retained or verified.

`$IFILES/ESM/ESAESM2/manifests/ESAESM2_YEAR.json` is saved after each component
completes. Restarting verifies all recorded sizes and hashes before skipping
completed component-years. Missing samples trigger another archive read;
modified files raise an error and are preserved. A failed component-year is
retried from its archive start, reusing matching files already saved. Completed
years/components survive later failures. Adding components preserves existing
manifest entries. Proof-of-concept samples share the same raw paths and can
be reused when downloading the complete record.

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
[monthly, ~, monthlyDates] = esm2plmt("O", [], "midmonth", "Loutput", 60);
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

The file has three dimensions: `lm` (the triangular list of degree/order
pairs), `cs` (cosine then sine), and `time`. MATLAB arrays use this order:

| Variable | Type and representation |
| --- | --- |
| `degree`, `order` | `uint16` vectors on `lm`, stored once |
| `cs` | `uint8` coordinate: 0 cosine, 1 sine |
| `coefficients` | M-by-2-by-N double Stokes values |
| `time` | N double seconds since 2000-01-01 00:00:00 UTC; proleptic Gregorian calendar |
| `creation_time` | Scalar UTC creation time in seconds since 1970-01-01 |

`equatorRadius` is a scalar global attribute in metres. The importer verifies
that every source file uses the same reference radius. `coefficientUnit` is
`GRAV` for native inputs and identifies the converted units in derived files.
ESAESM2 has no formal errors, so prepared files omit `uncertainty`; the reader
returns NaNs for the selected samples. Coefficients retain double precision.

NetCDF-4 uses lossless deflate compression (level 4) and shuffle, with MATLAB
chunk sizes `[min(M,1024), 2, min(N,8)]`. Only coordinate labels use uint16;
labels are converted to doubles when reconstructing public lmcosi outputs.
The `lm` axis lists `(0,0), (1,0), (1,1), ...` through the native degree.
Explicit dimension declarations preserve a three-dimensional variable even
for one epoch. MATLAB's NetCDF interface presents dimensions in MATLAB array
order; C/Python tools may display the reversed dimension order.

The shared helpers expose lmcosi arrays by default while retaining compact
storage. `readshnc` returns M-by-4-by-N arrays with degree/order in the first
two columns. `OutputFormat="compact"` returns only the two coefficient columns;
the fourth output supplies the shared labels. Both layouts read time first
and load only the selected time/degree slab:

```matlab
[plmt, sigma, dates] = readshnc(inputFile, timelim, Loutput);
[coefficients, errors, dates, labels] = readshnc(inputFile, timelim, Loutput, ...
    "OutputFormat", "compact");
writeshnc(outputFile, plmt, sigma, dates, "GRAV");
% Equivalent compact input; degree/order are supplied separately.
writeshnc(outputFile, coefficients, errors, dates, "GRAV", "Labels", labels);
```

`writeshnc` infers labels from lmcosi input and verifies that they agree across
epochs and uncertainty arrays. Pass `[]` for uncertainty to omit that variable.
Both `createshnc` and `writeshnc` accept additional global attributes through
an alternating name/value cell, for example
`Attributes={"equatorRadius",6378137,'source','ESAESM2'}`. Attribute names must
be unique; `coefficientUnit` is reserved for the unit argument. `esm2plmt`
explicitly requests compact reads for conversion and averaging.

`esm2plmt` expects the fixed prepared NetCDF file and never searches for or
reads GFC files, even with `ForceNew=true`.

The interface is `esm2plmt(component, timelim, timestep, ...)`. Component
defaults to `'O'`, limits to `[]`, and time step to `''`. Text inputs accept
both char and string scalars.

```matlab
timelim = [datetime(2003, 1, 1), datetime(2003, 1, 31, 23, 59, 59)];
[raw, ~, rawDates] = esm2plmt("O", timelim);
[esmPlmt, ~, dates] = esm2plmt("O", timelim, "midmonth", ...
    "Unit", "SD", "Loutput", 60);
```

`timelim` is an increasing two-element datetime or datenum vector, selecting
output timestamps inclusively; empty returns all dates. Raw mode allows gaps
and reads the time coordinate first, identifies the inclusive selection,
then reads only the corresponding coefficient/uncertainty slab and requested
harmonic rows. Empty selections do not read either coefficient variable.
`'midmonth'` selects calendar months whose midpoints fall between the first
and last native timestamps, inclusive. Each coefficient uses all nonmissing
samples in the selected month, even when `timelim` covers only part of it.
An empty interior month keeps its midpoint and has NaN coefficients.
If the record spans no monthly midpoint, the loader returns empty arrays
and skips the cache write.

### Averaged caches

The reader reuses a monthly cache containing `time`, `degree`, `order` and
`coefficients` unless `ForceNew=true`. If a required variable is missing, it
recomputes the means from the prepared input.
Cache hits also read time first and load only the selected dates/degrees.
On a miss, it reads the prepared NetCDF file one epoch at a time, converts units,
averages every epoch at native degree, saves, and then selects/formats output.
**Averaged caches always cover all epochs at native degree**, regardless of
`timelim` or `Loutput`. Unit conversions of raw requests are in memory; the
reader does not save additional full raw copies for each unit.

Files live in `$IFILES/ESM/ESAESM2/`. Examples:

| Product | Filename |
| --- | --- |
| Prepared native Stokes input | `ESAESM2_O.nc` |
| Monthly Stokes | `ESAESM2_O-GRAV-Tmidmonth.nc` |
| Monthly surface density | `ESAESM2_O-SD-Tmidmonth.nc` |
| Monthly potential | `ESAESM2_O-POT-Tmidmonth.nc` |

Monthly caches store the same compact coefficient layout as prepared inputs.
They omit `uncertainty`. The reader ignores estimates stored in older monthly
caches. Use `ForceNew=true` to rebuild an existing cache with midpoint selection.
A cache hit works even when the prepared input is temporarily unavailable.

`prepareesm(..., "ForceNew", true)` replaces the prepared input and invalidates
all its component's `-T*.nc` caches, across units.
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
| `esmPlmt` | N-by-M-by-4, columns degree, order, C and S |
| `esmStdPlmt` | Same labels and layout as `esmPlmt`, with NaN uncertainty columns for ESAESM2 |
| `dates` | N-by-1 MATLAB datetime values at sample times or month midpoints |

M is `(Loutput+1)*(Loutput+2)/2`: 16,471 rows at degree 180 or 1,891 at degree
60. Omitting `Loutput` retains the native degree. A larger requested degree pads
coefficients with NaN, without changing the valid degree/order labels. Options
also support `OutputFormat="traditional"` (M-by-4-by-N),
`TimeFormat="datenum"`, and `Unit="GRAV"` or `"POT"`.

`GRAV` returns dimensionless Stokes coefficients without requiring gravity
conversion data. `SD` uses the existing `convertgravity` implementation, source
radius, project density of 5517 kg/m³, and ISSM load Love numbers
with CF degree 1. Its units are kg/m², numerically equal to mm
of fresh water. `POT` follows the existing radius-times-Stokes convention.
The importer reads a positive finite source radius for unit conversion.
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
refresh and invalidation, disabled saving, missing months, unit conversion,
low degrees, layouts, padding, malformed inputs and the GRACE epoch demo.
NetCDF tests check stored integer labels, singleton
dimensions, exact round trips for lmcosi and compact layouts, inferred labels,
additional attributes, preservation of existing files on rejected writes, and
the actual time/degree slab arguments used by native and cached reads.
