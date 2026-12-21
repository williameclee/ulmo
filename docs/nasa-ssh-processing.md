# NASA-SSH reference-mission sea level anomalies

## Import weekly maps

Set `IFILES` to the ULMO data directory and `NASA_SSH_INPUT_FOLDER` to the
folder containing `NASA-SSH_alt_ref_simple_grid_v1_YYYYMMDD.nc` files from
[NASA-SSH reference-mission simple grid v1](https://doi.org/10.5067/NSREF-SG0V1).

```matlab
weeklyPath = ulmo.ssh.importNasassh(getenv('NASA_SSH_INPUT_FOLDER'));
[ssh, sigma, time, lon, lat] = ssh2lonlatt("NASASSH");
```

The importer checks each file and writes `IFILES/SSH/NASASSH.nc`. It preserves
the native 0.5° grid and double-precision anomalies in metres relative to DTU21.
Invalid cells become NaN. Entirely missing maps retain their timestamps.
The importer applies no additional corrections. Publishing a new aggregate
requires hard-link support. Use `ForceNew=true` to replace an existing file.

The netCDF variable `ssh(time, lon, lat)` appears in MATLAB as latitude ×
longitude × time. The default reader output follows this order. Use
`OutputFormat="ndgrid"` for longitude first and `Unit="mm"` for millimetres.
NASA-SSH supplies no uncertainty estimate, so `sigma` is empty.

## Average and project observations

```matlab
[monthly, ~, time] = ssh2lonlatt("NASASSH", TimeStep="midmonth");
[grace, ~, graceTime] = ssh2lonlatt("NASASSH", TimeStep="GRACE");
[coeffs, dates, fit] = ssh2slept("NASASSH", domain, L);
```

Each weekly map uses ten days of observations. The overlapping source
intervals in `time_bounds` describe coverage. For each cell, `ssh2lonlatt`
gives equal weight to available maps whose central timestamps fall in the
epoch, including its start and excluding its end. Empty cells return NaN.
Spatial interpolation, when requested, precedes averaging.

The reader selects monthly and GRACE epochs by midpoint within the native
timestamp span. This rule can omit edge months and does not require complete
coverage. Time limits select output dates after averaging. GRACE epochs
require the CSR RL06 degree-60 solution files. `ssh2slept` fits calendar-month
means on the native grid and returns monthly midpoints.

## Migrate existing calls

- Replace `processSSHDataNasa` with `ulmo.ssh.importNasassh` and reimport the
  original files. The old `NASASSH.mat` contains rounded single-precision data.
  The grid reader accepts only netCDF inputs and caches.
- Replace `processSSHMonthlyNasa` and `ssh2lonlatt("NASASSHMonthly")` with
  `ssh2lonlatt("NASASSH", TimeStep="midmonth")`. Use the five grid outputs.
- Pass `"NASASSH"` to `ssh2slept`. Remove `dropPartialMonths` and references to
  `fit.partialMonth`. The projection cache name includes `Tmidmonth`.
- After replacing native data, use `ForceNew=true` for each affected grid or
  projection. A forced projection also refreshes its monthly grid. Use
  `SaveData=false` to suppress cache writes.

## Comparisons with other altimetry products

| Product used for comparison | Grid spacing | Time sampling | Mapping and observations |
| --- | --- | --- | --- |
| NASA-SSH simple grid v1 | 0.5° | Seven-day interval, ten-day windows | Gaussian weighting of reference-mission observations |
| MEaSUREs v2205 | 1/6° | Five-day interval | Kriging of reference and complementary mission observations |
| DUACS DT2024 monthly SLA | 0.125° | Calendar-month means | All-satellite mapped anomalies |

NASA-SSH uses DTU21. The DT2024 SLA baseline is the 1993–2012 mean.
Align the anomaly baseline, time span, spatial coverage and averaging
procedure before comparing the products. For NASA-SSH, consult the saved
`gridding_method` global attribute for the parameters recorded in the source file.
Shared satellite observations limit the independence of the products.
[MEaSUREs v2205](https://podaac.jpl.nasa.gov/dataset/SEA_SURFACE_HEIGHT_ALT_GRIDS_L4_2SATS_5DAY_6THDEG_V_JPL2205) · [DUACS DT2024](https://duacs.cls.fr/duacs-system-description/operational-news/duacs-my-system-impacting-version-changes/nov-2024-duacs-dt-2024/)
