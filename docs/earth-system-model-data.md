# ESAESM2 Fields and Monthly Means

The [ESAESM2 archive](https://isdc-data.gfz.de/future_missions/esaesm/ESAESM2/) provides six-hour Stokes coefficients through degree and order 180 for 1995–2006.
Use [`ulmo.esm.importEsm`](../toolbox/+ulmo/+esm/importEsm.m) to import each component once and [`ulmo.esm.esm2plmt`](../toolbox/+ulmo/+esm/esm2plmt.m) to read six-hour fields or monthly means.

## Download and Prepare the Data

Set `IFILES` to the same data directory in your shell and MATLAB.
From the repository root, download terrestrial hydrology (`H`), land ice (`I`) and ocean (`O`) for the plotting example.

```sh
python3 tools/download_esm.py --components H I O
```

Omitting `--components H I O` adds the IB-corrected atmosphere (`A`), solid Earth (`S`) and the sum of all five components (`AOHIS`).
Rerun the same command to resume an interrupted download.

In MATLAB, import the downloaded GFC files into one NetCDF file per component.

```matlab
sourceFolder = fullfile(getenv("IFILES"), "ESM", "ESAESM2", "raw");
for component = ["H", "I", "O"]
    ulmo.esm.importEsm(sourceFolder, component);
end
```

## Read Six-Hour Fields or Monthly Means

Read six-hour ocean fields for January 2003 or monthly means for the full record.

```matlab
timeRange = [datetime(2003, 1, 1), datetime(2003, 1, 31, 18, 0, 0)];
[raw, rawDates] = ulmo.esm.esm2plmt("O", timeRange);
[monthly, monthlyDates] = ulmo.esm.esm2plmt("O", [], "midmonth", Loutput=60);
```

Use two unzoned `datetime` values in UTC for an inclusive range or `[]` for all dates.
With `"midmonth"`, the range selects months by midpoint.
Each mean uses all available samples in that calendar month, even outside the requested range.
A month with no samples retains its midpoint and has `NaN` coefficients.

| Option | Result |
| --- | --- |
| `Quantity="SD"` (default) | Surface load in kg/m², numerically equal to mm of fresh water |
| `Quantity="GRAV"` | Dimensionless Stokes coefficients |
| `Quantity="POT"` | Geoid height in metres |
| `Loutput` | Maximum degree from 0 to 180 (default 180) |

The default array has dimensions `N × M × 4` for `N` epochs and `M` degree–order pairs.
The four columns contain degree, order, cosine coefficient and sine coefficient.
Use `OutputFormat="traditional"` for `M × 4 × N`.

### Refresh Monthly Means

The first monthly request caches the full record at native degree for all output quantities.
If you replace a prepared file, refresh its monthly means separately.

```matlab
ulmo.esm.importEsm(sourceFolder, "O", ForceNew=true);
[monthly, monthlyDates] = ulmo.esm.esm2plmt("O", [], "midmonth", ForceNew=true, Loutput=60);
```

## Plot a GRACE Epoch

For each component (`H`, `I` and `O`), [`esm2plmt_demo`](../demos/esm2plmt_demo.m) compares the native surface load field with the same field truncated to degree 60.
With the CSR RL06 degree-60 GSM files available, these dates select the January 2003 epoch.

```matlab
timeRange = [datetime(2003, 1, 10), datetime(2003, 1, 20)];
esm2plmt_demo(timeRange);
```

The `"GRACE"` schedule uses CSR epoch bounds and inserts synthetic epochs for missing months.
The inclusive limits in `timeRange` must contain exactly one epoch midpoint.
The demo averages the available six-hour samples over the full epoch, including samples outside `timeRange`.

## Interpret the Fields

- The fields are anomalies that retain $C_{0,0}$ and degree 1.
- The ocean field includes a uniform mass-compensation layer.
- The sum of `H`, `I` and `O` excludes the atmosphere and solid Earth and does not form a closed whole-Earth mass budget.
- For the solid Earth, `"SD"` represents equivalent mass per unit area.
- ESAESM2 provides no formal uncertainties.

See the [archive README](https://isdc-data.gfz.de/future_missions/esaesm/ESAESM2/README.txt) and [Dobslaw et al. (2015)](https://doi.org/10.1007/s00190-014-0787-8) for the model conventions.
