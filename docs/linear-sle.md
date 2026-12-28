# Linear Sea-Level and Low-Degree Solvers

`ulmo.sle.solveSle` computes the relative sea-level load for a prescribed
surface load. `ulmo.sle.solveDegree1` estimates missing low-degree GRACE
coefficients from an ocean constraint. Both solvers use the same elastic
Earth response, fixed ocean geometry and mass constraint for fingerprints.

## Full Sea-Level Solution

The examples use the standard ULMO paths, Earth constants, ISSM Love numbers
and whole-ocean geometry. The second example also needs CSR RL06 degree-60
GRACE data, TN14 and the ICE6GD GIA model.

This example applies a unit C20 load in kg/m² with a formal standard
deviation of 0.1 kg/m². Rows follow the usual degree and order sequence.
The two columns hold cosine and sine coefficients.

```matlab
L = 60;
ocean = ulmo.GeoRegion('alloceans', Buffer=0.5);
oceanKernel = ulmo.slepian.kernelcp(L, ocean, BeQuiet=true);
forcing = zeros((L+1)*(L+2)/2, 2);
forcing(4, 1) = 1;
forcingStd = 0.1 * forcing;
[rslLoad, rslStd, meanLevel, meanStd] = ulmo.sle.solveSle( ...
    forcing, forcingStd, L, ocean, OceanKernel=oceanKernel, BeQuiet=true);
```

The solver accepts `cosi` or `lmcosi` arrays and applies the forcing as
supplied. Localise it to land first if required. The relative sea-level load
and its standard deviation use kg/m². Barystatic sea level and its standard
deviation use mm. Pass `[]` for `forcingStd` to skip uncertainty propagation.

## Selected Low-Degree Wstimates

Reuse the ocean kernel above to estimate C10, C11, S11, C21 and S21.
The locator returns one row per output column. Each row gives the
`lmcosi` row and the cosine or sine selector (1 or 2). Add 2 to the selector
to obtain the corresponding column in a four-column `lmcosi` array.

```matlab
[locations, kernelIds, degrees] = ulmo.sle.locateLowDegreeCoefficients(false, false, true);
[coeffs, coeffStds, dates] = ulmo.sle.solveDegree1({'CSR', 'RL06', 60}, L, ...
    Lsle=L, OceanDomain=ocean, OceanKernel=oceanKernel, IncludeC21S21=true, ...
    ForceNew=true, SaveData=false, BeQuiet=true);
```

The locator accepts independent C20, C30 and C21/S21 flags. The solver
always estimates degree 1. Set `IncludeC2030=true` to estimate C20 and C30
together, before the optional C21/S21 pair. Both internal GRACE reads then
skip SLR replacement. Otherwise `C2030Correction` selects the C20/C30 inputs.

The solver removes GIA from degrees 2 and above before estimation and restores
it to estimated coefficients of those degrees. Degree 1 remains GIA-free.
The default output is surface load in kg/m², with one row per epoch.

## Shared Matrices

Internally, each column holds one epoch in kernel order. Let `O` denote
the ocean localisation matrix, `e` the constant-harmonic unit vector, `F`
the forcing and `S` the relative sea-level load. The first column of `O`
is the ocean function and `O(1,1)` is the ocean area fraction. The elastic
Earth response `G+R` includes rotation when enabled. The mass constraint
gives the forcing matrix `KF` and the linear system

```text
P  = I - e*O(1,:)/O(1,1)
KF = P*(G+R) - e*e.'/O(1,1)
A  = I - P*(G+R)*O
A*S = KF*F
```

The private helper [`prepareSleKernels`](../toolbox/+ulmo/+sle/private/prepareSleKernels.m)
constructs the sparse matrices `G+R` and `KF` and supplies the water density
for converting metres of sea level to kg/m².
[`solveSleSystem`](../toolbox/+ulmo/+sle/private/solveSleSystem.m)
uses matrix products in GMRES to apply `A` or its transpose without
constructing another dense matrix. At finite bandwidth, applying `O` twice
can change the result, so the solver retains both applications.
The internal relative residual and iteration count are both zero for a
zero right-hand side.

For the fingerprint method, let `U` be the selected kernel indices and
`K` the remaining indices. The private helper
[`prepareLowDegreeMap`](../toolbox/+ulmo/+sle/private/prepareLowDegreeMap.m)
obtains `H` from one transposed solve per selected coefficient. It then
solves the small ocean constraint once for the matrix `T`, which the
solver applies to all epochs.

```text
H*A = O(U,:)
D = H*KF*(I-O)
B = D(:,U) - O(U,U)
C = O(U,K) - D(:,K)
T = B \ C
loads(U,:) = T * loads(K,:)
variances(U,:) = (T.^2) * variances(K,:)
```

With `Method="uniform"`, the solver uses
`D = -O(U,1)/O(1,1) * e.' * (I-O)` and skips the elastic system.
Neither method needs a full sea-level solution for each epoch.

## Supplied Kernels and Coefficient Caches

Both solvers accept an `OceanKernel` matching the ocean geometry, bandwidth
and harmonic ordering. For `ulmo.sle.solveSle`, use the specified
`KernelOrder` or its default `kernelorder(L)`. For `ulmo.sle.solveDegree1`,
use `kernelorder(Lsle)`.

For fingerprints, `ulmo.sle.solveDegree1` can also use a precomputed
`EarthResponseKernel` (`G+R`) and `ForcingKernel` (`KF`). Supply both
together, or omit both to let the solver construct them. They must match
the ocean kernel, bandwidth, ordering and `RotationFeedback` setting,
with the CF reference frame and ISSM Love numbers. The uniform method
ignores the response and forcing matrices.

A complete coefficient cache takes precedence over supplied kernels.
Use `ForceNew=true` to recompute after changing kernels, observations or
solver settings. Use `SaveData=false` to prevent coefficient cache writes.
The MAT file stores `coeffs`, `coeffStds`, `dates` and the UTC timestamp
`creationDate`. The solver converts the saved surface loads to the requested
units when returning them.

For example, `CSR0660_TN11e-ICE6GD-Ld60_Ls96-Alloceans0-0.5-SLFrot-SD.mat`
uses TN11e and rotational feedback. Using the original GRACE coefficients
gives the prefix `CSR0660-ICE6GD`. Estimating both zonal coefficients gives
`CSR0660-ICE6GD-WC2030` for every SLR selection. The additional-coefficient
flag is `-WC21S21` for C21/S21 alone or `-WC2030C21S21` for both pairs.
Fingerprint filenames end in `-SLF-SD.mat` without rotational feedback.
Uniform solutions share the suffix `-uniform-SD.mat` for both rotation settings.

## Uncertainty and Numerical Settings

Both solvers propagate independent input variances through the complete
response. They retain the correlations induced by localisation, ocean
feedback and mass conservation. They exclude GIA model uncertainty.
CSR mascon GSU files can report zero formal standard deviations.
Those coefficients contribute zero variance, so the propagated uncertainty can be incomplete.

For full fields, the private helper
[`propagateSleVariance`](../toolbox/+ulmo/+sle/private/propagateSleVariance.m)
computes columns of `A \ KF` in blocks and multiplies their element-wise
squares by the corresponding forcing variances. Each uncertain mode
requires a solve. Modes with zero variance at every epoch are skipped.

The default `RelativeTolerance` is `1e-12` for each GMRES solve. Failure to
converge raises an error. Both solvers require a positive `Tolerance`.

| Function | Iteration limit per right-hand side | Absolute check and default tolerance |
| --- | --- | --- |
| `ulmo.sle.solveSle` | `MaxIter=100` | Ocean mass balance, 1e-9 m |
| `ulmo.sle.solveDegree1` | `SleMaxIter=100` | Low-degree constraint, 1e-6 kg/m² |

The linear solvers do not accept `Solver` or the legacy iteration options
`InitialRSL` and `OceanVarianceKernel` for the full solution or `MaxIter`
and `SleTolerance` for degree 1.

The tests use `legacy/solvesle_iteration.m`, `legacy/solvedegree1_iteration.m`
and `legacy/prepareoceanvariancekernel.m` as independent references for
fixed-point iteration and the earlier diagonal variance approximation.
