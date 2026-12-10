# Unified Localisation of Mass over Oceans (ULMO)

[![DOI](https://zenodo.org/badge/839424980.svg)](https://doi.org/10.5281/zenodo.17625698)

A mostly MATLAB pipeline for using GRACE satellite gravimetry, altimetry-steric measurements, and forward modelling to study ocean mass change over ocean basins, with extended functionalities for Slepian functions and sea level equation modelling.

Research findings using this code were presented at the [AGU24 Fall Meeting](https://agu.confex.com/agu/agu24/meetingapp.cgi/Paper/1579620). A manuscript is submitted to *JGR: Solid Earth* and is available on [EarthArXiv](https://doi.org/10.31223/X5RR16).

![Example of Slepian functions over the Pacific Ocean](images/cover.svg)

## Functionalities

See the [Functions](docs/functions.md) page for a list of public functions in this repository, along with their descriptions and dependencies.

See [Linear sea-level and low-degree solvers](docs/linear-sle.md) for the shared matrices, response maps, uncertainty propagation and cache reuse.

See [Cached ESAESM2 fields and monthly means](docs/esm-grace-epochs.md) for downloading the full 1995–2006 synthetic mass record (or an optional single-epoch proof of concept), converting components to GRACE-compatible coefficient arrays, and plotting native versus truncated fields.

## Installation

1. Download or clone this repository to your local machine.
2. From the repository root, run `addpath(genpath(pwd))` to include `toolbox/` and the existing source folders.
3. Install the dependencies listed below and ensure their paths are configured properly, and the search order is set correctly (ULMO should be at the top of the order in `pathdef.m`).

## Tests

After configuring the dependencies, run the MATLAB suite from the repository root with `runtests("tests", IncludeSubfolders=true)`.

## Cached data

ULMO uses unversioned cache filenames and does not store or validate a cache version in the file. A reader can reuse a cache when it contains all the variables that reader needs. If any required variable is missing, the reader regenerates the data and saves them at the same path when saving is enabled.

Users are responsible for clearing outdated caches, including after a change in processing. Functions such as `grace2plmt_new` also provide a `ForceNew` option to control when data are refreshed.

## Dependencies

Functions in this repository may call or overwrite functions from the following packages. Please ensure they are installed and the paths are configured properly before running the functions in this repository.

- [slepian_alpha](https://github.com/csdms-contrib/slepian_alpha.git): Computation of Slepian functions on the sphere
- [slepian_bravo](https://github.com/csdms-contrib/slepian_bravo.git): Conversion between spherical harmonics and Slepian functions
- [slepian_delta](https://github.com/csdms-contrib/slepian_delta.git): Processing GRACE data and GIA models
- [ISSM](https://github.com/ISSMteam/ISSM.git) or [ALMA3](https://github.com/danielemelini/ALMA3.git) if you wish to use their Love numbers
- [Gibbs Seawater Toolbox (GSW)](https://www.teos-10.org/software.htm): Computation of steric sea level from temperature and salinity

---

Last modified: 2026/12/10, [En-Chi Lee (@williameclee)](mailto:williameclee@arizona.edu)
