# Changelog

## visiumStitched 1.7.3

BUG FIXES

- Fixed the `R CMD check` NOTE about “no visible binding for global
  variable” in the internal functions
  [`.fit_to_array_lsap()`](https://research.libd.org/visiumStitched/reference/dot-fit_to_array_lsap.md)
  and
  [`.map_lsap()`](https://research.libd.org/visiumStitched/reference/dot-map_lsap.md),
  which use column names such as `key` and `pxl_row_in_fullres` with
  `dplyr`.

## visiumStitched 1.7.2

SIGNIFICANT USER-VISIBLE CHANGES

- `visiumStitched` now uses `cli` and `rlang` for its error, warning,
  and other messages, following the tidyverse style, as done in
  `biocthis` for <https://github.com/lcolladotor/biocthis/issues/47>.
  Errors about missing columns or files now list which ones are missing.

## visiumStitched 1.7.1

MINOR IMPROVEMENTS

- Updated the GitHub Actions workflow with
  `biocthis::use_bioc_github_action()` from `biocthis` version 1.25.24,
  keeping the lines specific to `visiumStitched`.
- Added the R-universe GitHub Actions workflow with
  `biocthis::use_bioc_runiverse_action()`. It runs the same build,
  check, and `BiocCheck` steps that R-universe runs for Bioconductor
  packages. The `README` now has two R-universe badges: one for the
  Bioconductor R-universe checks at
  <https://bioc.r-universe.dev/visiumStitched> and one for the results
  of this workflow.
- The `URL` field of `DESCRIPTION` and `_pkgdown.yml` now include the
  URL of the documentation website, as
  [`pkgdown::check_pkgdown()`](https://pkgdown.r-lib.org/reference/check_pkgdown.html)
  requires.

## visiumStitched 1.1.1

NEW FEATURES

- [`build_SpatialExperiment()`](https://research.libd.org/visiumStitched/reference/build_SpatialExperiment.md)
  (and
  [`add_array_coords()`](https://research.libd.org/visiumStitched/reference/add_array_coords.md))
  takes a new parameter `algorithm` whose default is now “LSAP”. The
  older implementation is available via the “Euclidean” algorithm. The
  now LSAP approach is a significant improvement in how new array
  coordinates are assigned, preventing all duplicate and most empty
  mappings within a single capture area, leading to improvements in
  downstream applications like clustering.

## visiumStitched 0.99.0

NEW FEATURES

- Initial version of the `visiumStiched` package that provides utilities
  for stitching together Visium capture areas and enables seamless
  downstream spatially-aware clustering methods to identify clusters on
  the stitched data. An example postmortem human brain dataset composed
  of 3 Visium capture areas was generated to demonstrate the utility of
  `visiumStitched`. The dataset is available from
  `spatiaLIBD::fetch_data()` version 1.17.8 or newer. The example data
  is described at <https://research.libd.org/visiumStitched_brain/>.
