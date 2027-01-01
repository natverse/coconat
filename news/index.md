# Changelog

## coconat (development version)

- [`id2char()`](https://rdrr.io/pkg/nat.utils/man/id2char.html) now
  comes from the nat.utils package, and is re-exported so that existing
  code keeps working. It also accepts factors, and ids that may be wrong
  (`numeric` ids of 2^53 or more, and numbers that are not whole) now
  become `NA` with a warning.

## coconat 0.1.2

- Add
  [`add_cluster_info()`](https://natverse.org/coconat/reference/add_cluster_info.md)
  by [@jefferis](https://github.com/jefferis) in
  <https://github.com/natverse/coconat/pull/5>
- give `cosine_heatmap()` a `heatmap` argument
- work on enabling a plugin architecture for registering datasets
  [`dataset_names()`](https://natverse.org/coconat/reference/dataset_names.md)
  **Full Changelog**:
  <https://github.com/natverse/coconat/compare/v0.1.1>…v0.1.2

## coconat 0.1.1

- Added a `NEWS.md` file to track changes to the package.
- Add support for interactive heatmap by
  [@jefferis](https://github.com/jefferis) in
  <https://github.com/natverse/coconat/pull/2>
- Dev version by [@jefferis](https://github.com/jefferis) in
  <https://github.com/natverse/coconat/pull/3>
- interactive heatmap improvements by
  [@jefferis](https://github.com/jefferis) in
  <https://github.com/natverse/coconat/pull/4>

**Full Changelog**:
<https://github.com/natverse/coconat/compare/v0.1.0>…v0.1.1

## coconat 0.1.0

- First released version
