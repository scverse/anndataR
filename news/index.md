# Changelog

## anndataR 1.5.0

- Add `"zstd"` as a `compression` option in
  [`write_h5ad()`](https://anndataR.scverse.org/reference/write_h5ad.md),
  and require `rhdf5 >= 2.59.1`. Python **anndata** can only read
  zstd-compressed H5AD files after `import hdf5plugin` (PR
  [\#604](https://github.com/scverse/anndataR/issues/604)).
- Require `Rarr >= 2.3.17` and stop passing its deprecated `order`
  argument, whose warning made every Zarr write noisy. Writing an empty
  integer array no longer warns either. Rarr now writes Zarr v2 arrays
  in column-major (`"F"`) order and Zarr v3 arrays in row-major (`"C"`)
  order; Python **anndata** reads both (PR
  [\#625](https://github.com/scverse/anndataR/issues/625), PR
  [\#615](https://github.com/scverse/anndataR/issues/615),
  Huber-group-EMBL/Rarr#352).
- Fix
  [`write_zarr()`](https://anndataR.scverse.org/reference/write_zarr.md)
  deleting data outside the store, such as the other tables in a
  SpatialData store, when a key in `uns`, a column name or a
  [`write_elem()`](https://anndataR.scverse.org/reference/write_elem.md)
  name has a `..` segment. Such names now raise an error, as in Python
  **anndata**: `.` and `..` segments for Zarr, and `.` segments for
  H5AD, which made the element unreadable (PR
  [\#627](https://github.com/scverse/anndataR/issues/627)).
- Fix
  [`write_zarr()`](https://anndataR.scverse.org/reference/write_zarr.md)
  writing scalars as arrays of length 1, which Python **anndata** read
  back as 1-element arrays, e.g. the string `"['abc']"` instead of
  `"abc"`; scalars are now 0-dimensional arrays with shape `[]` (PR
  [\#615](https://github.com/scverse/anndataR/issues/615), issue
  [\#608](https://github.com/scverse/anndataR/issues/608)).
- Fix
  [`as_AnnData()`](https://anndataR.scverse.org/reference/as_AnnData.md)
  failing on a `SingleCellExperiment` with `DelayedArray` assays, such
  as one created from a backed `AnnData`, with `DelayedArray >= 0.41.1`,
  which no longer exports [`t()`](https://rdrr.io/r/base/t.html) (PR
  [\#629](https://github.com/scverse/anndataR/issues/629)).
- Compare values, shapes and data types in the roundtrip tests where
  Python **anndata** reads what anndataR wrote: `expect_equal_py()` only
  compared the Python type. The differences this brings up are recorded
  in `inst/known_issues.yaml` (PR
  [\#633](https://github.com/scverse/anndataR/issues/633)).
- Fix
  [`write_zarr()`](https://anndataR.scverse.org/reference/write_zarr.md)
  writing integers in the narrowest type that holds the values,
  e.g. uint8 for `c(200L, 100L)`. Python computes in the type it reads,
  so adding such an array to itself gave 144 and 200. Integers are now
  written as int64 and the indices of sparse matrices as int32, as
  [`write_h5ad()`](https://anndataR.scverse.org/reference/write_h5ad.md)
  does (PR [\#634](https://github.com/scverse/anndataR/issues/634)).
- Require `ZarrArray >= 1.3.3` for backed Zarr reads: its
  `ZarrSparseMatrix()` no longer transposes sparse matrices, so anndataR
  no longer transposes them back (PR
  [\#636](https://github.com/scverse/anndataR/issues/636)).
- Fix
  [`r_to_py()`](https://rstudio.github.io/reticulate/reference/r-py-conversion.html)
  and
  [`as_ReticulateAnnData()`](https://anndataR.scverse.org/reference/as_ReticulateAnnData.md)
  dropping the columns of `obs` and `var` when the object has an `X` (PR
  [\#638](https://github.com/scverse/anndataR/issues/638), issue
  [\#628](https://github.com/scverse/anndataR/issues/628)).
- `ReticulateAnnData$new()` numbers missing `obs_names` and `var_names`
  `"1"`, `"2"`, … as
  [`AnnData()`](https://anndataR.scverse.org/reference/AnnData.md) does,
  instead of `"cell1"`/`"gene1"` with `X` and `"obs1"`/`"var1"` without,
  and no longer replaces given names such as `"1"`, `"2"` when there is
  no `X` (PR [\#638](https://github.com/scverse/anndataR/issues/638)).

## anndataR 1.4.0

- Add
  [`read_elem()`](https://anndataR.scverse.org/reference/read_elem.md)
  and
  [`write_elem()`](https://anndataR.scverse.org/reference/write_elem.md)
  for reading and writing single elements of H5AD files and Zarr stores
  (PR [\#582](https://github.com/scverse/anndataR/issues/582), issue
  [\#566](https://github.com/scverse/anndataR/issues/566)).
- Fix
  [`read_h5ad()`](https://anndataR.scverse.org/reference/read_h5ad.md)
  and
  [`read_zarr()`](https://anndataR.scverse.org/reference/read_zarr.md)
  losing a whole element, e.g. all of `uns`, when one of its items can’t
  be read. That item is now skipped with a warning naming it (PR
  [\#582](https://github.com/scverse/anndataR/issues/582), issue
  [\#583](https://github.com/scverse/anndataR/issues/583)).

## anndataR 1.3.5

- Add a `group` argument to
  [`read_h5ad()`](https://anndataR.scverse.org/reference/read_h5ad.md),
  [`write_h5ad()`](https://anndataR.scverse.org/reference/write_h5ad.md),
  [`as_HDF5AnnData()`](https://anndataR.scverse.org/reference/as_HDF5AnnData.md)
  and `HDF5AnnData`, to read and write an `AnnData` stored in a group
  inside an HDF5 file, e.g. a modality inside a `.h5mu` file (PR
  [\#521](https://github.com/scverse/anndataR/issues/521), issue
  [\#466](https://github.com/scverse/anndataR/issues/466)).
- Fix
  [`as_AnnData()`](https://anndataR.scverse.org/reference/as_AnnData.md)
  failing with `` `rownames(X)` is not as expected `` when the assay of
  a `SingleCellExperiment` mapped to `X` has different dimnames than the
  object (PR [\#576](https://github.com/scverse/anndataR/issues/576),
  issue [\#390](https://github.com/scverse/anndataR/issues/390)).
- Fix
  [`as_AnnData()`](https://anndataR.scverse.org/reference/as_AnnData.md)
  dropping the loadings of a Seurat reduction when their row names
  already match the feature names of the object (PR
  [\#592](https://github.com/scverse/anndataR/issues/592)).
- Ensure Zarr v2 string arrays don’t get the `vlen-utf8` filter twice,
  since an upcoming version of Rarr might already specify this (PR
  [\#557](https://github.com/scverse/anndataR/issues/557),
  Huber-group-EMBL/Rarr#111).
- Fix
  [`as_Seurat()`](https://anndataR.scverse.org/reference/as_Seurat.md)
  failing with
  `No feature overlap between existing object and new layer data` when
  `var_names` contain underscores: the underscores are now replaced with
  dashes in the feature names of the `Seurat` object, with a warning (PR
  [\#593](https://github.com/scverse/anndataR/issues/593), issue
  [\#476](https://github.com/scverse/anndataR/issues/476)).
- Require `rhdf5 >= 2.57.13`, which fixes the spurious `NA_character_`
  warning for numeric datasets containing `NA`, and remove the skips in
  the file closure tests (PR
  [\#579](https://github.com/scverse/anndataR/issues/579),
  Huber-group-EMBL/rhdf5#241).
- Error when writing a logical matrix containing `NA` to H5AD or Zarr,
  instead of writing a `nullable-boolean` that neither R nor Python
  **anndata** can read back. Convert it to numeric first (issue
  [\#545](https://github.com/scverse/anndataR/issues/545)).
- Require `Rarr >= 2.1.59`, which fixes reading and writing Zarr stores
  on R 4.6.2: every zstd-compressed array failed there with
  `argument is of length zero` (PR
  [\#591](https://github.com/scverse/anndataR/issues/591),
  Huber-group-EMBL/Rarr#298).
- Write a length 1 `NA_character_` as a `nullable-string-array` to Zarr
  and H5AD, so that it stays missing: Zarr stored it as the string
  `"NA"`, and Python **anndata** read it from H5AD as an empty string
  (PR [\#585](https://github.com/scverse/anndataR/issues/585), issue
  [\#581](https://github.com/scverse/anndataR/issues/581)).
- Regenerate the man pages, which still showed the old default
  `compression` of
  [`write_zarr()`](https://anndataR.scverse.org/reference/write_zarr.md)
  and missed a contributor (PR
  [\#594](https://github.com/scverse/anndataR/issues/594)).
- Fix writing empty arrays to Zarr v3, which produced stores that Python
  **anndata** couldn’t read: empty dimensions now get a chunk size of 1,
  as zarr-python does (PR
  [\#587](https://github.com/scverse/anndataR/issues/587),
  Huber-group-EMBL/Rarr#294).
- Add `backed = TRUE` to
  [`read_zarr()`](https://anndataR.scverse.org/reference/read_zarr.md)
  and
  [`as_ZarrAnnData()`](https://anndataR.scverse.org/reference/as_ZarrAnnData.md)
  to read matrices as ZarrArray-backed DelayedArrays (PR
  [\#507](https://github.com/scverse/anndataR/issues/507)).
- Add <https://bioc.r-universe.dev> as a repository in the workflows
  that check against Bioconductor devel, so that new versions of
  dependencies can be installed before they reach the Bioconductor
  repositories (PR
  [\#595](https://github.com/scverse/anndataR/issues/595)).
- Add Umami analytics to the **{pkgdown}** site (PR
  [\#590](https://github.com/scverse/anndataR/issues/590)).

## anndataR 1.3.4

- Replace the internal `create_zarr()` and `create_zarr_group()` helpers
  with
  [`Rarr::write_zarr_group()`](https://huber-group-embl.github.io/Rarr/reference/write_zarr_group.html)
  and require `Rarr >= 2.1.27` (PR
  [\#490](https://github.com/scverse/anndataR/issues/490)).
- Use zstd by default in
  [`write_zarr()`](https://anndataR.scverse.org/reference/write_zarr.md)
  (PR [\#540](https://github.com/scverse/anndataR/issues/540)).
- Write length 1 `data.frame` columns and indices as arrays instead of
  scalars (PR [\#556](https://github.com/scverse/anndataR/issues/556),
  issue [\#553](https://github.com/scverse/anndataR/issues/553)).
- Fix writing integer matrices containing `NA` to Zarr, which produced
  stores that couldn’t be read back: as for H5AD, they are now written
  as double (PR [\#546](https://github.com/scverse/anndataR/issues/546),
  issue [\#542](https://github.com/scverse/anndataR/issues/542)).
- Keep `NA` in double and integer matrices written to H5AD instead of
  replacing it with `NaN`, so that `NA` and `NaN` can still be told
  apart when reading the file back in R. Python **anndata** reads both
  as `NaN` (PR [\#546](https://github.com/scverse/anndataR/issues/546)).
- Fix the error and warning messages when reading or writing an element
  fails: the original error is now shown as the cause, instead of being
  parsed as a **cli** expression, which failed with
  `` Could not parse cli `{}` expression `` (PR
  [\#547](https://github.com/scverse/anndataR/issues/547), issue
  [\#531](https://github.com/scverse/anndataR/issues/531)).
- Check that the indices of sparse matrices fit their shape when reading
  H5AD files and Zarr stores, with an error that suggests the indices
  may not be 0-based (PR
  [\#547](https://github.com/scverse/anndataR/issues/547), issue
  [\#531](https://github.com/scverse/anndataR/issues/531)).
- Fix writing non-ASCII strings to H5AD files by using UTF-8 for string
  datasets (PR [\#555](https://github.com/scverse/anndataR/issues/555),
  issue [\#400](https://github.com/scverse/anndataR/issues/400)).
- Re-enable testing against Python **anndata** \>= 0.13, and remove the
  warning that `ReticulateAnnData` gave for these versions (PR
  [\#569](https://github.com/scverse/anndataR/issues/569), issue
  [\#514](https://github.com/scverse/anndataR/issues/514)).
- Skip the Python-written Zarr v2 roundtrip tests when the installed
  Python **anndata** can no longer write Zarr v2, as **anndata** main
  does (PR [\#568](https://github.com/scverse/anndataR/issues/568),
  issue [\#514](https://github.com/scverse/anndataR/issues/514)).
- Skip the `None` key that Python **anndata** \>= 0.13 uses for `X` when
  reading layers through `ReticulateAnnData` and
  [`py_to_r()`](https://rstudio.github.io/reticulate/reference/r-py-conversion.html),
  and keep `X` when setting `layers` (PR
  [\#563](https://github.com/scverse/anndataR/issues/563), issue
  [\#514](https://github.com/scverse/anndataR/issues/514)).
- Ignore the `None (.X)` entry that Python **anndata** \>= 0.13.2 lists
  under `layers:` when comparing printed objects in the roundtrip tests
  (PR [\#564](https://github.com/scverse/anndataR/issues/564), issue
  [\#514](https://github.com/scverse/anndataR/issues/514)).
- Drop 3D layers from the layers roundtrip tests, because Python
  **anndata** \>= 0.13 refuses to write them (PR
  [\#571](https://github.com/scverse/anndataR/issues/571), issue
  [\#514](https://github.com/scverse/anndataR/issues/514)).
- Require `Rarr >= 2.1.45` to read the sharded Zarr v3 stores that
  Python **anndata** \>= 0.13 writes by default, because older versions
  can return wrong values for sharded arrays (PR
  [\#572](https://github.com/scverse/anndataR/issues/572), issue
  [\#514](https://github.com/scverse/anndataR/issues/514)).

## anndataR 1.3.3

- Add a strict mode for the Python tests: with
  `ANNDATAR_TEST_REQUIRE_PYTHON=true`, the Python skip helpers error
  with the actual import error instead of skipping, so that a broken
  Python environment can’t silently skip all Python tests. Used by
  scverse/integration-testing to test against anndata main (PR
  [\#533](https://github.com/scverse/anndataR/issues/533), issue
  [\#515](https://github.com/scverse/anndataR/issues/515)).
- Fix writing `data.frame`s in `obsm`/`varm` so that the stored index is
  the `obs_names`/`var_names` of the parent object instead of R’s
  automatic row numbers, which produced files that Python **anndata**
  refused to read (PR
  [\#501](https://github.com/scverse/anndataR/issues/501), PR
  [\#525](https://github.com/scverse/anndataR/issues/525)).

## anndataR 1.3.2

- Support the `anndata.AnnData` class name used by Python anndata \>=
  0.13 in
  [`py_to_r()`](https://rstudio.github.io/reticulate/reference/r-py-conversion.html)
  and `ReticulateAnnData`, and warn that anndata \>= 0.13 is not fully
  supported yet (PR
  [\#510](https://github.com/scverse/anndataR/issues/510), issue
  [\#499](https://github.com/scverse/anndataR/issues/499)).
- Add support for `nullable-string-array` elements in H5AD and Zarr (PR
  [\#480](https://github.com/scverse/anndataR/issues/480)).
- Fix `hdf5_write_boolean_dataset()` writing logical matrices as flat 1D
  datasets instead of preserving their shape (PR
  [\#496](https://github.com/scverse/anndataR/issues/496)).
- Remove the workaround for LZF compression of VLen strings and require
  `rhdf5 >= 2.57.5`, which fixes the issue upstream (PR
  [\#497](https://github.com/scverse/anndataR/issues/497)).
- Pin Python `mudata` to `< 0.4` in the `usage_python` vignette, as
  mudata 0.4 can no longer read the legacy example `.h5mu` file (PR
  [\#512](https://github.com/scverse/anndataR/issues/512), issue
  [\#511](https://github.com/scverse/anndataR/issues/511)).
- Pin Python `mudata` to `< 0.4` in the pkgdown and macOS-Intel check
  workflows as well, because
  [`py_require()`](https://rstudio.github.io/reticulate/reference/py_require.html)
  pins in the vignette are ignored when `RETICULATE_PYTHON` is forced
  (PR [\#518](https://github.com/scverse/anndataR/issues/518), issue
  [\#511](https://github.com/scverse/anndataR/issues/511)).
- Remove the `as.na` attribute that rhdf5 2.57.12 adds to datasets
  containing `NA` when comparing R-written files to Python-written ones
  in the roundtrip tests (PR
  [\#519](https://github.com/scverse/anndataR/issues/519), issue
  [\#517](https://github.com/scverse/anndataR/issues/517)).
- Skip the H5AD file-closure tests while rhdf5 2.57.12 emits a spurious
  `NA_character_` warning for numeric datasets containing `NA`, tracked
  as a known issue until the fix from Huber-group-EMBL/rhdf5#242 reaches
  Bioconductor devel (PR
  [\#520](https://github.com/scverse/anndataR/issues/520)).
- Remove the special handling of Zarr v3 structured datatypes in the
  tests, now that `Rarr` supports them (PR
  [\#498](https://github.com/scverse/anndataR/issues/498)).
- Check `RELEASE_*` branches against Bioconductor release and `devel`
  against Bioconductor devel, instead of checking `devel` against both
  (PR [\#502](https://github.com/scverse/anndataR/issues/502)).
- Run BiocCheck on `RELEASE_*` branches as well as on `devel` (PR
  [\#504](https://github.com/scverse/anndataR/issues/504)).

## anndataR 1.3.1

- Add support for reading backed objects using `DelayedArray` matrices,
  including a `backed` argument for `HDF5AnnData` and `InMemoryAnnData`,
  and conversion of backed `AnnData` objects to
  `SingleCellExperiment`/`Seurat` (PR
  [\#387](https://github.com/scverse/anndataR/issues/387)).
- Add support for writing Zarr v3 stores, using (i) `zarr_format`
  argument of
  [`write_zarr()`](https://anndataR.scverse.org/reference/write_zarr.md)/[`as_ZarrAnnData()`](https://anndataR.scverse.org/reference/as_ZarrAnnData.md)
  or (ii) the `anndataR.zarr_format` option. New stores are written as
  Zarr v3 by default (PR
  [\#455](https://github.com/scverse/anndataR/issues/455)).
- Write strings as VLen-UTF8 rather than as fixed-width, so that string
  arrays read back as variable length strings in Python `anndata` (PR
  [\#455](https://github.com/scverse/anndataR/issues/455)).
- Use the format of an existing Zarr store when writing to it and
  truncate the store when `mode = "w"`, so that a store can no longer
  end up with a mix of Zarr v2 and v3 nodes (PR
  [\#455](https://github.com/scverse/anndataR/issues/455)).
- Enable additional linters and optimise several suboptimal code
  patterns (PR [\#453](https://github.com/scverse/anndataR/issues/453)).
- Fix `create_zarr()` so that Zarr stores can be created at relative
  paths and at paths containing regex metacharacters (PR
  [\#478](https://github.com/scverse/anndataR/issues/478)).
- Fix use of `&` instead of `&&` when validating column names in
  `AbstractAnnData` (PR
  [\#487](https://github.com/scverse/anndataR/issues/487)).
- Update tests to take into account the `Rarr` structured datatype
  breaking change (PR
  [\#462](https://github.com/scverse/anndataR/issues/462)).
- Temporarily require Python `anndata < 0.13.0` in tests, workflows and
  the Python usage vignette (PR
  [\#481](https://github.com/scverse/anndataR/issues/481)).
- Add Zarr to the benchmarks (PR
  [\#446](https://github.com/scverse/anndataR/issues/446)).
- Add Bioconductor R-universe checks (PR
  [\#470](https://github.com/scverse/anndataR/issues/470)).
- Fix CI runners (PR
  [\#457](https://github.com/scverse/anndataR/issues/457)).
- Upgrade to roxygen2 8.0.0.
- Simplify roxygen documentation for the H5AD and Zarr helpers by using
  `@inheritParams` (PR
  [\#479](https://github.com/scverse/anndataR/issues/479)).
- Update `CITATION` with the published paper (PR
  [\#464](https://github.com/scverse/anndataR/issues/464)).
- Mark Zarr support as implemented in the class diagram (PR
  [\#460](https://github.com/scverse/anndataR/issues/460)).

## anndataR 1.3.0

- Bioconductor 3.24 devel

## anndataR 1.2.3

Backported from the development branch (PR
[\#538](https://github.com/scverse/anndataR/issues/538)):

- Fix writing `data.frame`s in `obsm`/`varm` so that the stored index is
  the `obs_names`/`var_names` of the parent object instead of R’s
  automatic row numbers, which produced files that Python **anndata**
  refused to read (PR
  [\#501](https://github.com/scverse/anndataR/issues/501), PR
  [\#525](https://github.com/scverse/anndataR/issues/525)).
- Pin Python to 3.14 in the benchmark and pkgdown workflows, as `h5py`
  has no wheels for Python 3.15 yet (PR
  [\#534](https://github.com/scverse/anndataR/issues/534)).

## anndataR 1.2.2

Backported from the development branch (PR
[\#503](https://github.com/scverse/anndataR/issues/503), PR
[\#523](https://github.com/scverse/anndataR/issues/523)):

- Add support for `nullable-string-array` elements in H5AD and Zarr (PR
  [\#480](https://github.com/scverse/anndataR/issues/480)).
- Fix `hdf5_write_boolean_dataset()` writing logical matrices as flat 1D
  datasets instead of preserving their shape (PR
  [\#496](https://github.com/scverse/anndataR/issues/496), thanks
  [@JuanTejedor](https://github.com/JuanTejedor)!).
- Check `RELEASE_*` branches against their own Bioconductor version
  instead of against Bioconductor devel, and run the checks on pushes to
  release branches (PR
  [\#502](https://github.com/scverse/anndataR/issues/502)).
- Support the `anndata.AnnData` class name used by Python anndata \>=
  0.13 in
  [`py_to_r()`](https://rstudio.github.io/reticulate/reference/r-py-conversion.html)
  and `ReticulateAnnData`, and warn that anndata \>= 0.13 is not fully
  supported yet (PR
  [\#510](https://github.com/scverse/anndataR/issues/510), issue
  [\#499](https://github.com/scverse/anndataR/issues/499)).
- Pin Python `mudata` to `< 0.4` in the `usage_python` vignette and in
  the pkgdown and check workflows, as mudata 0.4 can no longer read the
  legacy example `.h5mu` file (PR
  [\#512](https://github.com/scverse/anndataR/issues/512), PR
  [\#518](https://github.com/scverse/anndataR/issues/518), issue
  [\#511](https://github.com/scverse/anndataR/issues/511)).
- Update the Zarr recarray tests to take into account the `Rarr`
  structured datatype breaking change, so that they pass with both
  Bioconductor release and devel versions of `Rarr` (PR
  [\#462](https://github.com/scverse/anndataR/issues/462)).
- Measure test coverage against the Bioconductor version the branch
  targets instead of always against devel (PR
  [\#523](https://github.com/scverse/anndataR/issues/523)).
- Drop the R-devel setup workaround for the Windows and macOS ARM check
  jobs, which installed R devel against Bioconductor 3.23 packages (PR
  [\#523](https://github.com/scverse/anndataR/issues/523)).

## anndataR 1.2.1

Backported from the development branch (PR
[\#489](https://github.com/scverse/anndataR/issues/489)):

- Fix `create_zarr()` so that Zarr stores can be created at relative
  paths and at paths containing regex metacharacters (PR
  [\#478](https://github.com/scverse/anndataR/issues/478)).
- Fix conditional expression in `AbstractAnnData` matrix validation (PR
  [\#487](https://github.com/scverse/anndataR/issues/487)).
- Require Python `anndata<0.13.0` in tests, workflows and vignettes (PR
  [\#481](https://github.com/scverse/anndataR/issues/481)).
- Update `CITATION` with the published paper (PR
  [\#464](https://github.com/scverse/anndataR/issues/464)).

## anndataR 1.2.0

- Bioconductor 3.23 release

## anndataR 1.1.3

- Prepare for Bioconductor 3.23 release (PR
  [\#449](https://github.com/scverse/anndataR/issues/449)).
- Add initial Zarr support for reading and writing `.zarr` stores (PR
  [\#190](https://github.com/scverse/anndataR/issues/190)).

## anndataR 1.1.2

- Fix broken links (PR
  [\#429](https://github.com/scverse/anndataR/issues/429)).
- Fix the software design vignette (PR
  [\#438](https://github.com/scverse/anndataR/issues/438)).
- Fix GitHub Actions MacOS/Windows setup issue (PR
  [\#447](https://github.com/scverse/anndataR/issues/447)).

## anndataR 1.1.1

- Fix CI (PR [\#418](https://github.com/scverse/anndataR/issues/418)).
- Add continuous benchmarking using bencher (PR
  [\#423](https://github.com/scverse/anndataR/issues/423), PR
  [\#425](https://github.com/scverse/anndataR/issues/425)).
- Handle unnamed `SingleCellExperiment` assays in
  [`as_AnnData()`](https://anndataR.scverse.org/reference/as_AnnData.md)
  by automatically assigning names with a warning (PR
  [\#420](https://github.com/scverse/anndataR/issues/420)).
- Optimise sparse matrix reading performance by avoiding
  [`Matrix::sparseMatrix`](https://rdrr.io/pkg/Matrix/man/sparseMatrix.html)
  and constructing objects manually (PR
  [\#417](https://github.com/scverse/anndataR/issues/417)).
- Allow manually setting chunk size for HDF5 writes (PR
  [\#424](https://github.com/scverse/anndataR/issues/424)).
- Add auto-chunking for HDF5 writes to improve performance (PR
  [\#424](https://github.com/scverse/anndataR/issues/424)).

## anndataR 1.1.0

- Bioconductor 3.23 devel
- Separate reading and writing keys in `HDF5AnnData` (PR
  [\#392](https://github.com/scverse/anndataR/issues/392)).
- Add a check for 0 dimensions when converting to `Seurat` (PR
  [\#393](https://github.com/scverse/anndataR/issues/393)).
- Warn that matrix dim names will not be written to H5AD files (PR
  [\#396](https://github.com/scverse/anndataR/issues/396)).
- Add a warning to `.from_SCE_convert()` (PR
  [\#402](https://github.com/scverse/anndataR/issues/402)).
- Warn when a rotation is provided but not stored in a
  `LinearEmbeddingMatrix` (PR
  [\#407](https://github.com/scverse/anndataR/issues/407)).
- Fix linting issues (PR
  [\#389](https://github.com/scverse/anndataR/issues/389)).
- Add Bioconductor badges (PR
  [\#375](https://github.com/scverse/anndataR/issues/375)).
- Update **{pkgdown}** rendering (PR
  [\#379](https://github.com/scverse/anndataR/issues/379)).
- Force loading the environment in the Python vignette (PR
  [\#394](https://github.com/scverse/anndataR/issues/394)).
- Add issue templates (PR
  [\#395](https://github.com/scverse/anndataR/issues/395)).
- Update GitHub Actions based on those used by **{rhdf5}** (PR
  [\#378](https://github.com/scverse/anndataR/issues/378)).
- Set different cache versions in GitHub Actions (PR
  [\#403](https://github.com/scverse/anndataR/issues/403)).
- Update CI (PR
  [\#416](https://github.com/scverse/anndataR/issues/416)).

## anndataR 1.0.2

- Fix broken links (PR
  [\#430](https://github.com/scverse/anndataR/issues/430)).

## anndataR 1.0.1

- Update author email address (PR
  [\#410](https://github.com/scverse/anndataR/issues/410)).
- Fix linting issues (PR
  [\#412](https://github.com/scverse/anndataR/issues/412)).
- Fix roundtrip test; ensure that `X` is always 2-dimensional (PR
  [\#413](https://github.com/scverse/anndataR/issues/413)).
- Fix HDF5 write test; make sure to only pass CsparseMatrix to Seurat
  (PR [\#413](https://github.com/scverse/anndataR/issues/413)).

## anndataR 1.0.0

- Bioconductor 3.22 release (October 2025)

## anndataR 0.99.6

- Use the correct mapping figure in the `SingleCellExperiment` usage
  vignette (PR [\#372](https://github.com/scverse/anndataR/issues/372))
- Fix accessing layers keys for `ReticulateAnnData` (PR
  [\#372](https://github.com/scverse/anndataR/issues/372))
- Minor updates to the Python usage vignette (PR
  [\#372](https://github.com/scverse/anndataR/issues/372))
- Add the Python vignette to the **{pkgdown}** index (PR
  [\#372](https://github.com/scverse/anndataR/issues/372))

## anndataR 0.99.4

- Address minor issues from Bioconductor checks (PR
  [\#371](https://github.com/scverse/anndataR/issues/371))
  - Combine the `opts_chunks$set()` calls in the Python usage vignette
  - Replace `\donttrun` with `\donttest` in man pages

## anndataR 0.99.3

### New functionality

- Implemented an `AnnDataView` class, which provides a lazy view of an
  `AnnData` object without copying data (PR
  [\#324](https://github.com/scverse/anndataR/issues/324))
- Implemented S3 methods for `AbstractAnnData` objects: `dim`, `nrow`,
  `ncol`, `dimnames`, `rownames`, `colnames`, and `[` (PR
  [\#324](https://github.com/scverse/anndataR/issues/324))
- Add `ReticulateAnnData` class for seamless Python integration via
  **{reticulate}** (PR
  [\#322](https://github.com/scverse/anndataR/issues/322))
- Add `AGENTS.md` with instructions for developers (PR
  [\#367](https://github.com/scverse/anndataR/issues/367)).

### Major changes

- Refactor obs/var_names handling for improved data consistency (PR
  [\#328](https://github.com/scverse/anndataR/issues/328))
  - `InMemoryAnnData` now stores `obs_names` and `var_names` as separate
    private fields instead of relying on rownames of `obs`/`var`
    data.frames
  - `HDF5AnnData` maintains separate obs/var names management to ensure
    consistency between obs/var data.frames and dimnames
  - All matrix data (`X`, `layers`, `obsm`, `varm`, `obsp`, `varp`) is
    now stored internally **without** dimnames for consistency
  - Dimnames are added **on-the-fly** when users access data, ensuring
    proper obs/var name display

### Minor changes

- Refactor setter methods in `HDF5AnnData` and `InMemoryAnnData` to use
  pipe operators for cleaner code (PR
  [\#328](https://github.com/scverse/anndataR/issues/328))
- Add explanatory comments for matrix generation alignment with Python
  **dummy-anndata** (PR
  [\#328](https://github.com/scverse/anndataR/issues/328))
- Add
  [`get_generator_types()`](https://anndataR.scverse.org/reference/generate_dataset.md)
  function return allowed/example types for
  [`generate_dataset()`](https://anndataR.scverse.org/reference/generate_dataset.md)
  (PR [\#354](https://github.com/scverse/anndataR/issues/354))
- Add checks for type arguments to
  [`generate_dataset()`](https://anndataR.scverse.org/reference/generate_dataset.md)
  (PR [\#354](https://github.com/scverse/anndataR/issues/354))
- Generalise the layers created by
  [`generate_dataset()`](https://anndataR.scverse.org/reference/generate_dataset.md)
  when `format = "Seurat"` (PR
  [\#354](https://github.com/scverse/anndataR/issues/354))

### Bug fixes

- Add compression parameter to additional write operations in
  `HDF5AnnData` for consistency (PR
  [\#328](https://github.com/scverse/anndataR/issues/328))
- Directly use `obs_names` and `var_names` properties instead of
  corresponding indirect S3 methods `rownames` and `colnames` (PR
  [\#328](https://github.com/scverse/anndataR/issues/328))
- Fix error message variable name in `.validate_aligned_array()` method
  (expected_colnames → expected_rownames) (PR
  [\#328](https://github.com/scverse/anndataR/issues/328))
- Fix Seurat conversion for PCA loadings with variable feature subsets
  (PR [\#328](https://github.com/scverse/anndataR/issues/328))
  - Seurat PCA loadings only contain variable features, not all genes
  - Now properly expands loadings matrix to include all genes with zeros
    for non-variable features
  - Adds warning when rownames don’t match var_names during conversion
- Avoid writing character datasets to H5AD files with LZF compression as
  it causes R to crash (PR
  [\#356](https://github.com/scverse/anndataR/issues/356))
- Handle slots that may have incomplete dimensions when converting from
  `Seurat`. These are now skipped with a warning instead of indirectly
  raising an error. (PR
  [\#369](https://github.com/scverse/anndataR/issues/369))

### Documentation

- `citation("anndataR")` now returns details of the **{anndataR}**
  preprint (PR [\#351](https://github.com/scverse/anndataR/issues/351))
- Update vignettes to clarify and expand text and improve formatting (PR
  [\#360](https://github.com/scverse/anndataR/issues/360))

## anndataR 0.99.2

- Add `@return` to R6 object man pages to address **{BiocCheck}**
  warning (PR [\#319](https://github.com/scverse/anndataR/issues/319))

## anndataR 0.99.1

- Resubmit because of failing Bioc checks (PR
  [\#318](https://github.com/scverse/anndataR/issues/318))

## anndataR 0.99.0

- Bump required R version to 4.5 in preparation for Bioconductor
  submission (PR
  [\#309](https://github.com/scverse/anndataR/issues/309))
- Remove deprecated functions and arguments (PR
  [\#311](https://github.com/scverse/anndataR/issues/311), PR
  [\#313](https://github.com/scverse/anndataR/issues/313))
- Minor clean-ups and improvements (PR
  [\#313](https://github.com/scverse/anndataR/issues/313)).
- Add more tests to increase coverage (PR
  [\#315](https://github.com/scverse/anndataR/issues/315))

## anndataR 0.2.0

### Breaking changes

- Switch the HDF5 back end to use the **{rhdf5}** package instead of
  **{hdf5r}** (PR
  [\#283](https://github.com/scverse/anndataR/issues/283), Fixes
  [\#272](https://github.com/scverse/anndataR/issues/272),
  [\#175](https://github.com/scverse/anndataR/issues/175),
  [\#299](https://github.com/scverse/anndataR/issues/299))
  - This addresses various issues related to H5AD files and allows
    better integration with Bioconductor. Most of the previous known
    issues have now been resolved.
  - It also greatly improves compatibility with H5AD files written by
    Python **anndata**
  - **NOTE:** Make sure to install **{rhdf5}** instead of **{hdf5r}** to
    be able to read and write H5AD files!

### Major changes

- Updates for compatibility with Python **anndata** \>= 0.12.0 (PR
  [\#305](https://github.com/scverse/anndataR/issues/305), Fixes
  [\#304](https://github.com/scverse/anndataR/issues/304))
  - Add helpers for reading/writing `NULL` values to/from H5AD files
  - Writing of `NULL` values can be disabled by setting
    `option(anndataR.write_null = FALSE)` to allow the files to be read
    by Python **anndata** \< 0.12.0
- A `counts` or `data` layer is no longer required during `Seurat`
  conversion (PR
  [\#284](https://github.com/scverse/anndataR/issues/284))
  - There will still be a warning if neither of this is present as it
    may affect compatibility with **{Seurat}** functions

### Minor changes

- Use accessor functions/methods instead of direct slot access where
  possible (PR [\#291](https://github.com/scverse/anndataR/issues/291))
- Refactor superfluous for loops (PR
  [\#298](https://github.com/scverse/anndataR/issues/298))
- Change uses of [`sapply()`](https://rdrr.io/r/base/lapply.html) to
  [`vapply()`](https://rdrr.io/r/base/lapply.html) (PR
  [\#294](https://github.com/scverse/anndataR/issues/294))
- Ignore `development_status.Rmd` vignette when building package (PR
  [\#296](https://github.com/scverse/anndataR/issues/296))
- Remove `anndataR.Rproj` file from repository (PR
  [\#292](https://github.com/scverse/anndataR/issues/292))

### Bug fixes

- Fix a bug where string arrays were not transposed correctly when
  writing to H5AD files (PR
  [\#305](https://github.com/scverse/anndataR/issues/305))
- Fix a bug where the dimensions of dense arrays were not properly
  conserved when reading from H5AD (PR
  [\#305](https://github.com/scverse/anndataR/issues/305))

### Documentation

- Simplify and update vignettes (PR
  [\#282](https://github.com/scverse/anndataR/issues/282))
- Add Bioconductor installation instructions in preparation for
  submission (PR
  [\#297](https://github.com/scverse/anndataR/issues/297))

### Testing

- Improvements to round trip testing (PR
  [\#283](https://github.com/scverse/anndataR/issues/283), PR
  [\#293](https://github.com/scverse/anndataR/issues/293), PR
  [\#305](https://github.com/scverse/anndataR/issues/305))
  - Most round trip tests are now enabled and pass successfully
  - Conversion helpers have been added to assist with **{reticulate}**
    tests

## anndataR 0.1.0 (initial release candidate)

Initial release candidate of **{anndataR}** including:

- Native reading and writing of H5AD files
- R implementations of `InMemoryAnnData` and `HDF5AnnData` objects
- Conversion between `AnnData` and `SingleCellExperiment` or `Seurat`
  objects
- Extensive function documentation and vignettes demonstrating usage
- Comprehensive unit testing and identification of known issues
