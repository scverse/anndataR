#' Read an element
#'
#' Read a single element from an H5AD file or Zarr store
#'
#' @param path Path to the H5AD file or Zarr store to read from
#' @param name Path of the element inside the file or store, e.g. `"obs"` or
#'   `"obsm/X_pca"`
#' @param backed Whether to return array and matrix elements as
#'   [DelayedArray::DelayedArray] objects instead of reading them into memory.
#' @param format The format of `path`. One of:
#'
#'   * `"auto"`: Detect the format from `path`. A file that is an HDF5 file is
#'     read as H5AD and a directory with Zarr metadata is read as Zarr.
#'   * `"h5ad"`: Read `path` as an H5AD file
#'   * `"zarr"`: Read `path` as a Zarr store
#' @param ... Not currently used. Unused arguments are an error.
#'
#' @return The element, as the matching R type. An `anndata` group is
#'   returned as a read-only [`HDF5AnnData`] or [`ZarrAnnData`] object.
#'
#' @export
#'
#' @family element readers and writers
#'
#' @examples
#' h5ad_file <- system.file("extdata", "example.h5ad", package = "anndataR")
#'
#' if (requireNamespace("rhdf5", quietly = TRUE)) {
#'   # Read the obs data frame
#'   obs <- read_elem(h5ad_file, "obs")
#'
#'   # Read a single obsm matrix
#'   pca <- read_elem(h5ad_file, "obsm/X_pca")
#' }
read_elem <- function(
  path,
  name,
  backed = FALSE,
  format = c("auto", "h5ad", "zarr"),
  ...
) {
  rlang::check_dots_used()

  check_elem_name(name)
  if (!rlang::is_bool(backed)) {
    cli_abort("{.arg backed} must be {.val {TRUE}} or {.val {FALSE}}")
  }
  if (rlang::is_string(path) && !file.exists(path)) {
    cli_abort("{.path {path}} does not exist")
  }

  format <- detect_elem_format(path, format)

  switch(
    format,
    h5ad = {
      check_requires("Reading H5AD elements", "rhdf5", where = "Bioc")
      check_requires("Reading H5AD elements", "withr", where = "CRAN")
      if (backed) {
        check_requires(
          "Reading backed H5AD elements",
          c("DelayedArray", "HDF5Array"),
          where = "Bioc"
        )
      }
      .read_elem_h5ad(HDF5File$new(path), name, backed = backed, ...)
    },
    zarr = {
      check_requires("Reading Zarr elements", "Rarr", where = "Bioc")
      if (backed) {
        check_requires(
          "Reading backed Zarr elements",
          c("ZarrArray", "DelayedArray"),
          where = "Bioc",
          version = c("1.1.5", NA)
        )
      }
      .read_elem_zarr(path, name, backed = backed, ...)
    }
  )
}

#' Read an element from an H5AD file
#'
#' @param hdf5_file An `HDF5File` object
#' @param name Path of the element inside the file
#' @param backed Whether to return a `DelayedArray` for array/matrix elements
#' @param ... Passed to `read_h5ad_element()`
#' @param call The calling environment, used in error messages
#'
#' @return The element
#'
#' @noRd
.read_elem_h5ad <- function(
  hdf5_file,
  name,
  backed = FALSE,
  ...,
  call = rlang::caller_env()
) {
  name <- hdf5_group_path("/", name)

  # H5Lexists() can't check the root group, which always exists
  if (name != "/" && !hdf5_path_exists(hdf5_file, name)) {
    cli_abort(
      "Element {.val {name}} not found in {.path {hdf5_file$path}}",
      call = call
    )
  }

  encoding <- read_h5ad_encoding(hdf5_file, name)

  if (identical(encoding$type, "anndata")) {
    return(HDF5AnnData$new(
      hdf5_file$path,
      mode = "r",
      backed = backed,
      group = name
    ))
  }

  read_h5ad_element(
    hdf5_file,
    name,
    type = encoding$type,
    version = encoding$version,
    stop_on_error = TRUE,
    backed = backed,
    ...
  )
}

#' Read an element from a Zarr store
#'
#' @param store Path to the Zarr store
#' @param name Path of the element inside the store
#' @param backed Whether to return a `DelayedArray` for array/matrix elements
#' @param ... Passed to `read_zarr_element()`
#' @param call The calling environment, used in error messages
#'
#' @return The element
#'
#' @noRd
.read_elem_zarr <- function(
  store,
  name,
  backed = FALSE,
  ...,
  call = rlang::caller_env()
) {
  name <- gsub("^/+|/+$", "", name)
  if (name == "") {
    name <- "/"
  }

  if (!zarr_path_exists(store, name)) {
    cli_abort("Element {.val {name}} not found in {.path {store}}", call = call)
  }

  encoding <- read_zarr_encoding(store, name)

  if (identical(encoding$type, "anndata")) {
    adata_path <- if (name == "/") store else file.path(store, name)
    return(ZarrAnnData$new(adata_path, mode = "r", backed = backed))
  }

  read_zarr_element(
    store,
    name,
    type = encoding$type,
    version = encoding$version,
    stop_on_error = TRUE,
    backed = backed,
    ...
  )
}

#' Check an element name
#'
#' Check that `name` is a valid element name for `read_elem()`/`write_elem()`
#'
#' @param name The element name to check
#' @param call The calling environment, used in error messages
#'
#' @return `name` (invisibly)
#'
#' @noRd
check_elem_name <- function(name, call = rlang::caller_env()) {
  if (!rlang::is_string(name) || is.na(name)) {
    cli_abort(
      "{.arg name} must be a single string, not {.obj_type_friendly {name}}",
      call = call
    )
  }

  invisible(name)
}

#' Check an element path for unsafe segments
#'
#' Element names and the keys of mappings and data frames become path segments
#' on disk, so a path such as `"uns/results"` is split on `/` and checked before
#' anything is written or deleted. The rules follow Python **anndata**:
#'
#' - Zarr: no segment may be `"."` or `".."`. A store is a directory tree, so a
#'   key like `".."` points outside the element, and the writer deletes its
#'   target before writing (`unlink("store/obs/../..")`).
#' - H5AD: no segment may be `"."`, which HDF5 resolves to the group itself: the
#'   value can't be written, and a data frame column named `"."` makes the whole
#'   data frame unreadable. `".."` is an ordinary link name in HDF5 and is
#'   allowed, as in Python **anndata**.
#'
#' A leading `/` (an absolute path within the file, as `write_elem()` builds for
#' H5AD) is allowed.
#'
#' @param name The element path to check
#' @param format The storage format, `"h5ad"` or `"zarr"`
#' @param call The calling environment, used in error messages
#'
#' @return `name` (invisibly)
#'
#' @noRd
check_element_path <- function(name, format, call = rlang::caller_env()) {
  format <- match.arg(format, c("h5ad", "zarr"))
  forbidden <- if (format == "zarr") c(".", "..") else "."

  segments <- strsplit(name, "/", fixed = TRUE)[[1]]
  if (any(segments %in% forbidden)) {
    hint <- paste(
      "Path segments in",
      if (format == "zarr") "a Zarr store" else "an H5AD file",
      "cannot be {.or {.val {forbidden}}}"
    )
    cli_abort(
      c("{.val {name}} is not a valid element path", "i" = hint),
      class = "anndataR_error_not_writable",
      call = call
    )
  }

  invisible(name)
}
