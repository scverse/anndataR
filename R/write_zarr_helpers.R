#' Write Zarr element
#'
#' Write an element to a Zarr store
#'
#' @param value The value to write
#' @param store A Zarr store instance
#' @param name Name of the element within the Zarr store
#' @param compression The compression to use when writing the element.
#'   One of `"zstd"`, `"gzip"`, `"blosc"`, `"lzma"`, `"bz2"`,
#'   `"zlib"`, `"lz4"`, `"none"`. Defaults to `"zstd"`.
#'   See `help("compressors", package = "Rarr")`.
#' @param zarr_format The format to write the element in, either 2 or 3 for the
#'   Zarr v2 or v3 formats. Always passed explicitly by the caller so that all
#'   elements of a store end up in the same format.
#' @param chunk_size Target chunk size in bytes. When `"auto"` (default), the
#'   chunk size is determined automatically by `zarr_chunk_dim()`. When
#'   `NULL`, each array is written as a single chunk.
#'   When a number, it is used as the target chunk size in bytes.
#' @param stop_on_error Whether to stop on error or generate a warning instead
#' @param force_array Whether to always write length-1 character, numeric and
#'   logical values as arrays instead of scalars (e.g. for data frame columns)
#' @param ... Additional arguments passed to writing functions
#'
#' @noRd
#'
#' @details
#' `write_zarr_element()` should always be used instead of any of the specific
#' writing functions as it contains additional boilerplate to make sure
#' elements are written correctly.
write_zarr_element <- function(
  value,
  store,
  name,
  compression = c(
    "zstd",
    "gzip",
    "blosc",
    "lzma",
    "bz2",
    "zlib",
    "lz4",
    "none"
  ),
  zarr_format,
  chunk_size = "auto",
  stop_on_error = FALSE,
  force_array = FALSE,
  ...
) {
  compression <- match.arg(compression)

  # Reject keys that would escape the element before any path is built or
  # deleted (see the unlink() below): a key like ".." in uns or a data frame
  # column would otherwise remove directories outside the store.
  check_element_path(name, "zarr")

  # Sparse matrices
  write_fun <-
    if (is.null(value)) {
      write_zarr_null
    } else if (inherits(value, "sparseMatrix")) {
      # Sparse matrices
      write_zarr_sparse_array
    } else if (is.factor(value)) {
      # Categoricals
      write_zarr_categorical
    } else if (is.list(value)) {
      # Lists and data frames
      if (is.data.frame(value)) {
        write_zarr_data_frame
      } else {
        write_zarr_mapping
      }
    } else if (is.character(value)) {
      # Character values
      if (anyNA(value) && length(dim(value)) <= 1) {
        write_zarr_nullable_string
      } else if (!force_array && length(value) == 1 && !is.matrix(value)) {
        write_zarr_string_scalar
      } else {
        write_zarr_string_array
      }
    } else if (is.numeric(value) || inherits(value, "denseMatrix")) {
      # Numeric values
      if (!force_array && length(value) == 1 && !is.matrix(value)) {
        write_zarr_numeric_scalar
      } else if (is.integer(value) && anyNA(value) && length(dim(value)) <= 1) {
        write_zarr_nullable_integer
      } else {
        write_zarr_dense_array
      }
    } else if (is.logical(value)) {
      # Logical values
      if (anyNA(value) && length(dim(value)) >= 2) {
        cli_abort(
          c(
            "Writing logical matrices containing {.code NA} to Zarr is not supported",
            "i" = "Convert it to numeric first, e.g. with {.code storage.mode(x) <- \"double\"}",
            "i" = "Attempting to write to {.path {name}} in {.file {store}}"
          ),
          class = "anndataR_error_not_writable"
        )
      } else if (anyNA(value)) {
        write_zarr_nullable_boolean
      } else if (!force_array && length(value) == 1) {
        # Single Booleans should be written as numeric scalars
        write_zarr_numeric_scalar
      } else {
        write_zarr_dense_array
      }
    } else {
      # Fail if unknown
      cli_abort(c(
        "Writing {.cls {class(value)}} objects to Zarr is not supported",
        "i" = "Attempting to write to {.path {name}} in {.file {store}}"
      ))
    }

  # Delete the path if it already exists
  if (zarr_path_exists(store, name)) {
    unlink(file.path(store, name), recursive = TRUE)
  }

  tryCatch(
    {
      write_fun(
        value = value,
        store = store,
        name = name,
        compression = compression,
        zarr_format = zarr_format,
        chunk_size = chunk_size,
        ...
      )
    },
    error = function(e) {
      # values that can't be written always stop, also when nested
      if (inherits(e, "anndataR_error_not_writable")) {
        stop(e)
      }
      msg <- "Could not write element {.field {name}} of type {.cls {class(value)}}"
      if (stop_on_error) {
        cli_abort(msg, parent = e)
      } else {
        cli_warn(msg, parent = e)
        NULL
      }
    }
  )
}

#' Write Zarr encoding
#'
#' Write Zarr encoding attributes to an element in a Zarr store
#'
#' @inheritParams write_zarr_element
#' @param encoding The encoding type to set
#' @param version The encoding version to set
#'
#' @noRd
write_zarr_encoding <- function(store, name, encoding, version, zarr_format) {
  Rarr::write_zarr_attributes(
    file.path(store, name),
    new.zattrs = list(`encoding-type` = encoding, `encoding-version` = version),
    zarr_version = zarr_format
  )
}

#' Write Zarr null
#'
#' Write a null dataset to an Zarr file
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#'
#' @noRd
write_zarr_null <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.1.0",
  ...
) {
  if (isFALSE(getOption("anndataR.write_null", "TRUE"))) {
    return(invisible(NULL))
  }
  # if dims is zero, fix chunk dim to 1, but raises warnings
  # https://github.com/Huber-group-EMBL/Rarr/issues/89
  suppressWarnings({
    Rarr::create_empty_zarr_array(
      file.path(store, name),
      dim = 0,
      chunk_dim = 1,
      data_type = "logical",
      zarr_version = zarr_format
    )
  })

  write_zarr_encoding(store, name, "null", version, zarr_format)
}

#' Write Zarr dense array
#'
#' Write a dense array to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#' @param element_bytes Passed to `zarr_chunk_dim()`
#'
#' @noRd
write_zarr_dense_array <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.2.0",
  element_bytes = NULL
) {
  version <- match.arg(version)

  # matrices of type 'dgeMatrix' can simply be converted to a matrix
  if (inherits(value, "denseMatrix")) {
    value <- as.matrix(value)
  }

  if (is.integer(value) && length(dim(value)) >= 2 && anyNA(value)) {
    # an integer array can't hold NA, but a double array can
    storage.mode(value) <- "double"
  }

  zarr_write_compressed(
    store,
    name,
    value,
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size,
    element_bytes = element_bytes,
    data_type = if (is.integer(value)) "int64"
  )

  # Write attributes
  write_zarr_encoding(store, name, "array", version, zarr_format)
}

#' Write Zarr sparse array
#'
#' Write a sparse array to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#'
#' @noRd
write_zarr_sparse_array <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.1.0"
) {
  version <- match.arg(version)

  # check types
  stopifnot(inherits(value, "sparseMatrix"))

  if (inherits(value, "RsparseMatrix")) {
    type <- "csr_matrix"
    indices_attr <- "j"
  } else if (inherits(value, "CsparseMatrix")) {
    type <- "csc_matrix"
    indices_attr <- "i"
  } else {
    cli_abort(c(
      "Unsupported matrix format in {.path {name}}",
      "i" = "Supported matrices inherit from {.cls RsparseMatrix} or {.cls CsparseMatrix}"
    ))
  }

  # Write sparse matrix
  Rarr::write_zarr_group(store, name, zarr_version = zarr_format)
  zarr_write_compressed(
    store,
    paste0(name, "/indices"),
    attr(value, indices_attr),
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size
  )
  zarr_write_compressed(
    store,
    paste0(name, "/indptr"),
    value@p,
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size
  )
  zarr_write_compressed(
    store,
    paste0(name, "/data"),
    value@x,
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size
  )

  # Add encoding
  write_zarr_encoding(store, name, type, version, zarr_format)

  # Write shape attribute
  Rarr::write_zarr_attributes(
    file.path(store, name),
    list(shape = dim(value)),
    zarr_version = zarr_format
  )
}

#' Write Zarr nullable boolean
#'
#' Write a nullable boolean to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#'
#' @noRd
write_zarr_nullable_boolean <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.1.0"
) {
  # write mask and values
  Rarr::write_zarr_group(store, name, zarr_version = zarr_format)
  value_no_na <- value
  value_no_na[is.na(value_no_na)] <- FALSE

  zarr_write_compressed(
    store,
    paste0(name, "/values"),
    value_no_na,
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size
  )
  zarr_write_compressed(
    store,
    paste0(name, "/mask"),
    is.na(value),
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size
  )

  # Write attributes
  write_zarr_encoding(store, name, "nullable-boolean", version, zarr_format)
}

#' Write Zarr nullable integer
#'
#' Write a nullable integer to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#'
#' @noRd
write_zarr_nullable_integer <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.1.0"
) {
  # write mask and values
  Rarr::write_zarr_group(store, name, zarr_version = zarr_format)
  value_no_na <- value
  value_no_na[is.na(value_no_na)] <- -1L

  zarr_write_compressed(
    store,
    paste0(name, "/values"),
    value_no_na,
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size,
    data_type = "int64"
  )
  zarr_write_compressed(
    store,
    paste0(name, "/mask"),
    is.na(value),
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size
  )

  # Write attributes
  write_zarr_encoding(store, name, "nullable-integer", version, zarr_format)
}

#' Write Zarr nullable string
#'
#' Write a nullable string to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#'
#' @noRd
write_zarr_nullable_string <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.1.0"
) {
  # write mask and values
  Rarr::write_zarr_group(store, name, zarr_version = zarr_format)
  value_no_na <- value
  value_no_na[is.na(value_no_na)] <- ""

  write_zarr_string_array(
    value_no_na,
    store,
    paste0(name, "/values"),
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size
  )
  zarr_write_compressed(
    store,
    paste0(name, "/mask"),
    is.na(value),
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size
  )

  # Write attributes
  write_zarr_encoding(
    store,
    name,
    "nullable-string-array",
    version,
    zarr_format
  )

  Rarr::write_zarr_attributes(
    file.path(store, name),
    new.zattrs = list(`na-value` = "NA"),
    zarr_version = zarr_format
  )
}

#' Write Zarr string array
#'
#' Write a string array to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#'
#' @noRd
write_zarr_string_array <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.2.0"
) {
  # replace NA to "NA" (as in rhdf5:::.h5postProcessDataset)
  # to read as "NA" -> NA later after Rarr:read_zarr_array
  value[is.na(value)] <- "NA"

  # As of Rarr 2.1.56, writing character arrays as VLen-UTF8 is the default as
  # long as there are no NA values in the array.
  # And NA values have been removed just above.
  zarr_write_compressed(
    store,
    name,
    value,
    compression,
    zarr_format,
    chunk_size = chunk_size
  )

  write_zarr_encoding(store, name, "string-array", version, zarr_format)
}

#' Write Zarr categorical
#'
#' Write a categorical to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#'
#' @noRd
write_zarr_categorical <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.2.0"
) {
  Rarr::write_zarr_group(store, name, zarr_version = zarr_format)

  categories <- levels(value)

  # Use zero-indexed values
  codes <- as.integer(value) - 1L

  # Set missing values to -1
  codes[is.na(codes)] <- -1L

  # write values to file
  write_zarr_string_array(
    categories,
    store,
    paste0(name, "/categories"),
    compression,
    zarr_format = zarr_format,
    chunk_size = chunk_size
  )
  write_zarr_dense_array(
    codes,
    store,
    paste0(name, "/codes"),
    compression,
    zarr_format,
    chunk_size = chunk_size,
    # chunked as Python anndata chunks codes, which pandas stores in the
    # smallest signed integer type that holds them
    element_bytes = if (length(categories) < 127L) {
      1L
    } else if (length(categories) < 32767L) {
      2L
    } else {
      4L
    }
  )

  # Write encoding
  write_zarr_encoding(
    store = store,
    name = name,
    encoding = "categorical",
    version = version,
    zarr_format = zarr_format
  )

  # Write ordered attribute
  Rarr::write_zarr_attributes(
    file.path(store, name),
    new.zattrs = list("ordered" = is.ordered(value)),
    zarr_version = zarr_format
  )
}

#' Write Zarr string scalar
#'
#' Write a string scalar to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#'
#' @noRd
write_zarr_string_scalar <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.2.0"
) {
  # Write scalar
  write_zarr_scalar(store, name, value, compression, zarr_format)

  # Write attributes
  write_zarr_encoding(store, name, "string", version, zarr_format)
}

#' Write Zarr numeric scalar
#'
#' Write a numeric scalar to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#'
#' @noRd
write_zarr_numeric_scalar <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.2.0"
) {
  # Write scalar
  write_zarr_scalar(store, name, value, compression, zarr_format)

  # Write attributes
  write_zarr_encoding(store, name, "numeric-scalar", version, zarr_format)
}

#' Write Zarr mapping
#'
#' Write a mapping to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#' @param index The index to use for `data.frame` elements of the mapping. Used
#' for aligned mappings (`obsm`/`varm`), where the index of a `data.frame` must
#' be the `obs_names`/`var_names` of the parent object. Ignored by elements
#' that are not `data.frame`s. If `NULL` then each `data.frame` provides its
#' own index, see `write_zarr_data_frame()`.
#'
#' @noRd
write_zarr_mapping <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  index = NULL,
  version = "0.1.0"
) {
  Rarr::write_zarr_group(store, name, zarr_version = zarr_format)

  # Write mapping elements
  for (key in names(value)) {
    element <- value[[key]]
    element_name <- paste0(name, "/", key)

    if (!is.null(index) && is.data.frame(element)) {
      write_zarr_element(
        element,
        store,
        element_name,
        compression,
        zarr_format = zarr_format,
        chunk_size = chunk_size,
        index = index
      )
    } else {
      write_zarr_element(
        element,
        store,
        element_name,
        compression,
        zarr_format = zarr_format,
        chunk_size = chunk_size
      )
    }
  }

  write_zarr_encoding(store, name, "dict", version, zarr_format)
}

#' Write Zarr data frame
#'
#' Write a data frame to a Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#' @param index The index to write. Can either be a vector of length equal to
#' the number of rows in `values` or a single character string giving the name
#' of a column in `values`. If `NULL` then `rownames(value)` is used.
#'
#' @noRd
write_zarr_data_frame <- function(
  value,
  store,
  name,
  compression,
  zarr_format,
  chunk_size = "auto",
  index = NULL,
  version = "0.2.0"
) {
  Rarr::write_zarr_group(store, name, zarr_version = zarr_format)
  write_zarr_encoding(store, name, "dataframe", version, zarr_format)

  if (is.null(index)) {
    index_name <- "_index"
    index_value <- rownames(value)
  } else if (length(index) == nrow(value)) {
    index_name <- "_index"
    index_value <- index
  } else if (length(index) == 1 && index %in% colnames(value)) {
    index_name <- index
    index_value <- value[[index_name]]
    value[[index_name]] <- NULL
  } else {
    cli_abort(paste(
      "{.arg index} must be a vector with length {.code nrow(value)} or",
      "a single character vector giving the name of a column in {.arg value}"
    ))
  }
  if (is.null(index_value)) {
    index_value <- seq_len(nrow(value)) - 1L
  }

  # Write data frame columns
  for (col in colnames(value)) {
    write_zarr_element(
      value[[col]],
      store,
      paste0(name, "/", col),
      compression,
      zarr_format,
      chunk_size = chunk_size,
      force_array = TRUE
    )
  }

  # Write index
  write_zarr_element(
    index_value,
    store,
    paste0(name, "/", index_name),
    compression,
    zarr_format,
    chunk_size = chunk_size,
    force_array = TRUE
  )

  # Write additional data frame attributes
  Rarr::write_zarr_attributes(
    zarr_path = file.path(store, name),
    new.zattrs = list("_index" = index_name),
    zarr_version = zarr_format
  )

  # Write additional data frame attributes
  col_order <- colnames(value)
  col_order <- col_order[col_order != index_name]
  # If there are no columns other than the index we set column order to an
  # empty numeric vector
  if (length(col_order) == 0) {
    col_order <- numeric()
  } else {
    col_order <- array(col_order)
  }

  Rarr::write_zarr_attributes(
    zarr_path = file.path(store, name),
    new.zattrs = list(`column-order` = col_order),
    zarr_version = zarr_format
  )
}

#' Write empty Zarr
#'
#' Write a new empty Zarr store
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#' @param obs Data frame with observations
#' @param var Data frame with variables
#'
#' @noRd
write_empty_zarr <- function(
  store,
  obs,
  var,
  compression,
  zarr_format,
  chunk_size = "auto",
  version = "0.1.0"
) {
  write_zarr_encoding(store, "/", "anndata", "0.1.0", zarr_format)

  write_zarr_element(
    obs[, integer(0)],
    store,
    "obs",
    compression,
    zarr_format,
    chunk_size = chunk_size
  )
  write_zarr_element(
    var[, integer(0)],
    store,
    "var",
    compression,
    zarr_format,
    chunk_size = chunk_size
  )

  Rarr::write_zarr_group(store, "layers", zarr_version = zarr_format)
  write_zarr_encoding(store, "/layers", "dict", "0.1.0", zarr_format)

  Rarr::write_zarr_group(store, "obsm", zarr_version = zarr_format)
  write_zarr_encoding(store, "/obsm", "dict", "0.1.0", zarr_format)

  Rarr::write_zarr_group(store, "obsp", zarr_version = zarr_format)
  write_zarr_encoding(store, "/obsp", "dict", "0.1.0", zarr_format)

  Rarr::write_zarr_group(store, "uns", zarr_version = zarr_format)
  write_zarr_encoding(store, "/uns", "dict", "0.1.0", zarr_format)

  Rarr::write_zarr_group(store, "varm", zarr_version = zarr_format)
  write_zarr_encoding(store, "/varm", "dict", "0.1.0", zarr_format)

  Rarr::write_zarr_group(store, "varp", zarr_version = zarr_format)
  write_zarr_encoding(store, "/varp", "dict", "0.1.0", zarr_format)
}

#' Zarr write compressed
#'
#' Write Zarr dataset with chosen compression (can be none)
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#' @param data_type Data type to write, see [Rarr::write_zarr_array()]. By
#'   default integers are written as int32, as rhdf5 does, and other values in
#'   the type Rarr chooses for their storage mode.
#'
#' @noRd
#'
#' @param element_bytes Passed to `zarr_chunk_dim()`
#'
#' @return  Returns (invisibly) `TRUE` if the array is successfully written.
zarr_write_compressed <- function(
  store,
  name,
  value,
  compression = c(
    "zstd",
    "gzip",
    "blosc",
    "lzma",
    "bz2",
    "zlib",
    "lz4",
    "none"
  ),
  zarr_format,
  chunk_size = "auto",
  element_bytes = NULL,
  data_type = NULL
) {
  dims <- dim(value) %||% length(value)
  data <- array(data = value, dim = dims)

  # Without a data type, Rarr writes integers in the narrowest type that holds
  # the values, e.g. uint8, and Python computes in the type it reads
  if (is.null(data_type)) {
    data_type <- if (is.integer(data)) "int32" else storage.mode(data)
  }

  # Rarr requires strictly positive chunk dimensions
  Rarr::write_zarr_array(
    data,
    zarr_array_path = file.path(store, name),
    chunk_dim = zarr_chunk_dim(
      dims,
      storage.mode(data),
      chunk_size,
      # the size of the type written, e.g. 8 bytes for integers written as int64
      element_bytes = element_bytes %||%
        switch(data_type, int64 = 8L, int32 = 4L)
    ),
    data_type = data_type,
    compressor = .get_compressor(compression),
    zarr_version = zarr_format
  )
}

#' Write Zarr scalar
#'
#' Write a scalar to a Zarr store as a 0-dimensional array, with shape `[]`,
#' as Python **anndata** does.
#'
#' @inheritParams write_zarr_element
#'
#' @noRd
write_zarr_scalar <- function(store, name, value, compression, zarr_format) {
  # TODO: Rarr::write_zarr_array() can't write a 0-dimensional array, so create
  # it empty and fill it. Switch to Rarr's own scalar writer once there is one
  # (https://github.com/Huber-group-EMBL/Rarr/issues/293).
  Rarr::create_empty_zarr_array(
    zarr_array_path = file.path(store, name),
    dim = integer(0L),
    chunk_dim = integer(0L),
    data_type = if (is.integer(value)) "int64" else storage.mode(value),
    compressor = .get_compressor(compression),
    zarr_version = zarr_format
  )
  Rarr::update_zarr_array(
    zarr_array_path = file.path(store, name),
    x = value,
    index = list(1L)
  )
}

#' Get Zarr compressor
#'
#' Convert a compression name to the corresponding Rarr compressor object.
#'
#' @inheritParams write_zarr_element
#' @inheritParams write_zarr_encoding version
#'
#' @noRd
#'
#' @return A Rarr compressor object, or `NULL` for no compression.
.get_compressor <- function(compression) {
  switch(
    compression,
    "zstd" = Rarr::use_zstd(),
    "gzip" = Rarr::use_gzip(),
    "blosc" = Rarr::use_blosc(),
    "lzma" = Rarr::use_lzma(),
    "bz2" = Rarr::use_bz2(),
    "zlib" = Rarr::use_zlib(),
    "lz4" = Rarr::use_lz4(),
    "none" = NULL
  )
}

#' Compute chunk dimensions for a Zarr array
#'
#' Zarr arrays are chunked with the algorithm used for HDF5 datasets,
#' `hdf5_auto_chunk()`, with the size constants and element sizes of Python's
#' zarr (`zarr.core.chunk_grids._guess_chunks()`), so that a large array is not
#' a single chunk and chunk shapes match those of Python **anndata**.
#'
#' @param dims Integer vector of array dimensions
#' @param storage_mode Storage mode of the data ("double", "integer", etc.)
#' @param element_bytes The size of one element in bytes. When `NULL`
#'   (default), the size Python anndata writes for `storage_mode`.
#' @inheritParams write_zarr_element
#'
#' @return Integer vector of chunk dimensions
#'
#' @noRd
zarr_chunk_dim <- function(
  dims,
  storage_mode,
  chunk_size = "auto",
  element_bytes = NULL
) {
  # - "auto"   -> zarr's auto-chunking
  # - NULL     -> a single chunk
  # - <number> -> use provided byte size as target
  if (length(dims) == 0) {
    return(dims)
  }
  # empty dimensions get a chunk size of 1, as Zarr requires chunks of at least
  # one element
  if (any(dims == 0) || is.null(chunk_size)) {
    return(ifelse(dims == 0, 1L, dims))
  }
  target_size <- if (identical(chunk_size, "auto")) NULL else chunk_size
  hdf5_auto_chunk(
    dims,
    storage_mode,
    target_size = target_size,
    # element sizes as Python anndata writes them (bool, int32, float64), with
    # variable-length strings counted as one byte, as zarr counts them
    element_bytes = element_bytes %||%
      switch(
        storage_mode,
        logical = 1L,
        character = 1L,
        integer = 4L,
        8L
      ),
    # zarr constants
    chunk_base = 256L * 1024L, # 256 KB - multiplier for target calculation
    chunk_min = 128L * 1024L, # 128 KB - soft lower limit
    chunk_max = 64L * 1024L * 1024L # 64 MB - hard upper limit
  )
}
