skip_if_not_installed("rhdf5")
skip_if_not_installed("HDF5Array")

requireNamespace("vctrs")

file <- tempfile(pattern = "hdf5_write_", fileext = ".h5ad")
if (file.exists(file)) {
  file.remove(file)
}

rhdf5::h5createFile(file)
hdf5_file <- HDF5File$new(file)

test_that("Writing H5AD dense arrays works", {
  value <- matrix(rnorm(20), nrow = 5, ncol = 4)

  expect_silent(
    write_h5ad_element(value, hdf5_file, "dense_array", compression = "none")
  )

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/dense_array"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "dense_array",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "array")
})

test_that("Writing H5AD dense 3D arrays works", {
  value <- array(rnorm(60), dim = c(5, 4, 3))

  expect_silent(
    write_h5ad_element(
      value,
      hdf5_file,
      "dense_3d_array",
      compression = "none"
    )
  )

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/dense_3d_array"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "dense_3d_array",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "array")
})

test_that("Writing H5AD sparse arrays works", {
  array <- matrix(rnorm(20), nrow = 5, ncol = 4)

  csc_array <- as(array, "CsparseMatrix")
  expect_silent(
    write_h5ad_element(csc_array, hdf5_file, "csc_array", compression = "none")
  )

  hdf5_file$open()
  expect_true(hdf5_path_exists(hdf5_file, "/csc_array"))
  expect_true(hdf5_path_exists(hdf5_file, "/csc_array/data"))
  expect_true(hdf5_path_exists(hdf5_file, "/csc_array/indices"))
  expect_true(hdf5_path_exists(hdf5_file, "/csc_array/indptr"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "csc_array",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "csc_matrix")
  hdf5_file$close()

  csr_array <- as(array, "RsparseMatrix")
  expect_silent(
    write_h5ad_element(csr_array, hdf5_file, "csr_array", compression = "none")
  )
  hdf5_file$open()
  expect_true(hdf5_path_exists(hdf5_file, "/csr_array"))
  expect_true(hdf5_path_exists(hdf5_file, "/csr_array/data"))
  expect_true(hdf5_path_exists(hdf5_file, "/csr_array/indices"))
  expect_true(hdf5_path_exists(hdf5_file, "/csr_array/indptr"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "csr_array",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "csr_matrix")
  hdf5_file$close()
})

test_that("Writing dgeMatrix", {
  value <- matrix(rnorm(20), nrow = 5, ncol = 4) |>
    as("dMatrix") |>
    as("generalMatrix") |>
    as("unpackedMatrix")

  expect_silent(
    write_h5ad_element(value, hdf5_file, "dgematrix", compression = "none")
  )

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/dgematrix"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "dgematrix",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "array")
})

test_that("Writing a logical matrix preserves its shape and values", {
  value <- matrix(c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE), nrow = 2, ncol = 3)

  expect_silent(
    write_h5ad_element(value, hdf5_file, "logical_matrix", compression = "none")
  )

  hdf5_file$open_and_defer_close()
  raw <- rhdf5::h5read(hdf5_file$handle, "logical_matrix", native = FALSE)
  # Dense arrays are written transposed on disk (see write_h5ad_dense_array())
  expect_equal(dim(raw), rev(dim(value)))

  roundtrip <- read_h5ad_dense_array_base(hdf5_file, "logical_matrix")
  expect_equal(roundtrip, value)
})

test_that("Compressed H5AD boolean arrays round trip with the requested filters", {
  value <- matrix(rep(c(TRUE, TRUE, FALSE), 10), nrow = 5, ncol = 6)

  for (compression in c("gzip", "lzf")) {
    name <- paste0("logical_", compression)
    expect_no_error(
      write_h5ad_element(value, hdf5_file, name, compression = compression)
    )
    expect_identical(read_h5ad_dense_array_base(hdf5_file, name), value)
    hdf5_file$open_and_defer_close()
    dataset <- rhdf5::H5Dopen(hdf5_file$handle, name)
    properties <- rhdf5::H5Dget_create_plist(dataset)
    filter <- rhdf5::H5Pget_filter(properties, 1L)
    rhdf5::H5Pclose(properties)
    rhdf5::H5Dclose(dataset)
    expect_identical(filter[[1L]], switch(compression, gzip = 1L, lzf = 32000L))
  }

  expect_no_error(
    write_h5ad_element(TRUE, hdf5_file, "logical_scalar", compression = "gzip")
  )
  expect_identical(read_h5ad_numeric_scalar(hdf5_file, "logical_scalar"), TRUE)

  expect_no_error(
    write_h5ad_element(logical(), hdf5_file, "logical_empty", compression = "gzip")
  )
  expect_identical(
    read_h5ad_dense_array_base(hdf5_file, "logical_empty"),
    array(logical(), dim = 0L)
  )

  expect_no_error(
    write_h5ad_element(
      value, hdf5_file, "logical_contiguous", compression = "gzip", chunk_size = NULL
    )
  )
  expect_identical(read_h5ad_dense_array_base(hdf5_file, "logical_contiguous"), value)

  nullable <- c(TRUE, NA, FALSE)
  expect_no_error(
    write_h5ad_element(nullable, hdf5_file, "logical_nullable", compression = "gzip")
  )
  expect_identical(read_h5ad_nullable_boolean(hdf5_file, "logical_nullable"), nullable)
})

test_that("Writing H5AD double matrices keeps NA and NaN", {
  value <- matrix(c(1.5, NA, NaN, 4), nrow = 2, ncol = 2)

  expect_no_error(
    write_h5ad_element(
      value,
      hdf5_file,
      "double_matrix_na",
      compression = "none"
    )
  )

  hdf5_file$open_and_defer_close()
  roundtrip <- read_h5ad_dense_array_base(hdf5_file, "double_matrix_na")
  expect_identical(roundtrip, value)
})

test_that("Writing H5AD integer matrices with NA works", {
  value <- matrix(c(1L, NA, 3:6), nrow = 3, ncol = 2)

  expect_no_error(
    write_h5ad_element(
      value,
      hdf5_file,
      "integer_matrix_na",
      compression = "none"
    )
  )

  hdf5_file$open_and_defer_close()
  roundtrip <- read_h5ad_dense_array_base(hdf5_file, "integer_matrix_na")
  expect_identical(roundtrip, matrix(c(1, NA, 3:6), nrow = 3, ncol = 2))
})

test_that("Writing H5AD logical matrices with NA fails", {
  value <- matrix(c(TRUE, NA, FALSE, TRUE), nrow = 2, ncol = 2)

  expect_error(
    write_h5ad_element(value, hdf5_file, "logical_matrix_na"),
    class = "anndataR_error_not_writable"
  )

  hdf5_file$open_and_defer_close()
  expect_false(hdf5_path_exists(hdf5_file, "/logical_matrix_na"))
})

test_that("Writing H5AD nullable booleans works", {
  nullable <- c(TRUE, TRUE, FALSE, FALSE, FALSE)
  nullable[5] <- NA

  expect_silent(write_h5ad_element(nullable, hdf5_file, "nullable_bool"))

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/nullable_bool"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "nullable_bool",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "nullable-boolean")
})

test_that("Writing H5AD nullable integers works", {
  nullable <- as.integer(1:5)
  nullable[5] <- NA

  expect_silent(write_h5ad_element(nullable, hdf5_file, "nullable_int"))

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/nullable_int"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "nullable_int",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "nullable-integer")
})

test_that("Writing H5AD nullable strings works", {
  nullable <- LETTERS[1:5]
  nullable[5] <- NA

  expect_silent(write_h5ad_element(nullable, hdf5_file, "nullable_string"))

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/nullable_string"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "nullable_string",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "nullable-string-array")

  array <- read_h5ad_nullable_string(hdf5_file, "nullable_string")
  expect_equal(array, nullable)
})

test_that("Writing H5AD string arrays works", {
  string <- LETTERS[1:5]

  expect_silent(write_h5ad_element(string, hdf5_file, "string_array"))

  hdf5_file$open()
  expect_true(hdf5_path_exists(hdf5_file, "/string_array"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "string_array",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "string-array")
  hdf5_file$close()

  string2d <- matrix(LETTERS[1:20], nrow = 5, ncol = 4)

  expect_silent(write_h5ad_element(string2d, hdf5_file, "string_array2D"))

  hdf5_file$open()
  expect_true(hdf5_path_exists(hdf5_file, "/string_array2D"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "string_array2D",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "string-array")
})

test_that("Writing H5AD categoricals works", {
  categorical <- factor(LETTERS[1:5])

  expect_no_error(write_h5ad_element(categorical, hdf5_file, "categorical"))

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/categorical"))
  expect_true(hdf5_path_exists(hdf5_file, "/categorical/categories"))
  expect_true(hdf5_path_exists(hdf5_file, "/categorical/codes"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "categorical",
    native = FALSE
  )
  expect_equal(names(attrs), c("encoding-type", "encoding-version", "ordered"))
  expect_equal(attrs[["encoding-type"]], "categorical")
})

test_that("Writing H5AD string scalars works", {
  string <- "A"

  expect_silent(write_h5ad_element(string, hdf5_file, "string_scalar"))

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/string_scalar"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "string_scalar",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "string")
})

test_that("Writing H5AD string scalars with NA works", {
  expect_silent(write_h5ad_element(
    NA_character_,
    hdf5_file,
    "string_scalar_na"
  ))

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/string_scalar_na/mask"))
  expect_true(hdf5_path_exists(hdf5_file, "/string_scalar_na/values"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "string_scalar_na",
    native = FALSE
  )
  expect_equal(attrs[["encoding-type"]], "nullable-string-array")
})

test_that("Writing H5AD numeric scalars works", {
  number <- 1.0

  expect_silent(write_h5ad_element(number, hdf5_file, "numeric_scalar"))

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/numeric_scalar"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "numeric_scalar",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "numeric-scalar")
})

test_that("Writing H5AD mappings works", {
  mapping <- list(
    array = matrix(rnorm(20), nrow = 5, ncol = 4),
    sparse = as(matrix(rnorm(20), nrow = 5, ncol = 4), "CsparseMatrix"),
    string = LETTERS[1:5],
    numeric = rnorm(5),
    scalar = 2
  )

  expect_silent(
    write_h5ad_element(mapping, hdf5_file, "mapping", compression = "none")
  )

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/mapping"))
  expect_true(hdf5_path_exists(hdf5_file, "/mapping/array"))
  expect_true(hdf5_path_exists(hdf5_file, "/mapping/sparse"))
  expect_true(hdf5_path_exists(hdf5_file, "/mapping/sparse/data"))
  expect_true(hdf5_path_exists(hdf5_file, "/mapping/sparse/indices"))
  expect_true(hdf5_path_exists(hdf5_file, "/mapping/sparse/indptr"))
  expect_true(hdf5_path_exists(hdf5_file, "/mapping/string"))
  expect_true(hdf5_path_exists(hdf5_file, "/mapping/numeric"))
  expect_true(hdf5_path_exists(hdf5_file, "/mapping/scalar"))
  attrs <- rhdf5::h5readAttributes(hdf5_file$handle, "mapping", native = FALSE)
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "dict")
})

test_that("Writing H5AD mappings with an index works", {
  index <- paste0("Row", 1:5)
  mapping <- list(
    df = data.frame(Letters = letters[1:5], Numbers = 1:5),
    array = matrix(rnorm(20), nrow = 5, ncol = 4)
  )

  expect_silent(
    write_h5ad_element(
      mapping,
      hdf5_file,
      "indexed_mapping",
      compression = "none",
      index = index
    )
  )

  hdf5_file$open_and_defer_close()
  # The index is used for data frame elements...
  expect_identical(
    as.vector(rhdf5::h5read(hdf5_file$handle, "indexed_mapping/df/_index")),
    index
  )
  # ...and ignored by everything else
  expect_equal(
    dim(rhdf5::h5read(hdf5_file$handle, "indexed_mapping/array")),
    c(4, 5)
  )
})

test_that("Writing H5AD data frames works", {
  df <- data.frame(
    Letters = letters[1:5],
    Numbers = 1:5
  )

  expect_silent(write_h5ad_element(df, hdf5_file, "dataframe"))

  hdf5_file$open_and_defer_close()
  expect_true(hdf5_path_exists(hdf5_file, "/dataframe"))
  expect_true(hdf5_path_exists(hdf5_file, "/dataframe/Letters"))
  expect_true(hdf5_path_exists(hdf5_file, "/dataframe/Numbers"))
  expect_true(hdf5_path_exists(hdf5_file, "/dataframe/_index"))
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "dataframe",
    native = FALSE
  )
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
  expect_equal(attrs[["encoding-type"]], "dataframe")
  expect_true(all(c("_index", "column-order") %in% names(attrs)))
  expect_equal(attrs[["_index"]], "_index")
  expect_identical(as.vector(attrs[["column-order"]]), c("Letters", "Numbers"))
})

test_that("writing H5AD from SingleCellExperiment works", {
  skip_if_not_installed("SingleCellExperiment")

  file <- withr::local_file(tempfile(fileext = ".h5ad"))

  sce <- generate_dataset(format = "SingleCellExperiment")
  write_h5ad(sce, file)
  expect_true(file.exists(file))
})

test_that("writing H5AD from Seurat works", {
  skip_if_not_installed("SeuratObject")

  file <- withr::local_file(tempfile(fileext = ".h5ad"))

  seurat <- generate_dataset(format = "Seurat")
  write_h5ad(seurat, file)
  expect_true(file.exists(file))
})

test_that("writing gzip compressed files works", {
  dummy <- generate_dataset(100, 200, example = TRUE)
  non_random_X <- matrix(5, 100, 200) # nolint

  adata <- AnnData(
    X = non_random_X,
    obs = dummy$obs,
    var = dummy$var
  )

  h5ad_file_none <- tempfile(pattern = "hdf5_write_none_", fileext = ".h5ad")
  h5ad_file_gzip <- tempfile(pattern = "hdf5_write_gzip_", fileext = ".h5ad")

  write_h5ad(adata, h5ad_file_none, compression = "none")
  write_h5ad(adata, h5ad_file_gzip, compression = "gzip")

  expect_true(file.info(h5ad_file_none)$size > file.info(h5ad_file_gzip)$size)
})

test_that("writing lzf compressed files works", {
  dummy <- generate_dataset(100, 200, example = FALSE)
  non_random_X <- matrix(5, 100, 200) # nolint

  adata <- AnnData(
    X = non_random_X,
    obs = dummy$obs,
    var = dummy$var
  )

  h5ad_file_none <- tempfile(pattern = "hdf5_write_none_", fileext = ".h5ad")
  h5ad_file_lzf <- tempfile(pattern = "hdf5_write_lzf_", fileext = ".h5ad")

  write_h5ad(adata, h5ad_file_none, compression = "none")
  write_h5ad(adata, h5ad_file_lzf, compression = "lzf")

  expect_true(file.info(h5ad_file_none)$size > file.info(h5ad_file_lzf)$size)
})

test_that("write_h5ad() gives consistent hashes", {
  dummy <- generate_dataset(100, 200, example = TRUE, format = "AnnData")

  file <- withr::local_file(tempfile(fileext = ".h5ad"))

  write_h5ad(dummy, file, mode = "w")
  hash1 <- rlang::hash_file(file)

  write_h5ad(dummy, file, mode = "w")
  hash2 <- rlang::hash_file(file)

  expect_identical(hash1, hash2)
})

test_that("write_h5ad() warns about not writing matrix dim names", {
  dummy <- generate_dataset(100, 200, example = TRUE, format = "AnnData")
  file <- withr::local_file(tempfile(fileext = ".h5ad"))

  dummy$obsm$test <- dummy$obsm$numeric_dense
  colnames(dummy$obsm$test) <- paste0("Test", seq_len(ncol(dummy$obsm$test)))

  expect_warning(
    write_h5ad(dummy, file, mode = "w"),
    "Matrix column names cannot be written"
  )

  dummy$obsm$test <- dummy$obsm$numeric_csparse
  colnames(dummy$obsm$test) <- paste0("Test", seq_len(ncol(dummy$obsm$test)))

  expect_warning(
    write_h5ad(dummy, file, mode = "w"),
    "Matrix column names cannot be written"
  )

  dummy$obsm$test <- NULL
  dummy$varm$test <- dummy$varm$numeric_dense
  colnames(dummy$varm$test) <- paste0("Test", seq_len(ncol(dummy$varm$test)))

  expect_warning(
    write_h5ad(dummy, file, mode = "w"),
    "Matrix column names cannot be written"
  )

  dummy$varm$test <- dummy$varm$numeric_csparse
  colnames(dummy$varm$test) <- paste0("Test", seq_len(ncol(dummy$varm$test)))

  expect_warning(
    write_h5ad(dummy, file, mode = "w"),
    "Matrix column names cannot be written"
  )

  dummy$varm$test <- NULL
  dummy$uns$test <- dummy$uns$mat_numeric_matrix
  rownames(dummy$uns$test) <- paste0("Test", seq_len(nrow(dummy$uns$test)))
  colnames(dummy$uns$test) <- paste0("Test", seq_len(ncol(dummy$uns$test)))

  write_h5ad(dummy, file, mode = "w") |>
    expect_warning("Matrix row names cannot be written") |>
    expect_warning("Matrix column names cannot be written")
})

test_that("write_h5ad() chunk_size = NULL disables chunking", {
  dummy <- generate_dataset(50, 100, format = "AnnData")
  file <- withr::local_file(tempfile(fileext = ".h5ad"))

  expect_no_error(write_h5ad(dummy, file, chunk_size = NULL))
  expect_true(file.exists(file))

  # Data should round-trip correctly with no chunking
  result <- read_h5ad(file)
  expect_equal(result$X, dummy$X)
})

test_that("write_h5ad() chunk_size = 'auto' (default) produces a valid file", {
  dummy <- generate_dataset(50, 100, format = "AnnData")
  file <- withr::local_file(tempfile(fileext = ".h5ad"))

  expect_no_error(write_h5ad(dummy, file, chunk_size = "auto"))
  expect_true(file.exists(file))

  result <- read_h5ad(file)
  expect_equal(result$X, dummy$X)
})

test_that("write_h5ad() chunk_size as a number uses it as target byte size", {
  dummy <- generate_dataset(50, 100, format = "AnnData")
  file <- withr::local_file(tempfile(fileext = ".h5ad"))

  # 64 KB target
  expect_no_error(write_h5ad(dummy, file, chunk_size = 64L * 1024L))
  expect_true(file.exists(file))

  result <- read_h5ad(file)
  expect_equal(result$X, dummy$X)
})

test_that("writing a backed AnnData materializes its DelayedMatrix slots", {
  filename <- system.file("extdata", "example.h5ad", package = "anndataR")
  backed <- HDF5AnnData$new(filename, mode = "r", backed = TRUE)
  withr::defer(backed$close())

  out <- withr::local_file(tempfile(fileext = ".h5ad"))
  expect_no_error(write_h5ad(backed, out))

  roundtrip <- HDF5AnnData$new(out, mode = "r")
  withr::defer(roundtrip$close())
  expect_false(inherits(roundtrip$X, "DelayedArray"))
  expect_equal(as.matrix(roundtrip$X), as.matrix(backed$X))
})

test_that("hdf5_clear_rhdf5_attributes() removes rhdf5 bookkeeping attributes", {
  file <- withr::local_tempfile(fileext = ".h5")
  rhdf5::h5createFile(file)
  hdf5_file <- HDF5File$new(file)

  write_h5ad_element(c(1, 2, 3), hdf5_file, "vector", compression = "none")
  hdf5_write_attribute(hdf5_file, "vector", "rhdf5-NA.OK", TRUE)
  hdf5_write_attribute(hdf5_file, "vector", "as.na", TRUE)

  hdf5_clear_rhdf5_attributes(hdf5_file, "vector")

  hdf5_file$open_and_defer_close()
  attrs <- rhdf5::h5readAttributes(hdf5_file$handle, "vector", native = FALSE)
  expect_false(any(c("rhdf5-NA.OK", "as.na") %in% names(attrs)))
  expect_true(all(c("encoding-type", "encoding-version") %in% names(attrs)))
})

test_that("hdf5_clear_rhdf5_attributes() recurses into groups", {
  file <- withr::local_tempfile(fileext = ".h5")
  rhdf5::h5createFile(file)
  hdf5_file <- HDF5File$new(file)

  csc <- as(matrix(c(1, 0, 0, 2), nrow = 2), "CsparseMatrix")
  write_h5ad_element(csc, hdf5_file, "sparse", compression = "none")
  hdf5_write_attribute(hdf5_file, "sparse/data", "as.na", TRUE)

  hdf5_clear_rhdf5_attributes(hdf5_file, "sparse")

  hdf5_file$open_and_defer_close()
  attrs <- rhdf5::h5readAttributes(
    hdf5_file$handle,
    "sparse/data",
    native = FALSE
  )
  expect_false("as.na" %in% names(attrs))
})

test_that("errors while writing an element keep the original message", {
  local_mocked_bindings(
    write_h5ad_dense_array = function(...) stop("value not in {0,...,n}")
  )
  value <- matrix(rnorm(20), nrow = 5, ncol = 4)
  expect_warning(
    write_h5ad_element(value, hdf5_file, "error_array"),
    "value not in {0,...,n}",
    fixed = TRUE
  )
  expect_error(
    write_h5ad_element(value, hdf5_file, "error_array", stop_on_error = TRUE),
    "value not in {0,...,n}",
    fixed = TRUE
  )
})

test_that("write_h5ad() writes length 1 data frame columns and indices as arrays", {
  file <- withr::local_tempfile(fileext = ".h5ad")
  adata <- AnnData(
    X = matrix(1, 1, 2),
    obs = data.frame(
      ct = "T cell",
      n = 3L,
      x = 1.5,
      flag = TRUE,
      na_int = NA_integer_,
      na_chr = NA_character_,
      row.names = "c1"
    ),
    var = data.frame(row.names = c("g1", "g2"))
  )
  write_h5ad(adata, file, mode = "w")

  encoding <- function(key) {
    read_h5ad_encoding(HDF5File$new(file), key)$type
  }
  expect_equal(encoding("obs/_index"), "string-array")
  expect_equal(encoding("obs/ct"), "string-array")
  expect_equal(encoding("obs/n"), "array")
  expect_equal(encoding("obs/x"), "array")
  expect_equal(encoding("obs/flag"), "array")
  expect_equal(encoding("obs/na_int"), "nullable-integer")
  expect_equal(encoding("obs/na_chr"), "nullable-string-array")

  # A single variable
  adata <- AnnData(
    X = matrix(1, 2, 1),
    obs = data.frame(row.names = c("c1", "c2")),
    var = data.frame(row.names = "g")
  )
  write_h5ad(adata, file, mode = "w")
  expect_equal(encoding("var/_index"), "string-array")

  expect_equal(read_h5ad(file)$var_names, "g")
})

test_that("Python can read H5AD files with length 1 obs or var", {
  skip_if_no_anndata_py()
  ad <- reticulate::import("anndata", convert = FALSE)
  file <- withr::local_tempfile(fileext = ".h5ad")

  adata <- AnnData(
    X = matrix(1, 2, 1),
    obs = data.frame(row.names = c("c1", "c2")),
    var = data.frame(row.names = "g")
  )
  write_h5ad(adata, file, mode = "w")
  py_adata <- ad$read_h5ad(file)
  expect_equal(reticulate::py_to_r(py_adata$n_vars), 1L)

  adata <- AnnData(
    X = matrix(1, 1, 2),
    obs = data.frame(ct = "T cell", n = 3L, row.names = "c1"),
    var = data.frame(row.names = c("g1", "g2"))
  )
  write_h5ad(adata, file, mode = "w")
  py_adata <- ad$read_h5ad(file)
  expect_equal(reticulate::py_to_r(py_adata$n_obs), 1L)
})

test_that("Strings are written as UTF-8", {
  file <- withr::local_tempfile(fileext = ".h5ad")
  adata <- AnnData(
    X = matrix(1, 2, 1),
    obs = data.frame(
      cat = factor(c("café", "b")),
      str = c("é", NA),
      row.names = c("c1é", "c2")
    ),
    var = data.frame(row.names = "g"),
    uns = list(scalar = "naïve", array = c("ü", "x"))
  )
  write_h5ad(adata, file, mode = "w")

  h5 <- HDF5File$new(file)
  h5$open_and_defer_close(readonly = TRUE)
  paths <- c(
    "obs/_index",
    "obs/cat/categories",
    "obs/str/values",
    "uns/scalar",
    "uns/array"
  )
  for (path in paths) {
    dset <- rhdf5::H5Dopen(h5$handle, path)
    cset <- rhdf5::H5Tget_cset(rhdf5::H5Dget_type(dset))
    rhdf5::H5Dclose(dset)
    expect_equal(cset, 1L, label = path)
  }
  h5$close()

  adata_r <- read_h5ad(file, as = "InMemoryAnnData")
  expect_equal(adata_r$obs_names, c("c1é", "c2"))
  expect_equal(as.character(adata_r$obs$cat), c("café", "b"))
  expect_equal(adata_r$obs$str, c("é", NA))
  expect_equal(adata_r$uns$scalar, "naïve")
  expect_equal(as.vector(adata_r$uns$array), c("ü", "x"))
})

test_that("Python can read non-ASCII strings", {
  skip_if_no_anndata_py()

  file <- withr::local_tempfile(fileext = ".h5ad")
  adata <- AnnData(
    X = matrix(1, 2, 2),
    obs = data.frame(
      cat = factor(c("café", "b")),
      str = c("é", NA),
      row.names = c("c1é", "c2")
    ),
    var = data.frame(row.names = c("g1", "g2"))
  )
  write_h5ad(adata, file, mode = "w")

  adata_py <- reticulate::import("anndata", convert = FALSE)$read_h5ad(file)
  obs_names <- reticulate::py_to_r(adata_py$obs_names$tolist())
  expect_equal(obs_names, c("c1é", "c2"))
  cat_values <- reticulate::py_to_r(adata_py$obs[["cat"]]$astype(
    "str"
  )$tolist())
  expect_equal(cat_values, c("café", "b"))
})
