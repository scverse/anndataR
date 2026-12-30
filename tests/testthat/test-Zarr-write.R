skip_if_not_installed("Rarr", minimum_version = "2.3.13")

for (zarr_format in c(2, 3)) {
  # set version
  withr::with_options(
    list("anndataR.zarr_format" = zarr_format),
    {
      test_that("Zarr versioning works", {
        expect_equal(
          getOption("anndataR.zarr_format"),
          zarr_format
        )
      })

      store <- tempfile(fileext = ".zarr")
      if (dir.exists(store)) {
        unlink(store, recursive = TRUE)
      }

      Rarr::write_zarr_group(store, "", zarr_version = zarr_format)
      metafile <- if (zarr_format == 3) "zarr.json" else ".zgroup"

      test_that("Writing Zarr store works", {
        expect_equal(zarr_node_format(store, ""), zarr_format)
      })

      test_that("Writing Zarr store with different version works", {
        store_w_diff <- tempfile(fileext = ".zarr")
        if (dir.exists(store_w_diff)) {
          unlink(store_w_diff, recursive = TRUE)
        }
        zarr_format_diff <- setdiff(c(2, 3), zarr_format)
        Rarr::write_zarr_group(
          store_w_diff,
          "",
          zarr_version = zarr_format_diff
        )
        expect_equal(zarr_node_format(store_w_diff, ""), zarr_format_diff)
      })

      test_that("Writing a Zarr store at a relative path works", {
        withr::with_tempdir({
          ZarrAnnData$new(
            "relative.zarr",
            obs = data.frame(row.names = 1:3),
            var = data.frame(row.names = 1:2),
            mode = "w"
          )
          expect_true(dir.exists("relative.zarr"))
          expect_true(file.exists(file.path("relative.zarr", metafile)))
          expect_equal(zarr_node_format("relative.zarr", ""), zarr_format)
        })
      })

      test_that("Writing a Zarr store with regex characters in the name works", {
        store_regex <- tempfile(pattern = "a+b", fileext = ".zarr")
        ZarrAnnData$new(
          store_regex,
          obs = data.frame(row.names = 1:3),
          var = data.frame(row.names = 1:2),
          mode = "w"
        )
        expect_true(file.exists(file.path(store_regex, metafile)))
        expect_equal(zarr_node_format(store_regex, ""), zarr_format)
        # The store must not be nested inside a directory of the same name
        expect_false(dir.exists(file.path(store_regex, basename(store_regex))))
      })

      test_that("Writing Zarr dense arrays works", {
        array <- matrix(rnorm(20), nrow = 5, ncol = 4)

        expect_silent(write_zarr_element(
          array,
          store,
          "dense_array",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "dense_array"))
        expect_equal(zarr_node_format(store, "dense_array"), zarr_format)
        expect_equal(
          {
            zarr_ov <- Rarr::zarr_overview(
              file.path(store, "dense_array"),
              as_data_frame = TRUE
            )
            zarr_ov$compressor
          },
          "zstd"
        )
        attrs <- Rarr::read_zarr_attributes(file.path(store, "dense_array"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "array")
      })

      test_that("Writing Zarr dense 3D arrays works", {
        value <- array(rnorm(60), dim = c(5, 4, 3))

        expect_silent(
          write_zarr_element(
            value,
            store,
            "dense_3d_array",
            zarr_format = zarr_format
          )
        )
        expect_true(zarr_path_exists(store, "dense_3d_array"))
        expect_equal(zarr_node_format(store, "dense_3d_array"), zarr_format)
        attrs <- Rarr::read_zarr_attributes(file.path(store, "dense_3d_array"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "array")
      })

      test_that("Writing Zarr sparse arrays works", {
        array <- matrix(rnorm(20), nrow = 5, ncol = 4)

        csc_array <- as(array, "CsparseMatrix")
        expect_silent(write_zarr_element(
          csc_array,
          store,
          "csc_array",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "csc_array"))
        expect_equal(zarr_node_format(store, "csc_array"), zarr_format)
        expect_true(zarr_path_exists(store, "csc_array/data"))
        expect_true(zarr_path_exists(store, "csc_array/indices"))
        expect_true(zarr_path_exists(store, "csc_array/indptr"))
        attrs <- Rarr::read_zarr_attributes(file.path(store, "csc_array"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "csc_matrix")

        csr_array <- as(array, "RsparseMatrix")
        expect_silent(write_zarr_element(
          csr_array,
          store,
          "csr_array",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "csr_array"))
        expect_equal(zarr_node_format(store, "csr_array"), zarr_format)
        expect_true(zarr_path_exists(store, "csr_array/data"))
        expect_true(zarr_path_exists(store, "csr_array/indices"))
        expect_true(zarr_path_exists(store, "csr_array/indptr"))
        attrs <- Rarr::read_zarr_attributes(file.path(store, "csr_array"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "csr_matrix")
      })

      test_that("Writing dgeMatrix", {
        value <- matrix(rnorm(20), nrow = 5, ncol = 4) |>
          as("dMatrix") |>
          as("generalMatrix") |>
          as("unpackedMatrix")

        expect_silent(
          write_zarr_element(
            value,
            store,
            "dgematrix",
            zarr_format = zarr_format
          )
        )
        expect_true(zarr_path_exists(store, "dgematrix"))
        expect_equal(zarr_node_format(store, "dgematrix"), zarr_format)
        attrs <- Rarr::read_zarr_attributes(file.path(store, "dgematrix"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "array")
      })

      test_that("Writing Zarr nullable booleans works", {
        nullable <- c(TRUE, TRUE, FALSE, FALSE, FALSE)
        nullable[5] <- NA

        expect_silent(write_zarr_element(
          nullable,
          store,
          "nullable_bool",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "nullable_bool"))
        expect_equal(zarr_node_format(store, "nullable_bool"), zarr_format)
        attrs <- Rarr::read_zarr_attributes(file.path(store, "nullable_bool"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "nullable-boolean")
      })

      test_that("Writing Zarr nullable integers works", {
        nullable <- as.integer(1:5)
        nullable[5] <- NA

        expect_silent(write_zarr_element(
          nullable,
          store,
          "nullable_int",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "nullable_int"))
        expect_equal(zarr_node_format(store, "nullable_int"), zarr_format)
        attrs <- Rarr::read_zarr_attributes(file.path(store, "nullable_int"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "nullable-integer")
      })

      test_that("Writing Zarr integer matrices with NA works", {
        value <- matrix(c(1L, NA, 3:6), nrow = 3, ncol = 2)

        expect_silent(write_zarr_element(
          value,
          store,
          "int_matrix_na",
          zarr_format = zarr_format
        ))
        attrs <- Rarr::read_zarr_attributes(file.path(store, "int_matrix_na"))
        expect_equal(attrs[["encoding-type"]], "array")
        expect_identical(
          read_zarr_element(store, "int_matrix_na"),
          matrix(c(1, NA, 3:6), nrow = 3, ncol = 2)
        )
      })

      test_that("Writing Zarr logical matrices with NA fails", {
        value <- matrix(c(TRUE, NA, FALSE, TRUE), nrow = 2, ncol = 2)

        expect_error(
          write_zarr_element(
            value,
            store,
            "logical_matrix_na",
            zarr_format = zarr_format
          ),
          class = "anndataR_error_not_writable"
        )
        expect_false(zarr_path_exists(store, "logical_matrix_na"))
      })

      test_that("Writing Zarr double matrices keeps NA and NaN", {
        value <- matrix(c(1.5, NA, NaN, 4), nrow = 2, ncol = 2)

        expect_silent(write_zarr_element(
          value,
          store,
          "dbl_matrix_na",
          zarr_format = zarr_format
        ))
        expect_identical(read_zarr_element(store, "dbl_matrix_na"), value)
      })

      test_that("Writing Zarr string arrays works", {
        string <- LETTERS[1:5]

        write_zarr_element(
          string,
          store,
          "string_array",
          zarr_format = zarr_format
        )
        expect_true(zarr_path_exists(store, "string_array"))
        expect_equal(zarr_node_format(store, "string_array"), zarr_format)
        attrs <- Rarr::read_zarr_attributes(file.path(store, "string_array"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "string-array")

        string2d <- matrix(LETTERS[1:20], nrow = 5, ncol = 4)

        expect_silent(write_zarr_element(
          string2d,
          store,
          "string_array2D",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "string_array2D"))
        expect_equal(zarr_node_format(store, "string_array2D"), zarr_format)
        attrs <- Rarr::read_zarr_attributes(file.path(store, "string_array2D"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "string-array")
      })

      test_that("Writing Zarr categoricals works", {
        categorical <- factor(LETTERS[1:5])

        expect_no_error(write_zarr_element(
          categorical,
          store,
          "categorical",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "categorical"))
        expect_equal(zarr_node_format(store, "categorical"), zarr_format)
        expect_true(zarr_path_exists(store, "categorical/categories"))
        expect_true(zarr_path_exists(store, "categorical/codes"))
        attrs <- Rarr::read_zarr_attributes(file.path(store, "categorical"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "categorical")
      })

      test_that("Writing Zarr string scalars works", {
        string <- "A"

        expect_silent(write_zarr_element(
          string,
          store,
          "string_scalar",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "string_scalar"))
        expect_equal(zarr_node_format(store, "string_scalar"), zarr_format)
        attrs <- Rarr::read_zarr_attributes(file.path(store, "string_scalar"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "string")
      })

      test_that("Writing Zarr string scalars with NA works", {
        expect_silent(write_zarr_element(
          NA_character_,
          store,
          "string_scalar_na",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "string_scalar_na/mask"))
        expect_true(zarr_path_exists(store, "string_scalar_na/values"))
        attrs <- Rarr::read_zarr_attributes(
          file.path(store, "string_scalar_na")
        )
        expect_equal(attrs[["encoding-type"]], "nullable-string-array")
      })

      test_that("Writing Zarr numeric scalars works", {
        number <- 1.0

        expect_silent(write_zarr_element(
          number,
          store,
          "numeric_scalar",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "numeric_scalar"))
        expect_equal(zarr_node_format(store, "numeric_scalar"), zarr_format)
        attrs <- Rarr::read_zarr_attributes(file.path(store, "numeric_scalar"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "numeric-scalar")
      })

      test_that("Writing Zarr mappings works", {
        mapping <- list(
          array = matrix(rnorm(20), nrow = 5, ncol = 4),
          sparse = as(matrix(rnorm(20), nrow = 5, ncol = 4), "CsparseMatrix"),
          string = LETTERS[1:5],
          numeric = rnorm(5),
          scalar = 2
        )

        expect_silent(write_zarr_element(
          mapping,
          store,
          "mapping",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "mapping"))
        expect_equal(zarr_node_format(store, "mapping"), zarr_format)
        expect_true(zarr_path_exists(store, "mapping/array"))
        expect_true(zarr_path_exists(store, "mapping/sparse"))
        expect_true(zarr_path_exists(store, "mapping/sparse/data"))
        expect_true(zarr_path_exists(store, "mapping/sparse/indices"))
        expect_true(zarr_path_exists(store, "mapping/sparse/indptr"))
        expect_true(zarr_path_exists(store, "mapping/string"))
        expect_true(zarr_path_exists(store, "mapping/numeric"))
        expect_true(zarr_path_exists(store, "mapping/scalar"))
        attrs <- Rarr::read_zarr_attributes(file.path(store, "mapping"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "dict")
      })

      test_that("Writing Zarr data frames works", {
        df <- data.frame(
          Letters = letters[1:5],
          Numbers = 1:5
        )

        expect_silent(write_zarr_element(
          df,
          store,
          "dataframe",
          zarr_format = zarr_format
        ))
        expect_true(zarr_path_exists(store, "dataframe"))
        expect_equal(zarr_node_format(store, "dataframe"), zarr_format)
        expect_true(zarr_path_exists(store, "dataframe/Letters"))
        expect_true(zarr_path_exists(store, "dataframe/Numbers"))
        expect_true(zarr_path_exists(store, "dataframe/_index"))
        attrs <- Rarr::read_zarr_attributes(file.path(store, "dataframe"))
        expect_true(all(
          c("encoding-type", "encoding-version") %in% names(attrs)
        ))
        expect_equal(attrs[["encoding-type"]], "dataframe")
        expect_true(all(c("_index", "column-order") %in% names(attrs)))
        expect_equal(attrs[["_index"]], "_index")
        expect_identical(
          as.character(attrs[["column-order"]]),
          c("Letters", "Numbers")
        )
      })

      test_that("writing Zarr from SingleCellExperiment works", {
        skip_if_not_installed("SingleCellExperiment")
        store <- tempfile(fileext = ".zarr")
        sce <- generate_dataset(format = "SingleCellExperiment")
        write_zarr(sce, store)
        expect_true(dir.exists(store))
        expect_zarr_store_format(store, zarr_format)
      })

      test_that("writing Zarr from SingleCellExperiment works for manual zarr format", {
        skip_if_not_installed("SingleCellExperiment")
        store <- tempfile(fileext = ".zarr")
        sce <- generate_dataset(format = "SingleCellExperiment")
        zarr_format_manual <- setdiff(c(2, 3), zarr_format)
        write_zarr(sce, store, zarr_format = zarr_format_manual)
        expect_true(dir.exists(store))
        expect_zarr_store_format(store, zarr_format_manual)
        expect_equal(getOption("anndataR.zarr_format"), zarr_format)
      })

      test_that("writing Zarr from Seurat works", {
        skip_if_not_installed("SeuratObject")
        store <- tempfile(fileext = ".zarr")
        seurat <- generate_dataset(format = "Seurat")
        write_zarr(seurat, store)
        expect_true(dir.exists(store))
        expect_zarr_store_format(store, zarr_format)
      })

      test_that("writing Zarr from Seurat works for manual zarr format", {
        skip_if_not_installed("SeuratObject")
        store <- tempfile(fileext = ".zarr")
        seurat <- generate_dataset(format = "Seurat")
        zarr_format_manual <- setdiff(c(2, 3), zarr_format)
        write_zarr(seurat, store, zarr_format = zarr_format_manual)
        expect_true(dir.exists(store))
        expect_zarr_store_format(store, zarr_format_manual)
        expect_equal(getOption("anndataR.zarr_format"), zarr_format)
      })

      # a small AnnData covering the element types that are written as nested
      # groups, as those are where a mixed format store would show up first
      make_adata <- function() {
        AnnData(
          X = matrix(as.double(1:6), nrow = 2, ncol = 3),
          obs = data.frame(
            row.names = c("c1", "c2"),
            categorical = factor(c("a", "b")),
            string = c("x", "y")
          ),
          var = data.frame(row.names = c("g1", "g2", "g3")),
          layers = list(double = matrix(as.double(7:12), nrow = 2, ncol = 3)),
          uns = list(scalar = "a string", nested = list(number = 1))
        )
      }

      test_that("the zarr_format argument overrides the option everywhere", {
        store <- tempfile(fileext = ".zarr")
        zarr_format_manual <- setdiff(c(2, 3), zarr_format)
        write_zarr(make_adata(), store, zarr_format = zarr_format_manual)
        expect_zarr_store_format(store, zarr_format_manual)
        expect_equal(getOption("anndataR.zarr_format"), zarr_format)
      })

      test_that("writing to an existing store keeps the format of that store", {
        store <- tempfile(fileext = ".zarr")
        zarr_format_manual <- setdiff(c(2, 3), zarr_format)
        write_zarr(make_adata(), store, zarr_format = zarr_format_manual)

        # the option says one thing, the store on disk says another
        adata <- suppressWarnings(ZarrAnnData$new(store, mode = "r+"))
        adata$obsm <- list(pca = matrix(as.double(1:4), nrow = 2, ncol = 2))

        expect_zarr_store_format(store, zarr_format_manual)
      })

      test_that("asking for a different format than an existing store errors", {
        store <- tempfile(fileext = ".zarr")
        zarr_format_manual <- setdiff(c(2, 3), zarr_format)
        write_zarr(make_adata(), store, zarr_format = zarr_format_manual)

        expect_error(
          suppressWarnings(
            ZarrAnnData$new(store, mode = "r+", zarr_format = zarr_format)
          ),
          "is in Zarr v"
        )
      })

      test_that("mode 'w' rewrites an existing store in the other format", {
        store <- tempfile(fileext = ".zarr")
        zarr_format_manual <- setdiff(c(2, 3), zarr_format)
        write_zarr(make_adata(), store, zarr_format = zarr_format_manual)

        write_zarr(make_adata(), store, mode = "w", zarr_format = zarr_format)

        expect_zarr_store_format(store, zarr_format)
        expect_no_error(read_zarr(store))
      })

      test_that("an invalid zarr_format errors", {
        for (invalid in list(1, 4, "3", NA, c(2, 3))) {
          expect_error(
            write_zarr(
              make_adata(),
              tempfile(fileext = ".zarr"),
              zarr_format = invalid
            ),
            "must be either"
          )
        }
      })

      dir_size <- function(path) {
        files <- list.files(path, recursive = TRUE, full.names = TRUE)
        sum(file.info(files)$size, na.rm = TRUE)
      }

      test_that("writing compressed files works for Zarr", {
        dummy <- generate_dataset(100, 200)
        non_random_X <- matrix(5, 100, 200) # nolint

        adata <- AnnData(
          X = non_random_X,
          obs = dummy$obs,
          var = dummy$var
        )

        store_none <- tempfile(fileext = ".zarr")
        store_compressed <- tempfile(fileext = ".zarr")

        write_zarr(
          adata,
          store_none,
          compression = "none",
          zarr_format = zarr_format
        )

        comp_list <- c(
          "gzip",
          "blosc",
          "zstd",
          "lzma",
          "bz2",
          "zlib",
          "lz4"
        )
        for (comp in comp_list) {
          write_zarr(
            adata,
            store_compressed,
            compression = comp,
            zarr_format = zarr_format
          )
          # measure before removing the store, otherwise the comparison is
          # always against a size of zero
          expect_gt(dir_size(store_none), dir_size(store_compressed))
          unlink(store_compressed, recursive = TRUE)
        }
      })
    }
  )
}

# integer_matrix_with_nas is left out: written to Zarr, it is not read back
# (an issue of its own, not of chunking)
chunk_test_dataset <- function() {
  without_int_nas <- function(slot) {
    setdiff(get_generator_types(slot = slot), "integer_matrix_with_nas")
  }
  generate_dataset(
    50,
    100,
    layer_types = without_int_nas("layers"),
    obsm_types = without_int_nas("obsm"),
    varm_types = without_int_nas("varm"),
    obsp_types = without_int_nas("obsp"),
    varp_types = without_int_nas("varp"),
    format = "AnnData"
  )
}

test_that("write_zarr() chunk_size = NULL writes each array as one chunk", {
  dummy <- chunk_test_dataset()
  store <- withr::local_tempfile(fileext = ".zarr")

  expect_no_error(write_zarr(dummy, store, chunk_size = NULL))
  chunks <- Rarr::zarr_overview(file.path(store, "X"), as_data_frame = TRUE)
  expect_equal(unlist(chunks$chunk_dim), unlist(chunks$dim))

  result <- read_zarr(store)
  expect_equal(result$X, dummy$X)
})

test_that("write_zarr() chunk_size = 'auto' (default) produces a valid store", {
  dummy <- chunk_test_dataset()
  store <- withr::local_tempfile(fileext = ".zarr")

  expect_no_error(write_zarr(dummy, store, chunk_size = "auto"))

  result <- read_zarr(store)
  expect_equal(result$X, dummy$X)
})

test_that("write_zarr() chunk_size as a number uses it as target byte size", {
  dummy <- chunk_test_dataset()
  store <- withr::local_tempfile(fileext = ".zarr")

  # 1 KB target: X is split into several chunks
  expect_no_error(write_zarr(dummy, store, chunk_size = 1024L))
  chunks <- Rarr::zarr_overview(file.path(store, "X"), as_data_frame = TRUE)
  expect_true(any(unlist(chunks$chunk_dim) < unlist(chunks$dim)))

  result <- read_zarr(store)
  expect_equal(result$X, dummy$X)
})

test_that("write_zarr() chunks obs columns as Python anndata does", {
  n <- 3e5
  adata <- AnnData(
    obs = data.frame(
      row.names = paste0("cell", seq_len(n)),
      type = factor(rep(c("a", "b", "c"), length.out = n)),
      flag = rep(c(TRUE, FALSE), length.out = n),
      count = seq_len(n),
      score = seq_len(n) / 2
    )
  )
  store <- withr::local_tempfile(fileext = ".zarr")
  write_zarr(adata, store)

  # expected values from zarr.core.chunk_grids._guess_chunks() with the item
  # size Python anndata writes: strings 1, int8 codes, bool, int64, float64
  chunk_dim <- function(name) {
    unlist(
      Rarr::zarr_overview(
        file.path(store, name),
        as_data_frame = TRUE
      )$chunk_dim
    )
  }
  expect_equal(chunk_dim("obs/_index"), 150000L)
  expect_equal(chunk_dim("obs/type/codes"), 150000L)
  expect_equal(chunk_dim("obs/flag"), 150000L)
  expect_equal(chunk_dim("obs/count"), 37500L)
  expect_equal(chunk_dim("obs/score"), 37500L)
})

test_that("write_zarr() rejects an invalid chunk_size before touching the store", {
  dummy <- chunk_test_dataset()
  store <- withr::local_tempfile(fileext = ".zarr")
  write_zarr(dummy, store)

  for (bad in list(NA_real_, -1, 0, "big", c(1024, 2048))) {
    expect_error(
      write_zarr(dummy, store, mode = "w", chunk_size = bad),
      "chunk_size"
    )
  }
  # the existing store is left as it was
  expect_equal(read_zarr(store)$X, dummy$X)
})

test_that("write_zarr() and as_ZarrAnnData() keep their positional arguments", {
  dummy <- chunk_test_dataset()
  store <- withr::local_tempfile(fileext = ".zarr")
  write_zarr(dummy, store)

  # object, path, compression, mode
  expect_no_error(write_zarr(dummy, store, "none", "w"))
  expect_equal(read_zarr(store)$X, dummy$X)

  # adata, file, compression, mode, zarr_format
  store_v2 <- withr::local_tempfile(fileext = ".zarr")
  as_ZarrAnnData(dummy, store_v2, "none", "w-", 2L)
  expect_equal(zarr_node_format(store_v2, ""), 2L)
})

test_that("errors while writing a Zarr element keep the original message", {
  store <- withr::local_tempfile(fileext = ".zarr")
  Rarr::write_zarr_group(store, "", zarr_version = 3)

  local_mocked_bindings(
    write_zarr_dense_array = function(...) stop("value not in {0,...,n}")
  )
  value <- matrix(rnorm(20), nrow = 5, ncol = 4)
  expect_warning(
    write_zarr_element(value, store, "error_array"),
    "value not in {0,...,n}",
    fixed = TRUE
  )
  expect_error(
    write_zarr_element(value, store, "error_array", stop_on_error = TRUE),
    "value not in {0,...,n}",
    fixed = TRUE
  )
})

# Integer matrices with NA are written as for H5AD: as double, with NaN for NA
# (#542)
slots <- c("X", "layers", "obsm", "varm", "obsp", "varp")

for (slot in slots) {
  test_that(
    paste0(
      "an integer matrix with NA in ",
      slot,
      " reads back from Zarr as from H5AD"
    ),
    {
      skip_if_not_installed("rhdf5")
      types <- list(
        x_type = if (slot == "X") {
          "integer_matrix_with_nas"
        } else {
          "numeric_matrix"
        },
        layer_types = character(0),
        obs_types = character(0),
        var_types = character(0),
        obsm_types = character(0),
        varm_types = character(0),
        obsp_types = character(0),
        varp_types = character(0),
        uns_types = character(0)
      )
      if (slot != "X") {
        types[[paste0(
          sub("s$", "", slot),
          "_types"
        )]] <- "integer_matrix_with_nas"
      }
      adata <- do.call(
        generate_dataset,
        c(list(n_obs = 10L, n_vars = 20L, format = "AnnData"), types)
      )

      zarr <- withr::local_tempfile(fileext = ".zarr")
      h5ad <- withr::local_tempfile(fileext = ".h5ad")
      write_zarr(adata, zarr)
      write_h5ad(adata, h5ad)

      from_zarr <- read_zarr(zarr)
      from_h5ad <- read_h5ad(h5ad)
      expect_equal(from_zarr[[slot]], from_h5ad[[slot]])
    }
  )
}

# Logical matrices with NA have no AnnData encoding, so writing them errors
# (#545)
for (slot in c("X", "layers", "obsm", "obsp", "uns")) {
  test_that(
    paste0("writing a logical matrix with NA in ", slot, " errors"),
    {
      skip_if_not_installed("rhdf5")
      value <- matrix(c(TRUE, NA, FALSE, TRUE), nrow = 2, ncol = 2)
      args <- list(
        obs = data.frame(row.names = c("c1", "c2")),
        var = data.frame(row.names = c("g1", "g2"))
      )
      args[[slot]] <- if (slot == "X") value else list(flags = value)
      adata <- do.call(AnnData, args)

      expect_error(
        write_h5ad(adata, withr::local_tempfile(fileext = ".h5ad")),
        class = "anndataR_error_not_writable"
      )
      expect_error(
        write_zarr(adata, withr::local_tempfile(fileext = ".zarr")),
        class = "anndataR_error_not_writable"
      )
    }
  )
}

test_that("Python anndata reads an integer matrix with NA written to Zarr", {
  skip_if_no_anndata_py()
  adata <- generate_dataset(
    n_obs = 10L,
    n_vars = 20L,
    x_type = "integer_matrix_with_nas",
    layer_types = character(0),
    obs_types = character(0),
    var_types = character(0),
    obsm_types = character(0),
    varm_types = character(0),
    obsp_types = character(0),
    varp_types = character(0),
    uns_types = character(0),
    format = "AnnData"
  )
  zarr <- withr::local_tempfile(fileext = ".zarr")
  write_zarr(adata, zarr)

  ad <- reticulate::import("anndata", convert = FALSE)
  np <- reticulate::import("numpy", convert = FALSE)
  x <- reticulate::py_to_r(np$asarray(ad$read_zarr(zarr)$X))
  expect_equal(is.na(x), is.na(adata$X), ignore_attr = TRUE)
  expect_equal(x[!is.na(x)], as.double(adata$X[!is.na(adata$X)]))
})

test_that("NA and NaN in double matrices survive a round trip through Python", {
  skip_if_no_anndata_py()
  value <- matrix(c(1.5, NA, NaN, 4), nrow = 2, ncol = 2)
  adata <- AnnData(
    X = value,
    obs = data.frame(row.names = c("a", "b")),
    var = data.frame(row.names = c("x", "y"))
  )
  ad <- reticulate::import("anndata", convert = FALSE)

  zarr <- withr::local_tempfile(fileext = ".zarr")
  zarr_py <- withr::local_tempfile(fileext = ".zarr")
  write_zarr(adata, zarr)
  ad$read_zarr(zarr)$write_zarr(zarr_py)
  expect_identical(unname(read_zarr(zarr_py)$X), value)

  h5ad <- withr::local_tempfile(fileext = ".h5ad")
  h5ad_py <- withr::local_tempfile(fileext = ".h5ad")
  write_h5ad(adata, h5ad)
  ad$read_h5ad(h5ad)$write_h5ad(h5ad_py)
  expect_identical(unname(read_h5ad(h5ad_py)$X), value)
})

for (zarr_format in c(2, 3)) {
  test_that(
    paste0(
      "write_zarr() writes length 1 data frame columns and indices as arrays (v",
      zarr_format,
      ")"
    ),
    {
      store <- withr::local_tempfile(fileext = ".zarr")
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
      write_zarr(adata, store, mode = "w", zarr_format = zarr_format)

      encoding <- function(key) {
        read_zarr_encoding(store, key)$type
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
      write_zarr(adata, store, mode = "w", zarr_format = zarr_format)
      expect_equal(encoding("var/_index"), "string-array")

      expect_equal(read_zarr(store)$var_names, "g")
    }
  )
}

for (zarr_format in c(2, 3)) {
  test_that(
    paste0(
      "Python can read Zarr stores with length 1 var (v",
      zarr_format,
      ")"
    ),
    {
      skip_if_no_anndata_py()
      skip_if_no_zarr()
      ad <- reticulate::import("anndata", convert = FALSE)
      store <- withr::local_tempfile(fileext = ".zarr")

      adata <- AnnData(
        X = matrix(1, 2, 1),
        obs = data.frame(row.names = c("c1", "c2")),
        var = data.frame(row.names = "g")
      )
      write_zarr(adata, store, mode = "w", zarr_format = zarr_format)
      py_adata <- ad$read_zarr(store)
      expect_equal(reticulate::py_to_r(py_adata$n_vars), 1L)
    }
  )
}

# An AnnData without observations, and with empty vectors in uns
generate_empty_arrays_adata <- function() {
  AnnData(
    X = matrix(numeric(0), nrow = 0, ncol = 2),
    obs = data.frame(row.names = character(0)),
    var = data.frame(row.names = c("g1", "g2")),
    uns = list(
      double = numeric(0),
      integer = integer(0),
      logical = logical(0),
      character = character(0)
    )
  )
}

for (zarr_format in c(2, 3)) {
  test_that(
    paste0(
      "write_zarr() writes empty arrays with a chunk size of 1 (v",
      zarr_format,
      ")"
    ),
    {
      store <- withr::local_tempfile(fileext = ".zarr")
      adata <- generate_empty_arrays_adata()
      expect_no_warning(
        write_zarr(adata, store, mode = "w", zarr_format = zarr_format)
      )

      chunk_dim <- function(key) {
        overview <- Rarr::zarr_overview(
          file.path(store, key),
          as_data_frame = TRUE
        )
        overview$chunk_dim[[1]]
      }
      expect_equal(chunk_dim("X"), c(1L, 2L))
      expect_equal(chunk_dim("obs/_index"), 1L)
      for (key in names(adata$uns)) {
        expect_equal(chunk_dim(file.path("uns", key)), 1L)
      }

      from_zarr <- read_zarr(store)
      expect_equal(from_zarr$shape(), c(0L, 2L))
      expect_equal(from_zarr$obs_names, character(0))
      expect_equal(from_zarr$var_names, c("g1", "g2"))
      for (key in names(adata$uns)) {
        expect_equal(as.vector(from_zarr$uns[[key]]), adata$uns[[key]])
      }
    }
  )
}

generate_scalar_adata <- function() {
  AnnData(
    X = matrix(0, nrow = 1, ncol = 2),
    obs = data.frame(row.names = "c1"),
    var = data.frame(row.names = c("g1", "g2")),
    uns = list(
      double = 1.0,
      integer = 1L,
      logical = TRUE,
      character = "hello"
    )
  )
}

for (zarr_format in c(2, 3)) {
  test_that(
    paste0(
      "Python can read Zarr stores with empty arrays (v",
      zarr_format,
      ")"
    ),
    {
      skip_if_no_anndata_py()
      skip_if_no_zarr()
      ad <- reticulate::import("anndata", convert = FALSE)
      store <- withr::local_tempfile(fileext = ".zarr")

      adata <- generate_empty_arrays_adata()
      write_zarr(adata, store, mode = "w", zarr_format = zarr_format)
      py_adata <- ad$read_zarr(store)
      expect_equal(unlist(reticulate::py_to_r(py_adata$shape)), c(0L, 2L))
      py_uns <- reticulate::py_to_r(py_adata$uns)
      expect_setequal(names(py_uns), names(adata$uns))
      expect_equal(unname(lengths(py_uns)), rep(0L, length(adata$uns)))
    }
  )
}

for (zarr_format in c(2, 3)) {
  test_that(
    paste0(
      "scalars are written without dimensions (v",
      zarr_format,
      ")"
    ),
    {
      skip_if_no_anndata_py()
      skip_if_no_zarr()
      ad <- reticulate::import("anndata", convert = FALSE)
      store <- withr::local_tempfile(fileext = ".zarr")

      adata <- generate_scalar_adata()
      write_zarr(adata, store, mode = "w", zarr_format = zarr_format)
      py_adata <- ad$read_zarr(store)
      py_uns <- reticulate::py_to_r(py_adata$uns)
      py_uns <- py_uns[names(adata$uns)]
      expect_identical(py_uns, adata$uns)
    }
  )
}

test_that("zarr_write_compressed() passes on warnings from Rarr", {
  local_mocked_bindings(
    write_zarr_array = function(...) {
      warning("warning from Rarr")
      invisible(TRUE)
    },
    .package = "Rarr"
  )
  store <- withr::local_tempfile(fileext = ".zarr")

  expect_warning(
    zarr_write_compressed(store, "array", 1:3, "none", zarr_format = 3),
    "warning from Rarr"
  )
})

for (zarr_format in c(2, 3)) {
  test_that(
    paste0(
      "integers are written in the types write_h5ad() uses (v",
      zarr_format,
      ")"
    ),
    {
      store <- withr::local_tempfile(fileext = ".zarr")
      counts <- matrix(c(0L, 300L, 2L, 0L, 0L, 70000L), nrow = 3)
      adata <- AnnData(
        X = counts,
        obs = data.frame(
          integer = c(200L, 100L, 3L),
          nullable_integer = c(1L, NA, 3L),
          factor = factor(c("a", "b", NA)),
          row.names = c("c1", "c2", "c3")
        ),
        var = data.frame(row.names = c("g1", "g2")),
        layers = list(sparse = Matrix::Matrix(counts * 1.0, sparse = TRUE)),
        uns = list(integer_vector = c(200L, 100L), integer_scalar = 5L)
      )
      write_zarr(adata, store, zarr_format = zarr_format)

      data_type <- function(key) {
        overview <- Rarr::zarr_overview(
          file.path(store, key),
          as_data_frame = TRUE
        )
        overview$data_type
      }

      # not the narrowest type that holds the values: Python computes in the
      # type it reads, so 200 + 200 in an uint8 array is 144
      for (key in c(
        "X",
        "obs/integer",
        "obs/nullable_integer/values",
        "obs/factor/codes",
        "uns/integer_vector",
        "uns/integer_scalar"
      )) {
        expect_identical(data_type(!!key), "int64")
      }
      for (key in c("layers/sparse/indices", "layers/sparse/indptr")) {
        expect_identical(data_type(!!key), "int32")
      }

      from_zarr <- read_zarr(store)
      expect_identical(unname(from_zarr$X), counts)
      expect_identical(from_zarr$obs$integer, adata$obs$integer)
      expect_identical(
        from_zarr$obs$nullable_integer,
        adata$obs$nullable_integer
      )
      expect_identical(from_zarr$obs$factor, adata$obs$factor)
      expect_identical(
        as.vector(from_zarr$uns$integer_vector),
        adata$uns$integer_vector
      )
      expect_identical(from_zarr$uns$integer_scalar, 5L)
    }
  )
}
