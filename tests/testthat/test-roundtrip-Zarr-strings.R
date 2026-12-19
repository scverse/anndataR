skip_if_not_installed("Rarr", minimum_version = "2.1.59")

for (zarr_format in c(2L, 3L)) {
  test_that(
    paste("Zarr", zarr_format, "distinguishes literal and missing strings"),
    {
      store <- withr::local_tempdir()
      strings <- c("NA", "", "reviewed")
      nullable <- c("NA", NA_character_, "")
      legacy_matrix <- matrix(c(NA_character_, "reviewed"), nrow = 1)
      Rarr::write_zarr_group(store, "", zarr_version = zarr_format)

      write_zarr_element(strings, store, "literal", zarr_format = zarr_format)
      write_zarr_element(nullable, store, "nullable", zarr_format = zarr_format)
      write_zarr_element(
        legacy_matrix,
        store,
        "legacy_matrix",
        zarr_format = zarr_format
      )

      expect_identical(as.vector(read_elem(store, "literal")), strings)
      expect_identical(read_elem(store, "nullable"), nullable)
      expect_identical(read_elem(store, "legacy_matrix"), legacy_matrix)
    }
  )

  test_that(
    paste(
      "Zarr",
      zarr_format,
      "preserves literal NA written by Python anndata"
    ),
    {
      skip_if_no_anndata_py()
      skip_if_no_zarr()
      ad <- reticulate::import("anndata", convert = FALSE)
      np <- reticulate::import("numpy", convert = FALSE)
      zarr <- reticulate::import("zarr", convert = FALSE)
      store <- withr::local_tempdir()
      strings <- c("NA", "", "reviewed")

      group <- zarr$open_group(store, mode = "w", zarr_format = zarr_format)
      ad$io$write_elem(
        group,
        "literal",
        np$array(as.list(strings), dtype = "object")
      )

      expect_identical(as.vector(read_elem(store, "literal")), strings)
    }
  )
}
