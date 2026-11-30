for (format in c("h5ad", "zarr")) {
  test_that(paste("Converting backed", format, "with the standalone function materializes matrices"), {
    path <- withr::local_tempfile(fileext = paste0(".", format))
    ad <- AnnData(
      X = Matrix::sparseMatrix(i = c(1L, 3L), j = c(1L, 2L), x = c(1, 2), dims = c(3L, 2L)),
      layers = list(dense = matrix(1:6, nrow = 3)),
      obs = data.frame(row.names = paste0("cell", 1:3)),
      var = data.frame(row.names = paste0("gene", 1:2))
    )
    if (format == "h5ad") {
      skip_if_not_installed("rhdf5")
      skip_if_not_installed("HDF5Array")
      ad$write_h5ad(path)
      backed <- read_h5ad(path, as = "HDF5AnnData", backed = TRUE)
      withr::defer(backed$close())
    } else {
      skip_if_not_installed("Rarr", minimum_version = "2.1.59")
      skip_if_not_installed("ZarrArray", minimum_version = "1.1.5")
      ad$write_zarr(path)
      backed <- read_zarr(path, as = "ZarrAnnData", backed = TRUE)
    }

    method_result <- backed$as_InMemoryAnnData()
    function_result <- as_InMemoryAnnData(backed)
    expect_s3_class(function_result, "InMemoryAnnData")
    expect_identical(class(function_result$X), class(method_result$X))
    expect_identical(class(function_result$layers$dense), class(method_result$layers$dense))
    expect_s4_class(backed$X, "DelayedMatrix")
    if (format == "h5ad") {
      backed$close()
    }
    expect_identical(unlink(path, recursive = TRUE), 0L)
    expect_equal(as.matrix(function_result$X), as.matrix(ad$X))
    expect_equal(function_result$layers$dense, ad$layers$dense)
  })
}
