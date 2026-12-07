test_that("copy creates an independent in-memory AnnData object", {
  adata <- AnnData(X = matrix(as.double(1:6), nrow = 2))
  original <- adata$X

  copied <- adata$copy(filename = NULL)
  expect_s3_class(copied, "InMemoryAnnData")
  expect_identical(copied$X, original)

  copied$X <- copied$X * 2
  expect_identical(adata$X, original)
  expect_identical(copied$X, original * 2)
})

test_that("copy writes a new H5AD file when a filename is supplied", {
  skip_if_not_installed("rhdf5")
  adata <- AnnData(X = matrix(as.double(1:6), nrow = 2))
  filename <- withr::local_tempfile(fileext = ".h5ad")

  copied <- adata$copy(filename = filename)
  expect_s3_class(copied, "HDF5AnnData")
  expect_identical(copied$X, adata$X)
  copied$close()

  expect_true(file.exists(filename))
  expect_identical(read_h5ad(filename)$X, adata$X)
})
