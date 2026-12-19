# Element names and the keys of mappings and data frames become path segments
# on disk, so "." and ".." keys are checked before anything is written. As in
# Python anndata, Zarr rejects both (a ".." key made write_zarr() delete
# directories outside the store), and H5AD rejects "." (which HDF5 resolves to
# the parent group) but writes ".." as an ordinary name.

make_adata <- function(uns = list(), obs_col = NULL) {
  obs <- data.frame(a = 1:3, row.names = c("c1", "c2", "c3"))
  if (!is.null(obs_col)) {
    obs[[obs_col]] <- 4:6
  }
  AnnData(
    X = matrix(as.numeric(1:6), nrow = 3),
    obs = obs,
    var = data.frame(row.names = c("g1", "g2")),
    uns = uns
  )
}

test_that("check_element_path() rejects '.' and '..' for Zarr, '.' for H5AD", {
  for (path in c("..", "uns/..", "../evil", "uns/.", "uns/./x")) {
    expect_error(
      check_element_path(path, "zarr"),
      class = "anndataR_error_not_writable",
      info = path
    )
  }
  for (path in c(".", "uns/.", "uns/./x", "/obs/.")) {
    expect_error(
      check_element_path(path, "h5ad"),
      class = "anndataR_error_not_writable",
      info = path
    )
  }
  # ".." is an ordinary link name in HDF5
  expect_identical(check_element_path("uns/..", "h5ad"), "uns/..")
  for (format in c("h5ad", "zarr")) {
    for (path in c("X", "uns/results/scores", "uns/.hidden", "/obs/x")) {
      expect_identical(check_element_path(path, format), path, info = path)
    }
  }
})

test_that("write_zarr() errors on '.' and '..' keys in uns and data frames", {
  skip_if_not_installed("Rarr")
  cases <- list(
    uns_dotdot = make_adata(uns = stats::setNames(list(1L), "..")),
    uns_dot = make_adata(uns = stats::setNames(list(1L), ".")),
    obs_dotdot = make_adata(obs_col = ".."),
    obs_dot = make_adata(obs_col = "."),
    obs_slash = make_adata(obs_col = "../..")
  )
  for (case in names(cases)) {
    store <- withr::local_tempfile(fileext = ".zarr")
    expect_error(
      write_zarr(cases[[case]], store),
      class = "anndataR_error_not_writable",
      info = case
    )
  }
})

test_that("write_zarr() leaves the Zarr hierarchy around the store untouched", {
  skip_if_not_installed("Rarr")
  # A store can be one element of a larger Zarr hierarchy, as a table in a
  # SpatialData store is. The column "../.." resolves to the group holding the
  # store, and the writer deleted the contents of that group, including the
  # other table, before writing the column.
  tables <- file.path(withr::local_tempdir(), "outer.zarr", "tables")
  other <- file.path(tables, "other")
  dir.create(other, recursive = TRUE)
  group_meta <- '{"zarr_format": 3, "node_type": "group", "attributes": {}}'
  writeLines(group_meta, file.path(tables, "zarr.json"))
  writeLines(group_meta, file.path(other, "zarr.json"))

  expect_error(
    write_zarr(make_adata(obs_col = "../.."), file.path(tables, "table")),
    class = "anndataR_error_not_writable"
  )

  expect_true(file.exists(file.path(tables, "zarr.json")))
  expect_true(file.exists(file.path(other, "zarr.json")))
})

test_that("write_h5ad() errors on '.' keys in uns and data frames", {
  cases <- list(
    uns_dot = make_adata(uns = stats::setNames(list(1L), ".")),
    obs_dot = make_adata(obs_col = ".")
  )
  for (case in names(cases)) {
    path <- withr::local_tempfile(fileext = ".h5ad")
    expect_error(
      write_h5ad(cases[[case]], path),
      class = "anndataR_error_not_writable",
      info = case
    )
  }
})

test_that("write_h5ad() writes '..' keys as ordinary names", {
  adata <- make_adata(
    uns = stats::setNames(list(stats::setNames(list(1L), "..")), ".."),
    obs_col = ".."
  )
  path <- withr::local_tempfile(fileext = ".h5ad")
  write_h5ad(adata, path)

  result <- read_h5ad(path, as = "InMemoryAnnData")
  expect_identical(names(result$obs), c("a", ".."))
  expect_identical(result$obs[[".."]], 4:6)
  expect_identical(names(result$uns), "..")
  expect_equal(as.vector(result$uns[[".."]][[".."]]), 1L)
})

test_that("write_elem() checks the name with the rules of the format", {
  h5ad <- withr::local_tempfile(fileext = ".h5ad")
  write_h5ad(make_adata(), h5ad)
  expect_error(
    write_elem(h5ad, "uns/./x", 1:3),
    class = "anndataR_error_not_writable"
  )
  write_elem(h5ad, "uns/..", 1:3)
  expect_equal(as.vector(read_elem(h5ad, "uns/..")), 1:3)

  skip_if_not_installed("Rarr")
  zarr <- withr::local_tempfile(fileext = ".zarr")
  write_zarr(make_adata(), zarr)
  for (name in c("../escape", "uns/..", "uns/./x")) {
    expect_error(
      write_elem(zarr, name, 1:3),
      class = "anndataR_error_not_writable",
      info = name
    )
  }
})

test_that("a legitimate nested uns key still writes and reads back", {
  adata <- make_adata(uns = list(results = list(scores = c(0.1, 0.2))))
  for (format in c("h5ad", "zarr")) {
    if (format == "zarr") {
      skip_if_not_installed("Rarr")
    }
    path <- withr::local_tempfile(fileext = paste0(".", format))
    if (format == "h5ad") {
      write_h5ad(adata, path)
      result <- read_h5ad(path, as = "InMemoryAnnData")
    } else {
      write_zarr(adata, path)
      result <- read_zarr(path, as = "InMemoryAnnData")
    }
    expect_equal(
      as.vector(result$uns$results$scores),
      c(0.1, 0.2),
      info = format
    )
  }
})
