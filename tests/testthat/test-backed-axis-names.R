for (format in c("h5ad", "zarr2", "zarr3")) {
  test_that(paste("Backed name changes update aligned data frame indices in", format), {
    obs <- data.frame(row.names = paste0("cell", 1:4))
    var <- data.frame(row.names = paste0("gene", 1:3))
    obsm <- list(df = data.frame(value = 1:4), matrix = matrix(1:8, nrow = 4))
    varm <- list(df = data.frame(value = 1:3), matrix = matrix(1:6, nrow = 3))
    path <- withr::local_tempfile(fileext = paste0(".", format))
    if (format == "h5ad") {
      skip_if_not_installed("rhdf5")
      ad <- HDF5AnnData$new(path, obs = obs, var = var, obsm = obsm, varm = varm)
      withr::defer(ad$close())
      read_index <- function(name) as.vector(rhdf5::h5read(path, name))
    } else {
      skip_if_not_installed("Rarr", minimum_version = "2.1.59")
      ad <- ZarrAnnData$new(
        path, obs = obs, var = var, obsm = obsm, varm = varm,
        zarr_format = if (format == "zarr2") 2L else 3L
      )
      read_index <- function(name) as.vector(Rarr::read_zarr_array(file.path(path, name)))
    }

    ad$obs_names <- paste0("renamed-cell", 1:4)
    ad$var_names <- paste0("renamed-gene", 1:3)
    expect_identical(read_index("obsm/df/_index"), ad$obs_names)
    expect_identical(read_index("varm/df/_index"), ad$var_names)

    ad$obs <- data.frame(score = 1:4, row.names = paste0("new-cell", 1:4))
    ad$var <- data.frame(score = 1:3, row.names = paste0("new-gene", 1:3))
    expect_identical(read_index("obsm/df/_index"), ad$obs_names)
    expect_identical(read_index("varm/df/_index"), ad$var_names)
    expect_equal(ad$obsm$df$value, obsm$df$value)
    expect_equal(ad$varm$df$value, varm$df$value)
    expect_equal(unname(ad$obsm$matrix), obsm$matrix)
    expect_equal(unname(ad$varm$matrix), varm$matrix)

    ad$obsm <- NULL
    expect_no_warning(ad$obs_names <- rownames(obs))
    expect_identical(ad$obs_names, rownames(obs))
  })
}
