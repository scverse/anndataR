skip_if_no_anndata_py()

ad <- reticulate::import("anndata", convert = FALSE)
pd <- reticulate::import("pandas", convert = FALSE)

# before pandas 3, a string column is an object column, which can't hold a
# missing value in a file
skip_if(
  numeric_version(reticulate::py_to_r(pd[["__version__"]])) < "3",
  "pandas < 3 has no default string dtype"
)

for (fmt in roundtrip_formats(ad)) {
  fmt_config <- get_fmt_config(fmt)

  withr::with_options(list("anndataR.zarr_format" = fmt_config$zarr_format), {
    py_set_zarr_write_format(ad, fmt_config$zarr_format)

    test_that(
      paste0(
        "String columns come back from R as Python wrote them (",
        fmt,
        ")"
      ),
      {
        file_py <- withr::local_file(tempfile(fileext = fmt_config$ext))
        file_r <- withr::local_file(tempfile(fileext = fmt_config$ext))

        # anndata turns an obs column with missing or repeated strings into a
        # categorical, so the missing value goes in a data frame in uns
        obs <- pd$DataFrame(
          reticulate::dict(string = list("a", "b", "c")),
          index = c("cell1", "cell2", "cell3")
        )
        uns_df <- pd$DataFrame(
          reticulate::dict(
            string = list("a", "b", "a"),
            string_missing = list("a", NULL, "c")
          ),
          index = c("row1", "row2", "row3")
        )
        adata_py <- ad$AnnData(obs = obs, uns = reticulate::dict(df = uns_df))
        adata_py[[fmt_config$py_write_method]](file_py)
        adata_py <- ad[[fmt_config$py_read_method]](file_py)

        adata_r <- fmt_config$r_read_fun(file_py, as = "InMemoryAnnData")
        expect_identical(adata_r$obs$string, c("a", "b", "c"))
        expect_identical(adata_r$uns$df$string, c("a", "b", "a"))
        expect_identical(adata_r$uns$df$string_missing, c("a", NA, "c"))

        fmt_config$r_write_fun(adata_r, file_r)
        adata_py2 <- ad[[fmt_config$py_read_method]](file_r)
        expect_equal_py(adata_py2$obs, adata_py$obs)
        expect_equal_py(adata_py2$uns, adata_py$uns)
      }
    )
  })
}
