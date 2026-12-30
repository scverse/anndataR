skip_if_no_anndata_py()

np <- reticulate::import("numpy", convert = FALSE)
pd <- reticulate::import("pandas", convert = FALSE)
sp <- reticulate::import("scipy.sparse", convert = FALSE)
bi <- reticulate::import_builtins(convert = FALSE)

py_matrix <- function(values = c(1, 0, 2, 0, 0, 3), dtype = "float64") {
  np$array(matrix(values, nrow = 2L), dtype = dtype)
}

py_frame <- function(
  values = c(1, 2),
  column = "a",
  index = c("x", "y")
) {
  columns <- list(np$array(values))
  names(columns) <- column
  pd$DataFrame(reticulate::dict(columns), index = index)
}

test_that("expect_equal_py() passes for equal values", {
  expect_success(expect_equal_py(py_matrix(), py_matrix()))
  expect_success(expect_equal_py(
    sp$csr_matrix(py_matrix()),
    sp$csr_matrix(py_matrix())
  ))
  expect_success(expect_equal_py(py_frame(), py_frame()))
  expect_success(expect_equal_py(
    pd$Categorical(c("a", "b", "a")),
    pd$Categorical(c("a", "b", "a"))
  ))
  expect_success(expect_equal_py(
    pd$array(list(1L, NULL, 3L), dtype = "Int64"),
    pd$array(list(1L, NULL, 3L), dtype = "Int64")
  ))
  expect_success(expect_equal_py(
    np$array(c("a", "b"), dtype = "object"),
    np$array(c("a", "b"), dtype = "object")
  ))
  expect_success(expect_equal_py(bi$str("a"), bi$str("a")))
  expect_success(expect_equal_py(bi$int(1L), bi$int(1L)))
  expect_success(expect_equal_py(reticulate::py_none(), reticulate::py_none()))
  expect_success(expect_equal_py(
    reticulate::dict(a = py_matrix(), b = reticulate::dict(c = bi$int(1L))),
    reticulate::dict(a = py_matrix(), b = reticulate::dict(c = bi$int(1L)))
  ))
})

test_that("expect_equal_py() treats missing values in the same place as equal", {
  expect_success(expect_equal_py(
    py_matrix(c(1, NaN, 2, 0, 0, 3)),
    py_matrix(c(1, NaN, 2, 0, 0, 3))
  ))
  expect_success(expect_equal_py(bi$float("nan"), bi$float("nan")))
  expect_failure(expect_equal_py(
    py_matrix(c(1, NaN, 2, 0, 0, 3)),
    py_matrix(c(1, 0, 2, NaN, 0, 3))
  ))
  expect_failure(expect_equal_py(bi$float("nan"), bi$float(1)))
})

test_that("expect_equal_py() fails for arrays that differ", {
  expect_failure(
    expect_equal_py(py_matrix(c(1, 0, 2, 0, 0, 4)), py_matrix()),
    "value"
  )
  expect_failure(
    expect_equal_py(np$transpose(py_matrix()), py_matrix()),
    "shape"
  )
  expect_failure(
    expect_equal_py(py_matrix(dtype = "float32"), py_matrix()),
    "dtype"
  )
  expect_failure(
    expect_equal_py(py_matrix(dtype = "uint8"), py_matrix(dtype = "int64")),
    "dtype"
  )
  expect_failure(expect_equal_py(
    np$array(c("a", "c"), dtype = "object"),
    np$array(c("a", "b"), dtype = "object")
  ))
  expect_failure(expect_equal_py(
    np$array(list("a", NULL), dtype = "object"),
    np$array(list("a", "NA"), dtype = "object")
  ))
})

test_that("expect_equal_py() fails for sparse matrices that differ", {
  expect_failure(expect_equal_py(
    sp$csr_matrix(py_matrix(c(1, 0, 2, 0, 0, 4))),
    sp$csr_matrix(py_matrix())
  ))
  expect_failure(
    expect_equal_py(sp$csc_matrix(py_matrix()), sp$csr_matrix(py_matrix())),
    "type"
  )
  expect_failure(
    expect_equal_py(
      sp$csr_matrix(py_matrix(dtype = "float32")),
      sp$csr_matrix(py_matrix())
    ),
    "dtype"
  )
  expect_failure(
    expect_equal_py(sp$csr_matrix(py_matrix()), py_matrix()),
    "type"
  )

  # the same values, with one of the zeros stored
  explicit_zero <- sp$csr_matrix(
    reticulate::tuple(
      np$array(c(1, 0, 2, 3)),
      np$array(c(0L, 0L, 1L, 2L)),
      np$array(c(0L, 3L, 4L))
    ),
    shape = reticulate::tuple(2L, 3L)
  )
  expect_failure(
    expect_equal_py(explicit_zero, sp$csr_matrix(py_matrix())),
    "stored"
  )
})

test_that("expect_equal_py() fails for data frames that differ", {
  expect_failure(expect_equal_py(py_frame(values = c(1, 3)), py_frame()))
  expect_failure(expect_equal_py(py_frame(column = "b"), py_frame()))
  expect_failure(expect_equal_py(py_frame(index = c("x", "z")), py_frame()))
  expect_failure(expect_equal_py(py_frame(values = c(1L, 2L)), py_frame()))
  expect_failure(expect_equal_py(py_frame(values = c("1", "2")), py_frame()))
})

test_that("expect_equal_py() fails for pandas arrays that differ", {
  expect_failure(expect_equal_py(
    pd$Categorical(c("a", "b", "b")),
    pd$Categorical(c("a", "b", "a"))
  ))
  expect_failure(
    expect_equal_py(
      pd$Categorical(c("a", "b", "a"), categories = c("b", "a")),
      pd$Categorical(c("a", "b", "a"), categories = c("a", "b"))
    ),
    "categories"
  )
  expect_failure(
    expect_equal_py(
      pd$Categorical(c("a", "b", "a"), ordered = TRUE),
      pd$Categorical(c("a", "b", "a"))
    ),
    "ordered"
  )
  expect_failure(expect_equal_py(
    pd$Categorical(c("1", "2")),
    pd$Categorical(c(1L, 2L))
  ))
  expect_failure(expect_equal_py(
    pd$array(list(1L, 2L, 3L), dtype = "Int64"),
    pd$array(list(1L, NULL, 3L), dtype = "Int64")
  ))
  expect_failure(expect_equal_py(
    pd$array(list(TRUE, NULL), dtype = "boolean"),
    pd$array(list(1L, NULL), dtype = "Int64")
  ))
})

test_that("expect_equal_py() fails for scalars and dicts that differ", {
  expect_failure(expect_equal_py(bi$int(2L), bi$int(1L)))
  expect_failure(expect_equal_py(bi$float(1), bi$int(1L)), "type")
  expect_failure(expect_equal_py(bi$bool(TRUE), bi$int(1L)), "type")
  expect_failure(expect_equal_py(bi$str("b"), bi$str("a")))
  expect_failure(expect_equal_py(np$float32(1), np$float64(1)), "type")
  expect_failure(expect_equal_py(np$array(1), bi$float(1)), "type")
  expect_failure(expect_equal_py(reticulate::py_none(), bi$float("nan")))
  expect_failure(
    expect_equal_py(
      reticulate::dict(a = bi$int(1L)),
      reticulate::dict(a = bi$int(1L), b = bi$int(2L))
    ),
    "b"
  )
  expect_failure(
    expect_equal_py(
      reticulate::dict(a = reticulate::dict(b = bi$int(2L))),
      reticulate::dict(a = reticulate::dict(b = bi$int(1L)))
    ),
    "'a'.*'b'"
  )
})

test_that("expect_equal_py() fails for a type it cannot compare", {
  expect_failure(
    expect_equal_py(bi$set(list(1L)), bi$set(list(1L))),
    "set"
  )
})
