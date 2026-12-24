#' Expect two Python objects to be equal
#'
#' Compares two Python objects in Python: their type, shape, dtype, missing
#' values and values. The comparison is `assert_equal()` in
#' `expect_equal_py.py`. It fails for a type it doesn't know, so that a new
#' type can't pass without being compared.
#'
#' @param actual A Python object, e.g. read from a file written by R
#' @param expected A Python object, e.g. read from a file written by Python
#' @return `actual`, invisibly
expect_equal_py <- function(actual, expected) {
  assert_equal <- py_assert_equal()

  # any other Python error is an error of the test, not a difference
  difference <- tryCatch(
    {
      assert_equal(actual, expected)
      NULL
    },
    python.builtin.AssertionError = function(e) conditionMessage(e)
  )

  testthat::expect(
    is.null(difference),
    c("Python objects are not equal.", difference)
  )

  invisible(actual)
}

#' Get the Python function behind `expect_equal_py()`
#'
#' The Python file is run in a namespace of its own and not imported as a
#' module, so that it doesn't leave a `__pycache__` directory in the tests.
#'
#' @return The Python function `assert_equal()`
py_assert_equal <- local({
  assert_equal <- NULL

  function() {
    if (is.null(assert_equal)) {
      path <- testthat::test_path("expect_equal_py.py")
      bi <- reticulate::import_builtins(convert = FALSE)
      namespace <- reticulate::py_dict(character(), list(), convert = FALSE)
      code <- paste(readLines(path), collapse = "\n")
      bi$exec(bi$compile(code, path, "exec"), namespace)
      assert_equal <<- reticulate::py_get_item(namespace, "assert_equal")
    }
    assert_equal
  }
})
