"""Comparison of two Python values, used by `expect_equal_py()`.

Both values are read by Python anndata, one from a file written by Python and
one from a file written by R. They are equal when their type, shape, dtype,
missing values and values are the same.
"""

from collections.abc import Mapping

import numpy as np
import pandas as pd
from scipy import sparse


def assert_equal(actual, expected, path="value"):
    """Raise an `AssertionError` that names the first difference.

    A type that is not listed here fails as well, so that a new type can't
    pass without being compared.
    """
    if type(actual) is not type(expected):
        raise AssertionError(
            f"{path}: type is {_type_name(actual)}, expected {_type_name(expected)}"
        )

    if expected is None:
        # the type is all there is to compare
        return
    if isinstance(expected, np.ndarray):
        _assert_array_equal(actual, expected, path)
    elif sparse.issparse(expected):
        _assert_sparse_equal(actual, expected, path)
    elif isinstance(expected, pd.DataFrame):
        _check(
            path,
            pd.testing.assert_frame_equal,
            actual,
            expected,
            check_exact=True,
            check_index_type=True,
            check_column_type=True,
        )
    elif isinstance(expected, pd.Series):
        _check(
            path,
            pd.testing.assert_series_equal,
            actual,
            expected,
            check_exact=True,
            check_index_type=True,
        )
    elif isinstance(expected, pd.Index):
        _check(path, pd.testing.assert_index_equal, actual, expected, exact=True)
    elif isinstance(expected, pd.api.extensions.ExtensionArray):
        _assert_extension_array_equal(actual, expected, path)
    elif isinstance(expected, Mapping):
        _assert_mapping_equal(actual, expected, path)
    elif isinstance(expected, (str, bytes, bool, int, float, complex, np.generic)):
        _assert_scalar_equal(actual, expected, path)
    else:
        raise AssertionError(
            f"{path}: don't know how to compare values of type {_type_name(expected)}"
        )


def _type_name(value):
    return f"{type(value).__module__}.{type(value).__qualname__}"


def _check(path, assertion, *args, **kwargs):
    """Run an assertion of numpy or pandas, and add the path to its message."""
    try:
        assertion(*args, **kwargs)
    except AssertionError as error:
        raise AssertionError(f"{path}: {error}") from None


def _assert_shape_and_dtype_equal(actual, expected, path):
    if actual.shape != expected.shape:
        raise AssertionError(
            f"{path}: shape is {actual.shape}, expected {expected.shape}"
        )
    if actual.dtype != expected.dtype:
        raise AssertionError(
            f"{path}: dtype is {actual.dtype}, expected {expected.dtype}"
        )


def _assert_array_equal(actual, expected, path):
    _assert_shape_and_dtype_equal(actual, expected, path)
    if expected.dtype.names is not None:
        # a record array: compare field by field
        for name in expected.dtype.names:
            _assert_array_equal(actual[name], expected[name], f"{path}[{name!r}]")
    elif expected.dtype.kind == "O":
        # numpy can't compare missing values in an object array
        for index in np.ndindex(expected.shape):
            position = ", ".join(str(i) for i in index)
            assert_equal(actual[index], expected[index], f"{path}[{position}]")
    else:
        # NaN in the same position counts as equal
        _check(path, np.testing.assert_array_equal, actual, expected)


def _assert_sparse_equal(actual, expected, path):
    _assert_shape_and_dtype_equal(actual, expected, path)
    if actual.nnz != expected.nnz:
        raise AssertionError(
            f"{path}: {actual.nnz} stored values, expected {expected.nnz}"
        )
    _assert_array_equal(actual.toarray(), expected.toarray(), path)


def _assert_extension_array_equal(actual, expected, path):
    if isinstance(expected, pd.Categorical):
        # two unordered categorical dtypes are equal whatever the order of
        # their categories, so compare the categories themselves
        _check(
            f"{path}: categories",
            pd.testing.assert_index_equal,
            actual.categories,
            expected.categories,
            exact=True,
        )
        if actual.ordered != expected.ordered:
            raise AssertionError(
                f"{path}: ordered is {actual.ordered}, expected {expected.ordered}"
            )
    _check(
        path,
        pd.testing.assert_extension_array_equal,
        actual,
        expected,
        check_exact=True,
    )


def _assert_mapping_equal(actual, expected, path):
    missing = [key for key in expected if key not in actual]
    unexpected = [key for key in actual if key not in expected]
    if missing or unexpected:
        raise AssertionError(
            f"{path}: missing keys {missing}, unexpected keys {unexpected}"
        )
    for key in expected:
        assert_equal(actual[key], expected[key], f"{path}[{key!r}]")


def _assert_scalar_equal(actual, expected, path):
    if isinstance(expected, np.generic) and actual.dtype != expected.dtype:
        raise AssertionError(
            f"{path}: dtype is {actual.dtype}, expected {expected.dtype}"
        )
    if pd.isna(actual) and pd.isna(expected):
        return
    if pd.isna(actual) or pd.isna(expected) or actual != expected:
        raise AssertionError(f"{path}: value is {actual!r}, expected {expected!r}")
