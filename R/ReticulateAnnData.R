#' @title ReticulateAnnData
#'
#' @description
#' Implementation of an `AnnData` object that wraps a Python **anndata**
#' `AnnData` object using \pkg{reticulate}. This allows direct interaction with
#' Python `AnnData` objects while maintaining the R interface. It is useful when
#' you already have a Python `AnnData` or to access functionality that has not
#' yet been implemented in \pkg{anndataR}.
#'
#' See [AnnData-usage] for details on creating and using `AnnData` objects.
#'
#' @return A `ReticulateAnnData` object
#'
#' @seealso [AnnData-usage] for details on creating and using `AnnData` objects
#'
#' @family AnnData classes
ReticulateAnnData <- R6::R6Class(
  "ReticulateAnnData", # nolint
  inherit = AbstractAnnData,
  cloneable = FALSE,
  private = list(
    .py_anndata = NULL,

    .check_py_object_valid = function() {
      if (is.null(private$.py_anndata)) {
        cli_abort("Python AnnData object is not initialized")
      }
    }
  ),
  active = list(
    #' @field X See [AnnData-usage]
    X = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_X, status=done
        py_to_r(reticulate::py_get_attr(private$.py_anndata, "X"))
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_X, status=done
        value <- private$.validate_aligned_array(
          value,
          "X",
          shape = c(self$n_obs(), self$n_vars()),
          expected_rownames = rownames(self),
          expected_colnames = colnames(self)
        )
        reticulate::py_set_attr(private$.py_anndata, "X", r_to_py(value))
        self
      }
    },

    #' @field layers See [AnnData-usage]
    layers = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_layers, status=done
        bi <- reticulate::import_builtins()
        out <- list()
        keys <- bi$list(reticulate::py_get_attr(
          private$.py_anndata,
          "layers"
        )$keys())
        # skip the None key that holds X in anndata >= 0.13
        keys <- Filter(Negate(is.null), keys)
        for (name in keys) {
          out[[name]] <- py_to_r(reticulate::py_get_attr(
            private$.py_anndata,
            "layers"
          )[[name]])
        }
        out
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_layers, status=done
        value <- private$.validate_aligned_mapping(
          value,
          "layers",
          c(self$n_obs(), self$n_vars()),
          expected_rownames = rownames(self),
          expected_colnames = colnames(self)
        )

        py_value <- lapply(value, r_to_py)
        py_layers <- reticulate::py_get_attr(private$.py_anndata, "layers")

        # delete the old layers, keeping the None key that holds X
        bi <- reticulate::import_builtins()
        for (name in bi$list(py_layers$keys())) {
          if (!is.null(name)) {
            reticulate::py_del_item(py_layers, name)
          }
        }

        # set the new layers in the assigned order
        for (name in names(py_value)) {
          reticulate::py_set_item(py_layers, name, py_value[[name]])
        }
        self
      }
    },

    #' @field obs See [AnnData-usage]
    obs = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_obs, status=done
        py_to_r(reticulate::py_get_attr(private$.py_anndata, "obs"))
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_obs, status=done
        value <- private$.validate_obsvar_dataframe(value, "obs")
        reticulate::py_set_attr(private$.py_anndata, "obs", r_to_py(value))
        self
      }
    },

    #' @field var See [AnnData-usage]
    var = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_var, status=done
        py_to_r(reticulate::py_get_attr(private$.py_anndata, "var"))
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_var, status=done
        value <- private$.validate_obsvar_dataframe(value, "var")
        reticulate::py_set_attr(private$.py_anndata, "var", r_to_py(value))
        self
      }
    },

    #' @field obs_names See [AnnData-usage]
    obs_names = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_obs_names, status=done
        bi <- reticulate::import_builtins()
        reticulate::py_to_r(bi$list(reticulate::py_get_attr(
          private$.py_anndata,
          "obs_names"
        )))
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_obs_names, status=done
        reticulate::py_set_attr(
          private$.py_anndata,
          "obs_names",
          reticulate::r_to_py(value)
        )
        self
      }
    },

    #' @field var_names See [AnnData-usage]
    var_names = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_var_names, status=done
        bi <- reticulate::import_builtins()
        reticulate::py_to_r(bi$list(reticulate::py_get_attr(
          private$.py_anndata,
          "var_names"
        )))
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_var_names, status=done
        reticulate::py_set_attr(
          private$.py_anndata,
          "var_names",
          reticulate::r_to_py(value)
        )
        self
      }
    },

    #' @field obsm See [AnnData-usage]
    obsm = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_obsm, status=done
        py_to_r(reticulate::py_get_attr(private$.py_anndata, "obsm"))
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_obsm, status=done
        value <- private$.validate_aligned_mapping(
          value,
          "obsm",
          c(self$n_obs()),
          expected_rownames = rownames(self)
        )
        reticulate::py_set_attr(private$.py_anndata, "obsm", r_to_py(value))
        self
      }
    },

    #' @field varm See [AnnData-usage]
    varm = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_varm, status=done
        py_to_r(reticulate::py_get_attr(private$.py_anndata, "varm"))
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_varm, status=done
        value <- private$.validate_aligned_mapping(
          value,
          "varm",
          c(self$n_vars()),
          expected_rownames = colnames(self)
        )
        reticulate::py_set_attr(private$.py_anndata, "varm", r_to_py(value))
        self
      }
    },

    #' @field obsp See [AnnData-usage]
    obsp = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_obsp, status=done
        py_to_r(reticulate::py_get_attr(private$.py_anndata, "obsp"))
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_obsp, status=done
        value <- private$.validate_aligned_mapping(
          value,
          "obsp",
          c(self$n_obs(), self$n_obs()),
          expected_rownames = rownames(self),
          expected_colnames = rownames(self)
        )
        reticulate::py_set_attr(private$.py_anndata, "obsp", r_to_py(value))
        self
      }
    },

    #' @field varp See [AnnData-usage]
    varp = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_varp, status=done
        py_to_r(reticulate::py_get_attr(private$.py_anndata, "varp"))
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_varp, status=done
        value <- private$.validate_aligned_mapping(
          value,
          "varp",
          c(self$n_vars(), self$n_vars()),
          expected_rownames = colnames(self),
          expected_colnames = colnames(self)
        )
        reticulate::py_set_attr(private$.py_anndata, "varp", r_to_py(value))
        self
      }
    },

    #' @field uns See [AnnData-usage]
    uns = function(value) {
      private$.check_py_object_valid()

      if (missing(value)) {
        # trackstatus: class=ReticulateAnnData, feature=get_uns, status=done
        py_to_r(reticulate::py_get_attr(private$.py_anndata, "uns"))
      } else {
        # trackstatus: class=ReticulateAnnData, feature=set_uns, status=done
        value <- private$.validate_named_list(value, "uns")
        reticulate::py_set_attr(private$.py_anndata, "uns", r_to_py(value))
        self
      }
    }
  ),
  public = list(
    #' @description
    #' `ReticulateAnnData` constructor
    #'
    #' @param py_anndata A Python AnnData object created using reticulate, or
    #'   NULL to create a new empty Python AnnData object
    #' @param X See the `X` slot in [AnnData-usage] (only used if py_anndata is NULL)
    #' @param layers See the `layers` slot in [AnnData-usage] (only used if py_anndata is NULL)
    #' @param obs See the `obs` slot in [AnnData-usage] (only used if py_anndata is NULL)
    #' @param var See the `var` slot in [AnnData-usage] (only used if py_anndata is NULL)
    #' @param obsm See the `obsm` slot in [AnnData-usage] (only used if py_anndata is NULL)
    #' @param varm See the `varm` slot in [AnnData-usage] (only used if py_anndata is NULL)
    #' @param obsp See the `obsp` slot in [AnnData-usage] (only used if py_anndata is NULL)
    #' @param varp See the `varp` slot in [AnnData-usage] (only used if py_anndata is NULL)
    #' @param uns See the `uns` slot in [AnnData-usage] (only used if py_anndata is NULL)
    #' @param shape Shape tuple (e.g. `c(n_obs, n_vars)`). Can be provided if
    #'   both `X` or `obs` and `var` are not provided. (only used if py_anndata is NULL)
    #'
    #' @details
    #' The constructor creates a new ReticulateAnnData interface object that
    #' wraps a Python AnnData object. If `py_anndata` is provided, it must be
    #' a valid Python AnnData object. If NULL, a new Python AnnData object
    #' will be created using the other provided arguments.
    initialize = function(
      py_anndata = NULL,
      X = NULL,
      obs = NULL,
      var = NULL,
      layers = NULL,
      obsm = NULL,
      varm = NULL,
      obsp = NULL,
      varp = NULL,
      uns = NULL,
      shape = NULL
    ) {
      check_requires("ReticulateAnnData", "reticulate", where = "CRAN")
      check_requires("ReticulateAnnData", "anndata", where = "Python")

      if (!is.null(py_anndata)) {
        # Use existing Python AnnData object (class name depends on the
        # Python anndata version)
        py_anndata_classes <- c(
          "anndata.AnnData",
          "anndata._core.anndata.AnnData"
        )
        if (!inherits(py_anndata, py_anndata_classes)) {
          cli_abort(
            "{.arg py_anndata} must be a Python AnnData object from {.pkg reticulate}"
          )
        }

        private$.py_anndata <- py_anndata
      } else {
        # Create new Python AnnData object
        anndata <- reticulate::import("anndata", convert = FALSE)

        # Take the names from obs/var, then from X, or number them as AnnData()
        # does
        shape <- get_shape(obs, var, X, shape)
        obs_names <- if (has_row_names(obs)) {
          rownames(obs)
        } else {
          rownames(X) %||% as.character(seq_len(shape[[1]]))
        }
        var_names <- if (has_row_names(var)) {
          rownames(var)
        } else {
          colnames(X) %||% as.character(seq_len(shape[[2]]))
        }

        private$.py_anndata <- anndata$AnnData(
          X = if (!is.null(X)) r_to_py(X),
          obs = obsvar_to_py(obs, obs_names),
          var = obsvar_to_py(var, var_names)
        )

        # Set the other slots (obs and var are already set)
        if (!is.null(layers)) {
          self$layers <- layers
        }
        if (!is.null(obsm)) {
          self$obsm <- obsm
        }
        if (!is.null(varm)) {
          self$varm <- varm
        }
        if (!is.null(obsp)) {
          self$obsp <- obsp
        }
        if (!is.null(varp)) {
          self$varp <- varp
        }
        if (!is.null(uns)) self$uns <- uns
      }

      self
    },

    #' @description See the `n_obs` field in [AnnData-usage]
    n_obs = function() {
      private$.check_py_object_valid()
      as.integer(reticulate::py_to_r(reticulate::py_get_attr(
        private$.py_anndata,
        "n_obs"
      )))
    },

    #' @description See the `n_vars` field in [AnnData-usage]
    n_vars = function() {
      private$.check_py_object_valid()
      as.integer(reticulate::py_to_r(reticulate::py_get_attr(
        private$.py_anndata,
        "n_vars"
      )))
    },

    #' @description Get the underlying Python AnnData object
    #' @return The Python AnnData object wrapped by this ReticulateAnnData
    py_anndata = function() {
      private$.check_py_object_valid()
      private$.py_anndata
    }
  )
)

#' Convert an `AnnData` to a `ReticulateAnnData`
#'
#' Convert another `AnnData` object to a [`ReticulateAnnData`] object
#'
#' @param adata An `AnnData` object to be converted to [`ReticulateAnnData`]
#'
#' @return A [`ReticulateAnnData`] object with the same data as the input
#'   `AnnData` object
#' @keywords internal
#'
#' @family object converters
#'
#' @examples
#' \donttest{
#' # Requires Python anndata to be installed
#' if (requireNamespace("reticulate", quietly = TRUE) &&
#'       reticulate::py_module_available("anndata")) {
#'   ad <- AnnData(
#'     X = matrix(1:5, 3L, 5L),
#'     layers = list(
#'       A = matrix(5:1, 3L, 5L),
#'       B = matrix(letters[1:5], 3L, 5L)
#'     ),
#'     obs = data.frame(row.names = LETTERS[1:3], cell = 1:3),
#'     var = data.frame(row.names = letters[1:5], gene = 1:5)
#'   )
#'   ad$as_ReticulateAnnData()
#' }
#' }
# nolint start: object_name_linter
as_ReticulateAnnData <- function(adata) {
  # nolint end: object_name_linter
  if (!(inherits(adata, "AbstractAnnData"))) {
    cli_abort(
      "{.arg adata} must be a {.cls AbstractAnnData} but has class {.cls {class(adata)}}"
    )
  }

  ReticulateAnnData$new(
    X = adata$X,
    obs = adata$obs,
    var = adata$var,
    layers = adata$layers,
    obsm = adata$obsm,
    varm = adata$varm,
    obsp = adata$obsp,
    varp = adata$varp,
    uns = adata$uns,
    shape = adata$shape()
  )
}
