# Read/write Seurat objects using anndataR

## Introduction

This vignette demonstrates how to read and write `Seurat` objects using
the *[anndataR](https://bioconductor.org/packages/3.25/anndataR)*
package, leveraging the interoperability between `Seurat` and the
`AnnData` format.

*[Seurat](https://CRAN.R-project.org/package=Seurat)* is a widely used
toolkit for single-cell analysis in R.
*[anndataR](https://bioconductor.org/packages/3.25/anndataR)* enables
conversion between `Seurat` objects and `AnnData` objects, allowing you
to leverage the strengths of both the [scverse](https://scverse.org/)
and [Seurat](https://satijalab.org/seurat/) ecosystems.

### Prerequisites

This vignette requires the
*[Seurat](https://CRAN.R-project.org/package=Seurat)* package in
addition to
*[anndataR](https://bioconductor.org/packages/3.25/anndataR)*. You can
install them using the following code:

``` r

install.packages("Seurat")
```

## Reading H5AD files and Zarr stores to a `Seurat` Object

Using an example `.h5ad` file included in the package, we will
demonstrate how to read an `.h5ad` file and convert it to a `Seurat`
object.

``` r

library(anndataR)
library(Seurat)
#> Loading required package: SeuratObject
#> Loading required package: sp
#> 'SeuratObject' was built with package 'Matrix' 1.7.7 but the current
#> version is 1.7.8; it is recomended that you reinstall 'SeuratObject' as
#> the ABI for 'Matrix' may have changed
#> 
#> Attaching package: 'SeuratObject'
#> The following objects are masked from 'package:base':
#> 
#>     intersect, t
#> v6.0 adds significant improvements in speed and efficiency, particularly for large datasets.
#> For more information, see https://satijalab.org/seurat/articles/announcements.

h5ad_file <- system.file("extdata", "example.h5ad", package = "anndataR")
```

Read the `.h5ad` file as a `Seurat` object:

``` r

seurat_obj <- read_h5ad(h5ad_file, as = "Seurat")
seurat_obj
#> An object of class Seurat 
#> 100 features across 50 samples within 1 assay 
#> Active assay: RNA (100 features, 0 variable features)
#>  5 layers present: counts, csc_counts, dense_X, dense_counts, X
#>  2 dimensional reductions calculated: X_pca, X_umap
```

This is equivalent to reading in the `.h5ad` file as an `AnnData` and
explicitly converting:

``` r

adata <- read_h5ad(h5ad_file)
seurat_obj <- adata$as_Seurat()
seurat_obj
#> An object of class Seurat 
#> 100 features across 50 samples within 1 assay 
#> Active assay: RNA (100 features, 0 variable features)
#>  5 layers present: counts, csc_counts, dense_X, dense_counts, X
#>  2 dimensional reductions calculated: X_pca, X_umap
```

Similarly, we can read from a Zarr store which we also demonstrate with
an example `.zarr` store:

``` r

# Please use "example_v3.zarr.zip" for AnnData stored as Zarr version 3
zarr_path <- system.file("extdata", "example_v2.zarr.zip", package = "anndataR")
td <- tempdir(check = TRUE)
unzip(zarr_path, exdir = td)
zarr_path <- file.path(td, "example_v2.zarr")

seurat_obj_zarr <- read_zarr(zarr_path, as = "Seurat")
seurat_obj_zarr
#> An object of class Seurat 
#> 100 features across 50 samples within 1 assay 
#> Active assay: RNA (100 features, 0 variable features)
#>  5 layers present: counts, csc_counts, dense_counts, dense_X, X
#>  2 dimensional reductions calculated: X_pca, X_umap
```

or

``` r

adata <- read_zarr(zarr_path)
seurat_obj_zarr <- adata$as_Seurat()
seurat_obj_zarr
#> An object of class Seurat 
#> 100 features across 50 samples within 1 assay 
#> Active assay: RNA (100 features, 0 variable features)
#>  5 layers present: counts, csc_counts, dense_counts, dense_X, X
#>  2 dimensional reductions calculated: X_pca, X_umap
```

## Mapping between `AnnData` and `Seurat`

Figure @ref(fig:mapping) shows the structures of the `AnnData` and
`Seurat` objects and how
*[anndataR](https://bioconductor.org/packages/3.25/anndataR)* maps
between them. It is important to note that matrices in the two objects
are transposed relative to each other.

![Mapping between \`AnnData\` and \`Seurat\`
objects](../reference/figures/AnnData-Seurat.png)

Mapping between `AnnData` and `Seurat` objects

By default, all items in most slots are converted using the same names.
An exception is the `varp` slot which doesn’t have a corresponding slot
in `Seurat`. Items in the `varm` slot are only converted when they are
specified in a mapping argument. The `Neighbors` and `Images` slots are
not mapped when converting from `Seurat`. See
[`?as_Seurat`](https://anndataR.scverse.org/reference/as_Seurat.md) for
more details on the default mapping.

## Customizing the conversion

You can customize the conversion process by providing specific mappings
for each slot in the `Seurat` object.

Each of the mapping arguments can be provided with one of the following:

- `TRUE`: all items in the slot will be copied using the default mapping
- `FALSE`: the slot will not be copied
- A (named) character vector: the names are the names of the slot in the
  `Seurat` object, the values are the names of the slot in the `AnnData`
  object.

See [`?as_Seurat`](https://anndataR.scverse.org/reference/as_Seurat.md)
for more details on how to customize the conversion process. For
instance:

``` r

seurat_obj <- adata$as_Seurat(
  layers_mapping = c("counts", "dense_counts"),
  object_metadata_mapping = c(metadata1 = "Int", metadata2 = "Float"),
  assay_metadata_mapping = FALSE,
  reduction_mapping = list(
    pca = c(key = "PC_", embeddings = "X_pca", loadings = "PCs"),
    umap = c(key = "UMAP_", embeddings = "X_umap")
  ),
  graph_mapping = TRUE,
  misc_mapping = c(misc1 = "Bool", misc2 = "IntScalar")
)
seurat_obj
#> An object of class Seurat 
#> 100 features across 50 samples within 1 assay 
#> Active assay: RNA (100 features, 0 variable features)
#>  3 layers present: counts, dense_counts, X
#>  2 dimensional reductions calculated: pca, umap
```

The mapping arguments can also be passed directly to
[`read_h5ad()`](https://anndataR.scverse.org/reference/read_h5ad.md).

## Writing a `Seurat` object to a H5AD file or Zarr store

The reverse conversion is also possible, allowing you to convert the
`Seurat` object back to an `AnnData` object, or to just write out the
`Seurat` object as an `.h5ad` file or `.zarr` store.

``` r

write_h5ad(seurat_obj, tempfile(fileext = ".h5ad"))
write_zarr(seurat_obj, tempfile(fileext = ".zarr"))
```

This is equivalent to converting the `Seurat` object to an `AnnData`
object and then writing it out:

``` r

adata <- as_AnnData(seurat_obj)
adata$write_h5ad(tempfile(fileext = ".h5ad"))
adata$write_zarr(tempfile(fileext = ".zarr"))
```

You can again customize the conversion process by providing specific
mappings for each slot in the `AnnData` object. For more details, see
[`?as_AnnData`](https://anndataR.scverse.org/reference/as_AnnData.md).

Here’s an example:

``` r

adata <- as_AnnData(
  seurat_obj,
  assay_name = "RNA",
  x_mapping = "counts",
  layers_mapping = c("dense_counts"),
  obs_mapping = c(RNA_count = "nCount_RNA", metadata1 = "metadata1"),
  var_mapping = FALSE,
  obsm_mapping = list(X_pca = "pca", X_umap = "umap"),
  obsp_mapping = TRUE,
  uns_mapping = c("misc1", "misc2")
)
adata
#> InMemoryAnnData object with n_obs × n_vars = 50 × 100
#>     obs: 'RNA_count', 'metadata1'
#>     uns: 'misc1', 'misc2'
#>     obsm: 'X_pca', 'X_umap'
#>     varm: 'pca'
#>     layers: 'dense_counts'
#>     obsp: 'connectivities', 'distances'
```

The mapping arguments can also be passed directly to
[`write_h5ad()`](https://anndataR.scverse.org/reference/write_h5ad.md)
or
[`write_zarr()`](https://anndataR.scverse.org/reference/write_zarr.md).

## Session info

``` r

sessionInfo()
#> R Under development (unstable) (2026-12-17 r91109)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 26.04.1 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3 
#> LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0
#> 
#> locale:
#>  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
#>  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
#>  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
#> [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
#> 
#> time zone: UTC
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] Seurat_6.0.1       SeuratObject_5.4.0 sp_2.2-4           anndataR_1.5.0    
#> [5] BiocStyle_2.43.0  
#> 
#> loaded via a namespace (and not attached):
#>   [1] pbapply_1.7-5       httr2_1.3.0         gridExtra_2.3.1    
#>   [4] rlang_1.3.0         magrittr_2.0.5      Rarr_2.3.18        
#>   [7] RcppAnnoy_0.0.23    otel_0.3.0          matrixStats_1.6.0  
#>  [10] ggridges_0.5.7      compiler_4.7.0      paws.storage_0.11.0
#>  [13] png_0.1-9           systemfonts_1.3.6   vctrs_0.7.4        
#>  [16] reshape2_1.4.5      stringr_1.6.0       crayon_1.5.3       
#>  [19] pkgconfig_2.0.3     fastmap_1.2.0       paws.common_0.9.0  
#>  [22] rmarkdown_2.32      ragg_1.6.0          purrr_1.3.0        
#>  [25] xfun_0.64           cachem_1.1.0        grumpy_1.0.0       
#>  [28] jsonlite_2.0.0      rhdf5filters_1.27.0 Rhdf5lib_2.3.0     
#>  [31] irlba_2.4.1         parallel_4.7.0      cluster_2.1.8.3    
#>  [34] R6_2.6.1            ica_1.0-3           bslib_0.12.0       
#>  [37] stringi_1.8.9       RColorBrewer_1.1-3  reticulate_1.48.0  
#>  [40] parallelly_1.50.0   jquerylib_0.1.4     scattermore_1.2    
#>  [43] Rcpp_1.1.2          bookdown_0.48       knitr_1.52         
#>  [46] future.apply_1.21.0 R.utils_2.13.0      IRanges_2.49.0     
#>  [49] sctransform_0.4.3   Matrix_1.7-8        igraph_2.3.4       
#>  [52] tidyselect_1.2.1    abind_1.4-8         yaml_2.3.12        
#>  [55] codetools_0.2-20    curl_8.3.0          listenv_1.2.0      
#>  [58] lattice_0.23-1      tibble_3.3.1        plyr_1.8.9         
#>  [61] withr_3.0.3         S7_1.0.1            evaluate_1.0.5     
#>  [64] Rtsne_0.17          future_1.83.0       fastDummies_1.7.6  
#>  [67] desc_1.4.3          pillar_1.11.1       BiocManager_1.30.27
#>  [70] KernSmooth_2.23-27  stats4_4.7.0        generics_0.1.4     
#>  [73] RcppHNSW_0.7.0      S4Vectors_0.53.1    ggplot2_4.0.5      
#>  [76] scales_1.4.0        globals_0.21.0      glue_1.8.1         
#>  [79] tools_4.7.0         RSpectra_0.16-2     RANN_2.6.3         
#>  [82] fs_2.1.0            dotCall64_1.2       cowplot_1.2.0      
#>  [85] rhdf5_2.59.5        grid_4.7.0          patchwork_1.3.2    
#>  [88] cli_3.6.6           textshaping_1.1.0   spam_2.11-4        
#>  [91] S4Arrays_1.15.5     dplyr_1.2.1         uwot_0.2.5         
#>  [94] gtable_0.3.6        pls_2.9-0           R.methodsS3_1.8.2  
#>  [97] sass_0.5.0          digest_0.6.39       progressr_1.1.0    
#> [100] BiocGenerics_0.61.1 ggrepel_0.9.8       farver_2.1.2       
#> [103] R.oo_1.27.1         htmltools_0.5.9     pkgdown_2.2.1      
#> [106] lifecycle_1.0.5     httr_1.4.9          MASS_7.3-66
```
