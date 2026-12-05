# Extending SigBridgeR: A Guide for Extend SCAnnotate

``` r

library(SigBridgeR)
#> ✔ SigBridgeR v4.0.1 loaded [3 s]
```

## Extend Cell Type Annotation Methods

By default, SigBridgeR includes three built-in cell type annotation
algorithms: **SingleR**, **CellTypist**, and **mLLMCelltype**-all of
which require additional installation and dependencies (See
[README](https://wanglabcsu.github.io/SigBridgeR/index.html)). They can
all be invoked through the unified interface function `SCAnnotate`.

Extending cell annotation method is easy:

``` r

my_method <- function(seurat_obj, ...) {
  # TODO: Annotate cell type
  return(seurat_obj)
}
my_sc_anno <- AnnotationMethod(
  method_name = "my_method",
  executor = my_method
)
Register(
  my_method = my_sc_anno
)
#> ✔ Registered my_method to <SCAnnotateStrategy>
```

To check:

``` r

names(SCAnnotateStrategy)
#> [1] "mLLMCelltype" "CellTypist"   "SingleR"      "my_method"
```

``` r

InterceptStrategy("SCAnnotateStrategy")
#> # A tibble: 4 × 5
#>   sigbridger_version method_name  executor  name         method_version
#>   <chr>              <chr>        <list>    <chr>        <chr>         
#> 1 4.0.1              mLLMCelltype <chr [2]> mLLMCelltype NA            
#> 2 4.0.1              CellTypist   <chr [2]> CellTypist   1.7.1         
#> 3 4.0.1              SingleR      <chr [2]> SingleR      NA            
#> 4 4.0.1              my_method    <chr [2]> my_method    NA
```

Here are some recommendations for user-defined cell annotation
functions.

1.  The first input and the first output should both be Seurat objects.
2.  If multiple objects need to be returned, it is recommended to use a
    `list` format. And the first element of the list should be the
    Seurat object.

### Session Info

    #> R version 4.6.2 (2026-10-29)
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
    #> [1] SigBridgeR_4.0.1
    #> 
    #> loaded via a namespace (and not attached):
    #>  [1] utf8_1.2.6            sass_0.5.0            generics_0.1.4       
    #>  [4] SparseArray_1.12.3    SigBridgeRUtils_0.2.7 lattice_0.23-1       
    #>  [7] digest_0.6.39         magrittr_2.0.5        evaluate_1.0.5       
    #> [10] grid_4.6.2            RColorBrewer_1.1-3    fastmap_1.2.0        
    #> [13] jsonlite_2.0.0        Matrix_1.7-6          purrr_1.2.2          
    #> [16] scales_1.4.0          textshaping_1.1.0     jquerylib_0.1.4      
    #> [19] abind_1.4-8           cli_3.6.6             rlang_1.3.0          
    #> [22] XVector_0.52.0        cachem_1.1.0          DelayedArray_0.38.2  
    #> [25] yaml_2.3.12           otel_0.3.0            S4Arrays_1.12.1      
    #> [28] tools_4.6.2           beachmat_2.28.0       dplyr_1.2.1          
    #> [31] ggplot2_4.0.5         BiocGenerics_0.58.1   reticulate_1.47.0    
    #> [34] vctrs_0.7.3           R6_2.6.1              png_0.1-9            
    #> [37] matrixStats_1.5.0     stats4_4.6.2          lifecycle_1.0.5      
    #> [40] S4Vectors_0.50.3      fs_2.1.0              IRanges_2.46.0       
    #> [43] ragg_1.5.2            pkgconfig_2.0.3       desc_1.4.3           
    #> [46] pkgdown_2.2.1         pillar_1.11.1         bslib_0.12.0         
    #> [49] gtable_0.3.6          data.table_1.18.6.1   glue_1.8.1           
    #> [52] Rcpp_1.1.2            systemfonts_1.3.5     xfun_0.63            
    #> [55] tibble_3.3.1          tidyselect_1.2.1      MatrixGenerics_1.24.0
    #> [58] knitr_1.52            farver_2.1.2          htmltools_0.5.9      
    #> [61] rmarkdown_2.32        compiler_4.6.2        S7_1.0.0
