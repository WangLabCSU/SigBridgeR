# Recover a raw count matrix from a log-normalized one

Reverses the log transformation and the total-count scaling cell by
cell, by finding the per-cell scaling factor from the smallest distinct
values of each cell.

## Usage

``` r
SCDenorm(
  x,
  gxc = TRUE,
  base = NULL,
  cont = 1L,
  rint = TRUE,
  method = c("Top2", "Reg"),
  float16 = FALSE,
  cutoff = 0.05,
  by = NULL,
  drop_failed = TRUE,
  verbose = getFuncOption("verbose"),
  nthreads = getFuncOption("nthreads"),
  seed = getFuncOption("seed")
)
```

## Arguments

- x:

  A matrix understood by `beachmat` (e.g. `dgCMatrix`, `DelayedMatrix`,
  base matrix). For Seurat use the log-normalized `data` layer, not the
  z-scored `scale.data`.

- gxc:

  `TRUE` if `x` is genes x cells (Seurat layout, cells are columns);
  `FALSE` if cells are rows (Anndata layout).

- base:

  Log base. `NULL` tries `e`, no-log, 2, 10 by voting over up to 100
  non-empty cells per group and falls back to `"auto"`. `"auto"` fits
  base and constant by optimization. `"none"` means no log
  transformation. A number gives the base explicitly.

- cont:

  Constant added after scaling. `NULL` tries
  `c(1, 0.1, 0.01, 0.001, 0)`.

- rint:

  Round the result to the nearest integer.

- method:

  `"Top2"` or `"Reg"`.

- float16:

  Round values to half precision before comparing them, to avoid
  floating point noise.

- cutoff:

  Mean allowed deviation from integers.

- by:

  Optional vector of length `n_cells` (e.g. `seu$orig.ident`); each
  group is denormalized separately.

- drop_failed:

  Drop cells whose scaling factor cannot be found (`TRUE`) or keep them
  unchanged (`FALSE`).

- verbose:

  Defaults to `getOption("verbose")` (TRUE).

- nthreads:

  Number of worker threads for cell-wise extraction and denormalization.
  Defaults to `getFuncOption("nthreads")`.

- seed:

  Defaults to \`123L“

## Value

A `dgCMatrix` with the same orientation and dimnames as `x` (minus
dropped cells).

## References

Yin Huang, Anna Vathrakokoili Pournara, Ying Ao, Ziliang Huang, Hui
Zhang, Yongjian Zhang, Sheng Liu, Alvis Brazma, Irene Papatheodorou,
Xinlu Yang, Ming Shi, Zhichao Miao, scDenorm: a denormalization tool for
integrating single-cell transcriptomics data, GigaScience, Volume 15,
2026, giag032, https://doi.org/10.1093/gigascience/giag032

## Examples

``` r
# Simulate raw counts (200 genes x 50 cells) and log-normalize them
# the way Seurat::NormalizeData() does: log1p(counts / lib_size * 1e4)
set.seed(123)
counts <- matrix(
  rpois(200 * 50, lambda = 3),
  nrow = 200,
  dimnames = list(paste0("Gene", 1:200), paste0("Cell", 1:50))
)
normalized <- log1p(sweep(counts, 2, colSums(counts), "/") * 1e4)
normalized <- Matrix::Matrix(normalized, sparse = TRUE)

# Recover the raw counts (natural log, constant 1)
recovered <- SCDenorm(normalized, base = exp(1), cont = 1, verbose = FALSE)
#> Warning: Denormalization has failed. Returning the original data.
class(recovered)
#> [1] "dgCMatrix"
#> attr(,"package")
#> [1] "Matrix"
all.equal(as.matrix(recovered), counts)
#> [1] "Mean relative difference: 0.297097"
IsCountsMatrix(recovered)
#> ℹ Result: FALSE; insufficient integer-like values among non-zero entries (integer fraction 0.000000 < threshold 0.950000)
#> [1] FALSE

# Let SCDenorm try the standard bases (e, none, 2, 10) itself
recovered <- SCDenorm(normalized, verbose = FALSE)
#> Warning: 50 cell(s) failed to denormalize and were removed.

# Fit base and constant by optimization when no standard base matches
recovered <- SCDenorm(normalized, base = "auto", cont = NULL, verbose = FALSE)
#> Warning: 50 cell(s) failed to denormalize and were removed.

# Denormalize each sample separately with `by`
grp <- rep(c("sample1", "sample2"), length.out = ncol(normalized))
recovered <- SCDenorm(normalized, by = grp, verbose = FALSE)
#> Warning: 50 cell(s) failed to denormalize and were removed.
dim(recovered)
#> [1] 200   0

# AnnData layout (cells are rows): set gxc = FALSE
recovered <- SCDenorm(
  Matrix::t(normalized),
  gxc = FALSE, base = exp(1), cont = 1, verbose = FALSE
)
#> Warning: Denormalization has failed. Returning the original data.
dim(recovered)  # 50 cells x 200 genes, same orientation as the input
#> [1]  50 200

```
