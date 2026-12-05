# Select parameters per group and denormalize in one C++ call. `auto_fit` is called only for groups requiring optimization; all R callbacks finish before the parallel section starts.

Select parameters per group and denormalize in one C++ call. `auto_fit`
is called only for groups requiring optimization; all R callbacks finish
before the parallel section starts.

## Usage

``` r
denormalize_cpp(
  x,
  by_col,
  group_id,
  bases,
  conts,
  fit_auto,
  auto_fallback,
  auto_fit,
  cutoff,
  reg,
  f16,
  rint,
  drop,
  nthreads,
  nnz_hint
)
```
