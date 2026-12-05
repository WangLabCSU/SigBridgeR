# Resolve `...` Names Against Canonical Scalar Parameter Names

A variant of
[`resolve_param_case()`](https://wanglabcsu.github.io/sigbridger/reference/resolve_param_case.md)
for parameters that are **not** lists (scalars, vectors, functions,
...). Matches the names of a captured `...` list against a set of
canonical parameter names, ignoring case, and assigns the matched values
directly into the calling frame. Matched elements are dropped from the
returned list, so the caller can forward what is left as genuine `...`.

## Usage

``` r
resolve_param_case0(dots, canonical, env)
```

## Arguments

- dots:

  A list, typically `list(...)` from the calling function. Its names are
  compared against `canonical`.

- canonical:

  A character vector of canonical parameter names, typically
  [`rlang::fn_fmls_names()`](https://rlang.r-lib.org/reference/fn_fmls.html).
  The exact spelling of a matched entry is used as the name of the
  variable assigned in `env`.

- env:

  An environment, typically
  [`rlang::current_env()`](https://rlang.r-lib.org/reference/stack.html),
  in which the canonical parameters live. Matched parameters are written
  here; they are not part of the returned list.

## Value

A named list holding the elements of `dots` that were not matched, in
their original order. Its length may be zero.

## Details

- Matching is case-insensitive on the **ASCII** range only, and is
  otherwise exact: `foo_bar` does not match `foo-bar`. If `canonical`
  contains several names that differ only in case, the first one wins.

- Values are assigned as is, without any type check or merging: passing
  `A = 4` to a function with formal `a = 3` makes `a` equal to `4` in
  the function body. The current value of the canonical parameter is
  never read, so its promise is not forced.

- When several supplied names match the same canonical parameter, they
  are processed in order, so the last one wins.

- Elements of `dots` that are unnamed, or whose name is `NA` or `""`,
  are never matched and are returned unchanged.

- If `dots` has no names at all, it is returned as is without any work.

- Unmatched elements are shared with the input, not copied.

## See also

[`resolve_param_case()`](https://wanglabcsu.github.io/sigbridger/reference/resolve_param_case.md)

## Examples

``` r
if (FALSE) { # \dontrun{
f <- function(a = 3, ...) {
  dots <- resolve_param_case0(
    dots = list(...),
    canonical = rlang::fn_fmls_names(),
    env = rlang::current_env()
  )
  list(a = a, dots = dots)
}

# `A` matches `a`; `a` becomes 4, `extra` is left over
f(A = 4, extra = 1) |> str()
} # }
```
