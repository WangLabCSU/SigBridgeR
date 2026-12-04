# Tests for src/resolve_param_case.cpp — resolve_param_case0(), exercised
# through its R (Rcpp-exported) interface.
#
# Run independently with:
#   devtools::load_all()
#   testthat::test_file("tests/testthat/test-resolve_param_case0_cpp.R")

# Helper: a function with non-list formals that resolves case-variant `...`
resolve_f <- function(a = 3, b = "x", ...) {
  dots <- resolve_param_case0(
    dots = list(...),
    canonical = rlang::fn_fmls_names(),
    env = rlang::current_env()
  )
  list(a = a, b = b, dots = dots)
}

# ---- basic case-insensitive overwrite ---------------------------------------

describe("resolve_param_case0 - case-insensitive overwrite", {
  it("overwrites a scalar formal via a case variant", {
    res <- resolve_f(A = 4)
    expect_identical(res$a, 4)
    expect_identical(res$b, "x")
    expect_length(res$dots, 0)
  })

  it("overwrites several formals at once", {
    res <- resolve_f(A = 4, B = "y")
    expect_identical(res$a, 4)
    expect_identical(res$b, "y")
  })

  it("accepts values of any type without merging", {
    vec <- c(1, 2, 3)
    fun <- function(x) x + 1
    lst <- list(MaxIter = 10)
    res <- resolve_f(A = vec, B = fun)
    expect_identical(res$a, vec)
    expect_identical(res$b, fun)

    # list values are assigned as is: no merge, no inner-name lowercasing
    g <- function(alpha = list(x = 1), ...) {
      dots <- resolve_param_case0(
        list(...),
        rlang::fn_fmls_names(),
        rlang::current_env()
      )
      list(alpha = alpha, dots = dots)
    }
    res <- g(Alpha = lst)
    expect_identical(res$alpha, lst)
  })

  it("assigns NULL without deleting the parameter", {
    res <- resolve_f(A = NULL)
    expect_null(res$a)
  })

  it("overrides an explicitly supplied formal value", {
    # `a = 2` binds to the formal; `A = 1` goes to `...` and overwrites it
    res <- resolve_f(a = 2, A = 1)
    expect_identical(res$a, 1)
    expect_length(res$dots, 0)
  })
})

# ---- matching rules ----------------------------------------------------------

describe("resolve_param_case0 - matching rules", {
  it("is exact apart from case: foo_bar does not match foo-bar", {
    env <- new.env(parent = emptyenv())
    env$foo_bar <- 1
    dots <- list(`foo-bar` = 2)
    out <- resolve_param_case0(dots, "foo_bar", env)
    expect_identical(out, dots)
    expect_identical(env$foo_bar, 1)
  })

  it("lowercases ASCII range only", {
    env <- new.env(parent = emptyenv())
    env[["\u00e4"]] <- 1 # ä
    dots <- list()
    dots[["\u00c4"]] <- 2 # Ä: not an ASCII case variant of ä
    out <- resolve_param_case0(dots, "\u00e4", env)
    expect_identical(out, dots)
    expect_identical(env[["\u00e4"]], 1)
  })

  it("first canonical wins when names differ only in case", {
    env <- new.env(parent = emptyenv())
    env$a <- 1
    env$A <- 100
    out <- resolve_param_case0(list(a = 5), c("a", "A"), env)
    expect_length(out, 0)
    expect_identical(env$a, 5)
    expect_identical(env$A, 100)
  })

  it("last supplied match wins for the same canonical", {
    env <- new.env(parent = emptyenv())
    env$a <- 0
    out <- resolve_param_case0(list(A = 1, a = 2), "a", env)
    expect_length(out, 0)
    expect_identical(env$a, 2)
  })

  it("does not force the promise of the canonical parameter", {
    env <- new.env(parent = emptyenv())
    delayedAssign("a", stop("promise must not be forced"), assign.env = env)
    expect_silent(out <- resolve_param_case0(list(A = 4), "a", env))
    expect_length(out, 0)
    expect_identical(env$a, 4)
  })
})

# ---- unmatched elements are returned unchanged -------------------------------

describe("resolve_param_case0 - leftovers", {
  it("keeps unmatched names in original order", {
    res <- resolve_f(Z = 9, A = 4, y = "keep")
    expect_identical(res$a, 4)
    expect_identical(res$dots, list(Z = 9, y = "keep"))
  })

  it("never matches unnamed elements", {
    env <- new.env(parent = emptyenv())
    env$a <- 0
    dots <- list(1, a = 2, 3)
    out <- resolve_param_case0(dots, "a", env)
    expect_identical(env$a, 2)
    expect_identical(out, structure(list(1, 3), names = c("", "")))
  })

  it("never matches NA or empty names", {
    env <- new.env(parent = emptyenv())
    env$a <- 0
    dots <- list(1, 2, A = 3)
    names(dots) <- c(NA, "", "A")
    out <- resolve_param_case0(dots, "a", env)
    expect_identical(env$a, 3)
    expect_identical(names(out), c(NA, ""))
    expect_identical(unname(out), list(1, 2))
  })

  it("returns dots as is when it has no names at all", {
    env <- new.env(parent = emptyenv())
    env$a <- 0
    dots <- list(1, "x", NULL)
    expect_identical(resolve_param_case0(dots, "a", env), dots)
    expect_identical(env$a, 0)
  })

  it("returns dots as is when nothing matches", {
    env <- new.env(parent = emptyenv())
    env$a <- 0
    dots <- list(Z = 9, y = "keep")
    expect_identical(resolve_param_case0(dots, "a", env), dots)
    expect_identical(env$a, 0)
  })

  it("handles empty dots and empty canonical", {
    env <- new.env(parent = emptyenv())
    expect_identical(resolve_param_case0(list(), "a", env), list())
    dots <- list(A = 1)
    expect_identical(
      resolve_param_case0(dots, character(0), env),
      dots
    )
  })

  it("returns a named list of length zero when everything matched", {
    res <- resolve_f(A = 4, B = "y")
    expect_identical(res$dots, structure(list(), names = character(0)))
  })
})
