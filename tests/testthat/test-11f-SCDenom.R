# Tests for SCDenorm() (R/11f-SCDenom.R).
#
# Run independently with:
#   devtools::load_all()
#   testthat::test_file("tests/testthat/test-11f-SCDenom.R")

make_counts <- function() {
  matrix(
    c(1, 2, 0, 3, 0, 2, 4, 1, 3, 0, 1, 2, 2, 5, 1, 0),
    nrow = 4L,
    dimnames = list(
      paste0("gene", 1:4),
      paste0("cell", 1:4)
    )
  )
}

normalize_counts <- function(counts, base = exp(1), cont = 1, scale = 1e4) {
  scaled <- sweep(counts, 2L, colSums(counts), "/") * scale + cont
  if (identical(base, "none")) {
    return(scaled)
  }
  log(scaled, base = base)
}

describe("SCDenorm - denormalization", {
  it("recovers a sparse genes-by-cells matrix and its dimnames", {
    counts <- make_counts()
    normalized <- Matrix::Matrix(normalize_counts(counts), sparse = TRUE)

    result <- SCDenorm(
      normalized,
      base = exp(1),
      cont = 1,
      verbose = FALSE
    )

    expect_s4_class(result, "dgCMatrix")
    expect_equal(as.matrix(result), counts)
    expect_identical(dimnames(result), dimnames(counts))
  })

  it("supports a dense cells-by-genes matrix", {
    counts <- make_counts()
    normalized <- t(normalize_counts(counts))

    result <- SCDenorm(
      normalized,
      gxc = FALSE,
      base = exp(1),
      cont = 1,
      verbose = FALSE
    )

    expect_s4_class(result, "dgCMatrix")
    expect_equal(as.matrix(result), t(counts))
    expect_identical(dimnames(result), dimnames(normalized))
  })

  it("finds a non-default log base among the standard candidates", {
    counts <- make_counts()
    normalized <- normalize_counts(counts, base = 2, scale = 1000)

    result <- SCDenorm(
      normalized,
      base = NULL,
      cont = NULL,
      verbose = FALSE
    )

    expect_equal(as.matrix(result), counts)
  })

  it("reverses scaling without a log transformation", {
    counts <- make_counts()
    normalized <- normalize_counts(
      counts,
      base = "none",
      cont = 0,
      scale = 100
    )

    result <- SCDenorm(
      normalized,
      base = "none",
      cont = 0,
      verbose = FALSE
    )

    expect_equal(as.matrix(result), counts)
  })

  it("supports regression-based scaling-factor estimation", {
    counts <- matrix(
      c(
        1,
        2,
        3,
        0,
        0,
        1,
        2,
        3,
        2,
        0,
        1,
        3
      ),
      nrow = 4L
    )
    normalized <- normalize_counts(counts)

    result <- SCDenorm(
      normalized,
      base = exp(1),
      cont = 1,
      method = "Reg",
      verbose = FALSE
    )

    expect_equal(as.matrix(result), counts)
  })

  it("can return unrounded values", {
    counts <- make_counts()
    normalized <- normalize_counts(counts)

    result <- SCDenorm(
      normalized,
      base = exp(1),
      cont = 1,
      rint = FALSE,
      verbose = FALSE
    )

    expect_equal(as.matrix(result), counts, tolerance = 1e-8)
    expect_false(all(as.matrix(result) == round(as.matrix(result))))
  })

  it("rounds values to half precision before finding repeated values", {
    normalized <- matrix(
      c(10.00001, 10, 20, 20, 30),
      ncol = 1L,
      dimnames = list(paste0("gene", 1:5), "cell1")
    )

    expect_warning(
      without_float16 <- SCDenorm(
        normalized,
        base = "none",
        cont = 0,
        verbose = FALSE
      ),
      "Denormalization has failed"
    )
    expect_identical(without_float16, normalized)

    with_float16 <- SCDenorm(
      normalized,
      base = "none",
      cont = 0,
      float16 = TRUE,
      verbose = FALSE
    )
    expect_equal(unname(as.matrix(with_float16)[, 1L]), c(1, 1, 2, 2, 3))
  })
})

describe("SCDenorm - automatic base detection", {
  it("fits base and constant by optimization", {
    counts <- make_counts()
    normalized <- normalize_counts(counts, base = 3, cont = 1)

    result <- SCDenorm(
      normalized,
      base = "auto",
      cont = NULL,
      verbose = FALSE
    )

    expect_equal(as.matrix(result), counts)
  })

  it("falls back to optimization when no standard base matches", {
    counts <- make_counts()
    normalized <- normalize_counts(counts, base = 3, cont = 1)

    result <- SCDenorm(
      normalized,
      base = NULL,
      cont = NULL,
      verbose = FALSE
    )

    expect_equal(as.matrix(result), counts)
  })

  it("aborts when automatic detection has no usable cell", {
    normalized <- matrix(0, nrow = 3L, ncol = 2L)

    expect_error(
      SCDenorm(normalized, base = "auto", verbose = FALSE),
      "no cell has two distinct non-zero values"
    )
  })
})

describe("SCDenorm - groups and failed cells", {
  it("denormalizes groups separately and restores the original cell order", {
    counts <- make_counts()
    normalized <- normalize_counts(counts)
    groups <- c("batch2", "batch1", "batch2", "batch1")

    result <- SCDenorm(
      normalized,
      base = exp(1),
      cont = 1,
      by = groups,
      verbose = FALSE
    )

    expect_equal(as.matrix(result), counts)
    expect_identical(colnames(result), colnames(counts))
  })

  it("drops failed cells and preserves their names when keeping them", {
    counts <- matrix(c(1, 2, 3, 2, 2, 2), nrow = 3L)
    normalized <- normalize_counts(counts)
    colnames(normalized) <- c("valid", "failed")

    expect_warning(
      dropped <- SCDenorm(
        normalized,
        base = exp(1),
        cont = 1,
        drop_failed = TRUE,
        verbose = FALSE
      ),
      "1 cell(s) failed to denormalize and were removed",
      fixed = TRUE
    )
    expect_equal(dim(dropped), c(3L, 1L))
    expect_identical(colnames(dropped), "valid")
    expect_equal(as.matrix(dropped)[, 1L], counts[, 1L])

    expect_warning(
      kept <- SCDenorm(
        normalized,
        base = exp(1),
        cont = 1,
        drop_failed = FALSE,
        verbose = FALSE
      ),
      "1 cell(s) failed to denormalize and were kept unchanged",
      fixed = TRUE
    )
    expect_equal(unname(as.matrix(kept)[, 1L]), counts[, 1L])
    expect_equal(unname(as.matrix(kept)[, 2L]), normalized[, 2L])
    expect_identical(colnames(kept), colnames(normalized))
  })

  it("returns the original input when no base can be selected", {
    normalized <- matrix(1, nrow = 3L, ncol = 2L)

    expect_warning(
      result <- SCDenorm(
        normalized,
        base = exp(1),
        cont = 1,
        verbose = FALSE
      ),
      "Denormalization has failed. Returning the original data.",
      fixed = TRUE
    )
    expect_identical(result, normalized)
  })
})

describe("SCDenorm - argument validation and reporting", {
  it("rejects non-matrix input", {
    expect_error(
      SCDenorm(1:4, verbose = FALSE),
      "`x` must be a matrix-like object",
      fixed = TRUE
    )
  })

  it("rejects invalid bases and methods", {
    normalized <- normalize_counts(make_counts())

    expect_error(
      SCDenorm(normalized, base = 1, verbose = FALSE),
      '`base` must be NULL, "auto", "none" or a number > 1',
      fixed = TRUE
    )
    expect_error(
      SCDenorm(normalized, base = "invalid", verbose = FALSE),
      '`base` must be NULL, "auto", "none" or a number > 1',
      fixed = TRUE
    )
    expect_error(
      SCDenorm(normalized, method = "invalid", verbose = FALSE),
      "`method` must be one of"
    )
  })

  it("requires one group label per cell", {
    normalized <- normalize_counts(make_counts())

    expect_error(
      SCDenorm(normalized, by = c("a", "b"), verbose = FALSE),
      "`by` must be length 4",
      fixed = TRUE
    )
    expect_error(
      SCDenorm(t(normalized), gxc = FALSE, by = c("a", "b"), verbose = FALSE),
      "`by` must be length 4",
      fixed = TRUE
    )
  })

  it("reports dimensions when verbose and stays silent otherwise", {
    normalized <- normalize_counts(make_counts())

    expect_message(
      SCDenorm(
        normalized,
        base = exp(1),
        cont = 1,
        verbose = TRUE
      ),
      "dimensions of this data are 4"
    )
    expect_no_message(
      SCDenorm(
        normalized,
        base = exp(1),
        cont = 1,
        verbose = FALSE
      )
    )
  })
})

describe("SCDenorm - optimized execution", {
  it("keeps sparse AnnData output order and agrees across thread counts", {
    counts <- make_counts()
    normalized <- Matrix::t(Matrix::Matrix(
      normalize_counts(counts),
      sparse = TRUE
    ))
    groups <- c("batch2", "batch1", "batch2", "batch1")

    serial <- SCDenorm(
      normalized,
      gxc = FALSE,
      base = exp(1),
      cont = 1,
      by = groups,
      nthreads = 1L,
      verbose = FALSE
    )
    parallel <- SCDenorm(
      normalized,
      gxc = FALSE,
      base = exp(1),
      cont = 1,
      by = groups,
      nthreads = 4L,
      verbose = FALSE
    )

    expect_s4_class(serial, "dgCMatrix")
    expect_equal(as.matrix(serial), t(counts))
    expect_identical(dimnames(serial), dimnames(normalized))
    expect_identical(serial, parallel)
  })

  it("selects parameters independently for groups with different transforms", {
    counts <- make_counts()
    normalized <- cbind(
      normalize_counts(counts[, 1:2], base = exp(1), cont = 1, scale = 1e4),
      normalize_counts(counts[, 3:4], base = 2, cont = 1, scale = 1000)
    )
    colnames(normalized) <- colnames(counts)

    result <- SCDenorm(
      normalized,
      base = NULL,
      cont = NULL,
      by = c("a", "a", "b", "b"),
      nthreads = 2L,
      verbose = FALSE
    )

    expect_equal(as.matrix(result), counts)
  })

  it("uses multi-cell voting instead of rejecting an atypical first cell", {
    counts <- make_counts()
    normalized <- cbind(
      matrix(log(2), nrow = nrow(counts), ncol = 1L),
      normalize_counts(counts)
    )

    expect_warning(
      result <- SCDenorm(
        normalized,
        base = exp(1),
        cont = 1,
        drop_failed = FALSE,
        verbose = FALSE
      ),
      "1 cell(s) failed to denormalize",
      fixed = TRUE
    )

    expect_equal(as.matrix(result)[, -1L], counts)
    expect_equal(unname(as.matrix(result)[, 1L]), rep(log(2), nrow(counts)))
  })

  it("uses the optimized base 2 and base 10 inverse-log paths", {
    counts <- make_counts()
    for (b in c(2, 10)) {
      normalized <- normalize_counts(counts, base = b)
      result <- SCDenorm(
        normalized,
        base = b,
        cont = 1,
        nthreads = 2L,
        verbose = FALSE
      )
      expect_equal(as.matrix(result), counts)
    }
  })

  it("keeps the original values of a group whose parameters cannot be selected", {
    counts <- make_counts()
    normalized <- cbind(normalize_counts(counts[, 1:2]), matrix(1, nrow = 4L, ncol = 2L))
    groups <- c("good", "good", "bad", "bad")

    expect_warning(
      result <- SCDenorm(
        normalized,
        base = exp(1),
        cont = 1,
        by = groups,
        verbose = FALSE
      ),
      "failed for group bad",
      fixed = TRUE
    )

    expect_equal(as.matrix(result)[, 1:2], counts[, 1:2])
    expect_equal(as.matrix(result)[, 3:4], normalized[, 3:4])
  })

  it("validates the thread count", {
    normalized <- normalize_counts(make_counts())
    for (threads in list(0L, -1L, 1.5, NA_integer_, c(1L, 2L))) {
      expect_error(
        SCDenorm(normalized, nthreads = threads, verbose = FALSE),
        "`nthreads` must be a positive integer",
        fixed = TRUE
      )
    }
  })
})
