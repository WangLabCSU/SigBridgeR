#' Recover a raw count matrix from a log-normalized one
#'
#' Reverses the log transformation and the
#' total-count scaling cell by cell, by finding the per-cell scaling factor
#' from the smallest distinct values of each cell.
#'
#' @param x A matrix understood by `beachmat` (e.g. `dgCMatrix`,
#'   `DelayedMatrix`, base matrix). For Seurat use the log-normalized
#'   `data` layer, not the z-scored `scale.data`.
#' @param gxc `TRUE` if `x` is genes x cells (Seurat layout, cells are
#'   columns); `FALSE` if cells are rows (Anndata layout).
#' @param base Log base. `NULL` tries `e`, no-log, 2, 10 by voting over up to
#'   100 non-empty cells per group and falls back to `"auto"`. `"auto"` fits
#'   base and constant by optimization. `"none"` means no log transformation.
#'   A number gives the base explicitly.
#' @param cont Constant added after scaling. `NULL` tries
#'   `c(1, 0.1, 0.01, 0.001, 0)`.
#' @param rint Round the result to the nearest integer.
#' @param method `"Top2"` or `"Reg"`.
#' @param float16 Round values to half precision before comparing them, to
#'   avoid floating point noise.
#' @param cutoff Mean allowed deviation from integers.
#' @param by Optional vector of length `n_cells` (e.g. `seu$orig.ident`);
#'   each group is denormalized separately.
#' @param drop_failed Drop cells whose scaling factor cannot be found
#'   (`TRUE`) or keep them unchanged (`FALSE`).
#' @param verbose Defaults to `getOption("verbose")` (TRUE).
#' @param nthreads Number of worker threads for cell-wise extraction and
#'   denormalization. Defaults to `getFuncOption("nthreads")`.
#' @param seed Defaults to `123L``
#'
#' @return A `dgCMatrix` with the same orientation and dimnames as `x`
#'   (minus dropped cells).
#'
#' @references
#' Yin Huang, Anna Vathrakokoili Pournara, Ying Ao, Ziliang Huang, Hui Zhang, Yongjian Zhang, Sheng Liu, Alvis Brazma, Irene Papatheodorou, Xinlu Yang, Ming Shi, Zhichao Miao, scDenorm: a denormalization tool for integrating single-cell transcriptomics data, GigaScience, Volume 15, 2026, giag032, https://doi.org/10.1093/gigascience/giag032
#'
#' @examples
#' # Simulate raw counts (200 genes x 50 cells) and log-normalize them
#' # the way Seurat::NormalizeData() does: log1p(counts / lib_size * 1e4)
#' set.seed(123)
#' counts <- matrix(
#'   rpois(200 * 50, lambda = 3),
#'   nrow = 200,
#'   dimnames = list(paste0("Gene", 1:200), paste0("Cell", 1:50))
#' )
#' normalized <- log1p(sweep(counts, 2, colSums(counts), "/") * 1e4)
#' normalized <- Matrix::Matrix(normalized, sparse = TRUE)
#'
#' # Recover the raw counts (natural log, constant 1)
#' recovered <- SCDenorm(normalized, base = exp(1), cont = 1, verbose = FALSE)
#' class(recovered)
#' all.equal(as.matrix(recovered), counts)
#' IsCountsMatrix(recovered)
#'
#' # Let SCDenorm try the standard bases (e, none, 2, 10) itself
#' recovered <- SCDenorm(normalized, verbose = FALSE)
#'
#' # Fit base and constant by optimization when no standard base matches
#' recovered <- SCDenorm(normalized, base = "auto", cont = NULL, verbose = FALSE)
#'
#' # Denormalize each sample separately with `by`
#' grp <- rep(c("sample1", "sample2"), length.out = ncol(normalized))
#' recovered <- SCDenorm(normalized, by = grp, verbose = FALSE)
#' dim(recovered)
#'
#' # AnnData layout (cells are rows): set gxc = FALSE
#' recovered <- SCDenorm(
#'   Matrix::t(normalized),
#'   gxc = FALSE, base = exp(1), cont = 1, verbose = FALSE
#' )
#' dim(recovered)  # 50 cells x 200 genes, same orientation as the input
#'
#'
#' @export
SCDenorm <- function(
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
) {
  set.seed(seed)
  method <- rlang::arg_match(method, c("Top2", "Reg"))
  reg <- identical(method, "Reg")

  if (!is_2d(x)) {
    Abort("`x` must be a matrix-like object.")
  }
  if (
    !is.null(base) &&
      !identical(base, "auto") &&
      !identical(base, "none") &&
      !(is.numeric(base) && length(base) == 1L && base > 1L)
  ) {
    Abort('`base` must be NULL, "auto", "none" or a number > 1.', "Current value: {base}")
  }
  if (
    !is.numeric(nthreads) ||
      length(nthreads) != 1L ||
      is.na(nthreads) ||
      nthreads < 1L ||
      nthreads != trunc(nthreads)
  ) {
    Abort("`nthreads` must be a positive integer.")
  }
  nthreads <- as.integer(nthreads)

  n_col <- ncol(x)
  n_row <- nrow(x)
  n_cell <- if (gxc) n_col else n_row
  if (verbose) {
    ts_cli$cli_alert_info(
      "The dimensions of this data are {n_row} \u00d7 {n_col}"
    )
  }

  if (is.null(by)) {
    group_id <- rep.int(1L, n_cell)
    group_names <- NULL
  } else {
    if (length(by) != n_cell) {
      Abort("`by` must be length {.val {n_cell}}.")
    }
    group_names <- unique(by)
    group_id <- match(by, group_names)
  }
  n_groups <- if (is.null(group_names)) 1L else length(group_names)

  fit_auto <- identical(base, "auto")
  bases <- if (fit_auto) {
    numeric()
  } else if (is.null(base)) {
    c(exp(1L), 0L, 2L, 10L)
  } else if (identical(base, "none")) {
    0L
  } else {
    base
  }
  conts <- if (fit_auto) {
    numeric()
  } else if (is.null(cont)) {
    c(1L, 0.1, 0.01, 0.001, 0L)
  } else {
    cont
  }
  if (is.null(base) && verbose) {
    ts_cli$cli_alert_info("Selecting base by voting over up to 100 cells per group")
  }

  ptr <- beachmat::initializeCpp(x)
  nnz_hint <- if (inherits(x, "sparseMatrix")) length(x@x) else 0
  res <- denormalize_cpp(
    ptr,
    gxc,
    group_id,
    bases,
    conts,
    fit_auto,
    is.null(base),
    function(ys) auto_detect(ys, verbose),
    cutoff,
    reg,
    float16,
    rint,
    drop_failed,
    nthreads,
    nnz_hint
  )

  failed_groups <- which(!is.finite(res$selection[, 1L]))
  for (g in failed_groups) {
    if (n_groups == 1L) {
      rlang::warn("Denormalization has failed. Returning the original data.")
    } else {
      rlang::warn(sprintf(
        "Denormalization has failed for group %s. Returning its original data.",
        format(group_names[g])
      ))
    }
  }
  if (isTRUE(res$global_failure)) {
    return(x)
  }

  if (verbose) {
    for (g in seq_len(n_groups)) {
      if (!is.finite(res$selection[g, 1L])) {
        next
      }
      ts_cli$cli_alert_info(sprintf(
        "%sbase = {.val %s}, cont = {.val %s}",
        if (n_groups > 1L) sprintf("Group %s: ", format(group_names[g])) else "Denormalizing: ",
        if (res$selection[g, 1L] > 0L) format(res$selection[g, 1L]) else "none",
        format(res$selection[g, 2L])
      ))
    }
  }

  ok <- if (drop_failed) res$success else rep(TRUE, n_cell)
  n_fail <- sum(!res$success)
  if (n_fail > 0L) {
    rlang::warn(
      sprintf(
        "%d cell(s) failed to denormalize and were %s.",
        n_fail,
        if (drop_failed) "removed" else "kept unchanged"
      )
    )
    if (verbose) {
      nm <- if (gxc) colnames(x) else rownames(x)
      ts_cli$cli_alert_info(sprintf(
        "Failed cells: {.val %s}",
        toString(if (is.null(nm)) which(!res$success) else nm[!res$success])
      ))
    }
  }

  cn <- if (gxc) colnames(x) else rownames(x)
  fn <- if (gxc) rownames(x) else colnames(x)
  if (!is.null(cn)) {
    cn <- cn[ok]
  }
  n_feat <- if (gxc) nrow(x) else ncol(x)

  mat <- methods::new(
    Class = "dgCMatrix",
    i = res$i,
    p = res$p,
    x = res$x,
    Dim = c(n_feat, res$n_out),
    Dimnames = list(fn, cn)
  )
  if (!gxc) {
    mat <- Matrix::t(mat)
  }
  mat
}

# ---- internals --------------------------------------------------------------

# Fit (base, cont) on two-value summaries extracted by denormalize_cpp().
auto_detect <- function(ys, verbose) {
  if (nrow(ys) < 1L) {
    Abort("Cannot auto-detect the base: no cell has two distinct non-zero values.")
  }

  fit <- stats::optim(
    par = c(20L, 1L),
    function(p) sum((p[1L]^ys[, 2L] - 2L * p[1L]^ys[, 1L] + p[2L])^2L),
    method = "L-BFGS-B",
    lower = c(2L, 1e-6),
    upper = c(Inf, Inf),
    control = list(factr = 1e-6 / .Machine$double.eps)
  )
  if (verbose) {
    ts_cli$cli_alert_info(sprintf(
      "auto_detect: base = {.val %s}, cont = {.val %s}, value = {.val %s}",
      format(fit$par[1L]),
      format(fit$par[2L]),
      format(fit$value)
    ))
  }
  fit$par
}
