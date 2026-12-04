// [[Rcpp::plugins(cpp17)]]
// [[Rcpp::depends(Rcpp, assorthead, beachmat)]]
#include "Rtatami.h"
#include <Rcpp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace {

using Mat = tatami::Matrix<double, int>;

std::shared_ptr<const Mat> get_matrix(SEXP x) {
  Rtatami::BoundNumericPointer p(x);
  return p->ptr;
}

std::shared_ptr<const Mat> prepare_matrix(SEXP x, bool by_col, int nthreads) {
  auto mat = get_matrix(x);
  if (!by_col && mat->is_sparse() && !mat->prefer_rows()) {
    // CSC row extraction repeatedly scans the secondary dimension. Pay one
    // O(nnz) conversion cost instead, without materializing an R transpose.
    mat =
        tatami::convert_to_compressed_sparse(mat.get(), true, false, nthreads);
  }
  return mat;
}

struct Cell {
  std::vector<double> v; // non-zero values in original feature order
  std::vector<int> idx;  // feature indices
  int n = 0;
};

// Sparse reader over cells (columns if by_col, rows otherwise).
class Reader {
public:
  Reader(SEXP x, bool by_col) : Reader(prepare_matrix(x, by_col, 1), by_col) {}

  Reader(std::shared_ptr<const Mat> mat, bool by_col) : mat_(std::move(mat)) {
    n_cell_ = by_col ? mat_->ncol() : mat_->nrow();
    n_feat_ = by_col ? mat_->nrow() : mat_->ncol();
    tatami::Options opt;
    ext_ = by_col ? mat_->sparse_column(opt) : mat_->sparse_row(opt);
  }

  int n_cell() const { return n_cell_; }
  int n_feat() const { return n_feat_; }

  // Extract directly into reusable cell buffers and compact explicit zeros in
  // place. This avoids the previous buffer-to-Cell copy on every cell.
  void fetch(int k, Cell &c) {
    if (static_cast<int>(c.v.size()) != n_feat_) {
      c.v.resize(n_feat_);
      c.idx.resize(n_feat_);
    }
    auto r = ext_->fetch(k, c.v.data(), c.idx.data());
    int kept = 0;
    for (int j = 0; j < r.number; ++j) {
      const double val = r.value[j];
      if (val != 0) {
        c.v[kept] = val;
        c.idx[kept] = r.index[j];
        ++kept;
      }
    }
    c.n = kept;
  }

private:
  std::shared_ptr<const Mat> mat_;
  int n_cell_, n_feat_;
  std::unique_ptr<tatami::MyopicSparseExtractor<double, int>> ext_;
};

struct Uniq {
  std::vector<double> val; // ascending unique values
  std::vector<int> cnt;
};

// Equivalent of pd.Series(x).value_counts().sort_index().
void unique_counts(std::vector<double> &x, Uniq &u) {
  std::sort(x.begin(), x.end());
  u.val.clear();
  u.cnt.clear();
  for (double v : x) {
    if (!u.val.empty() && u.val.back() == v) {
      ++u.cnt.back();
    } else {
      u.val.push_back(v);
      u.cnt.push_back(1);
    }
  }
}

// Emulates numpy float16 rounding (11 significant bits).
inline double to_half(double v) {
  if (v == 0 || !std::isfinite(v))
    return v;
  int e;
  double m = std::frexp(v, &e);
  return std::ldexp(std::nearbyint(std::ldexp(m, 11)), e - 11);
}

// base <= 0 means "no log transformation".
inline double inv_log(double v, double base, double cont) {
  double out;
  if (base <= 0) {
    out = v;
  } else if (base == 2.7182818284590452354) {
    out = std::exp(v);
  } else if (base == 2) {
    out = std::exp2(v);
  } else if (base == 10) {
    out = std::exp(v * 2.3025850929940456840);
  } else {
    out = std::pow(base, v);
  }
  return out - cont;
}

inline double mean_int_dev(const std::vector<double> &xs, double s) {
  double acc = 0;
  for (double v : xs) {
    double r = v / s;
    acc += std::abs(r - std::nearbyint(r));
  }
  return acc / static_cast<double>(xs.size());
}

// x is modified (sorted). Returns false when the cell does not fit the
// assumption.
bool scale_factor(std::vector<double> &x, bool reg, double cutoff, bool f16,
                  double &s_out) {
  if (f16)
    for (auto &v : x)
      v = to_half(v);

  Uniq u;
  unique_counts(x, u);
  const size_t n = u.val.size();
  if (n < 2)
    return false; // only one value

  // The two smallest values must also be the two most frequent ones.
  const int c0 = u.cnt[0], c1 = u.cnt[1];
  if (c0 < c1)
    return false;
  for (size_t k = 2; k < n; ++k)
    if (u.cnt[k] > c1)
      return false;

  if (!reg) {
    const double xm = u.val[0];
    if (!(xm > 0) || !std::isfinite(xm))
      return false;
    if (mean_int_dev(u.val, xm) > cutoff)
      return false;
    s_out = 1.0 / xm;
    return true;
  }

  // Reg: least squares through the origin of y ~ c * s on the first i ranks.
  double s = NA_REAL;
  for (int i = 3; i < 10; ++i) {
    const size_t m = std::min<size_t>(i, n);
    double num = 0, den = 0;
    for (size_t k = 0; k < m; ++k) {
      const double c = static_cast<double>(k + 1);
      num += c * u.val[k];
      den += c * c;
    }
    s = num / den;
    double rss = 0;
    for (size_t k = 0; k < m; ++k) {
      const double d = static_cast<double>(k + 1) * s - u.val[k];
      rss += d * d;
    }
    if (rss < 1e-5 && s > 0 && mean_int_dev(u.val, s) < cutoff) {
      s_out = 1.0 / s;
      return true;
    }
  }
  // Fallback as in the Python code: judge by the last fit.
  if (!(s > 0) || !std::isfinite(s))
    return false;
  if (mean_int_dev(u.val, s) > cutoff)
    return false;
  s_out = 1.0 / s;
  return true;
}

// work retains inverse-log values in original feature order for output;
// sorted is the only copy modified by scale_factor().
bool cell_factor(const Cell &cell, double base, double cont, bool reg,
                 double cutoff, bool f16, std::vector<double> &work,
                 std::vector<double> &sorted, double &s) {
  work.resize(cell.n);
  sorted.resize(cell.n);
  for (int i = 0; i < cell.n; ++i) {
    const double t = inv_log(cell.v[i], base, cont);
    if (!std::isfinite(t))
      return false;
    work[i] = t;
  }
  std::copy(work.begin(), work.end(), sorted.begin());
  return scale_factor(sorted, reg, cutoff, f16, s);
}

bool in_group(const std::vector<int> &groups, int k, int group) {
  return groups.empty() || groups[k] == group + 1;
}

std::vector<std::pair<double, double>>
first_two_for_group(Reader &rd, const std::vector<int> &groups, int group,
                    int max_cells) {
  Cell cell;
  std::vector<double> sorted;
  Uniq u;
  std::vector<std::pair<double, double>> out;
  int seen = 0;
  for (int k = 0; k < rd.n_cell() && seen < max_cells; ++k) {
    if (!in_group(groups, k, group))
      continue;
    rd.fetch(k, cell);
    if (cell.n == 0)
      continue;
    ++seen;
    sorted.assign(cell.v.begin(), cell.v.begin() + cell.n);
    unique_counts(sorted, u);
    if (u.val.size() >= 2)
      out.emplace_back(u.val[0], u.val[1]);
  }
  return out;
}

Rcpp::NumericMatrix
wrap_first_two(const std::vector<std::pair<double, double>> &values) {
  Rcpp::NumericMatrix out(static_cast<int>(values.size()), 2);
  for (size_t i = 0; i < values.size(); ++i) {
    out(i, 0) = values[i].first;
    out(i, 1) = values[i].second;
  }
  return out;
}

struct Selection {
  double base = NA_REAL;
  double cont = NA_REAL;
  bool ok = false;
};

Selection select_base_for_group(Reader &rd, const std::vector<int> &groups,
                                int group, const std::vector<double> &bases,
                                const std::vector<double> &conts, double cutoff,
                                bool reg, bool f16, int max_cells = 100) {
  const int n_comb = static_cast<int>(bases.size() * conts.size());
  if (n_comb == 0)
    return Selection{};

  std::vector<int> votes(n_comb, 0);
  Cell cell;
  std::vector<double> work, sorted;
  int seen = 0;
  for (int k = 0; k < rd.n_cell() && seen < max_cells; ++k) {
    if (!in_group(groups, k, group))
      continue;
    rd.fetch(k, cell);
    if (cell.n == 0)
      continue;
    ++seen;
    int candidate = 0;
    for (double b : bases) {
      for (double c : conts) {
        double s;
        if (cell_factor(cell, b, c, reg, cutoff, f16, work, sorted, s))
          ++votes[candidate];
        ++candidate;
      }
    }
  }

  const auto best = std::max_element(votes.begin(), votes.end());
  if (best == votes.end() || *best == 0)
    return Selection{};
  const int index = static_cast<int>(best - votes.begin());
  const int n_cont = static_cast<int>(conts.size());
  return Selection{bases[index / n_cont], conts[index % n_cont], true};
}

Selection fit_base_for_group(Reader &rd, const std::vector<int> &groups,
                             int group, Rcpp::Function auto_fit) {
  const auto values = first_two_for_group(rd, groups, group, 100);
  Rcpp::NumericVector fit = auto_fit(wrap_first_two(values));
  if (fit.size() != 2 || !std::isfinite(fit[0]) || !std::isfinite(fit[1]))
    return Selection{};
  return Selection{fit[0], fit[1], true};
}

Rcpp::NumericMatrix wrap_selection(const std::vector<Selection> &selected) {
  Rcpp::NumericMatrix out(static_cast<int>(selected.size()), 2);
  for (size_t g = 0; g < selected.size(); ++g) {
    out(g, 0) = selected[g].base;
    out(g, 1) = selected[g].cont;
  }
  return out;
}

struct ThreadOutput {
  std::vector<double> x;
  std::vector<int> i, p;
};

Rcpp::List unscale_selected(std::shared_ptr<const Mat> mat, bool by_col,
                            const std::vector<int> &groups,
                            const std::vector<Selection> &selected,
                            double cutoff, bool reg, bool f16, bool rint,
                            bool drop, int nthreads, double nnz_hint) {
  const int n = by_col ? mat->ncol() : mat->nrow();
  // const int n_groups = static_cast<int>(selected.size());
  const int workers = std::max(1, std::min(nthreads, std::max(n, 1)));
  std::vector<ThreadOutput> chunks(workers);
  std::vector<std::uint8_t> ok(n, 1);

  Rcpp::checkUserInterrupt();
  const int used = tatami::parallelize(
      [&](int thread, int start, int length) {
        Reader rd(mat, by_col);
        Cell cell;
        std::vector<double> work, sorted;
        auto &out = chunks[thread];
        out.p.push_back(0);
        if (nnz_hint > 0) {
          const size_t reserve = static_cast<size_t>(
              std::ceil(nnz_hint / static_cast<double>(workers)));
          out.i.reserve(reserve);
          out.x.reserve(reserve);
        }

        for (int k = start, end = start + length; k < end; ++k) {
          rd.fetch(k, cell);
          const int group = groups.empty() ? 0 : groups[k] - 1;
          const Selection &sel = selected[group];
          double s = 1.0;
          const bool good =
              !sel.ok ||
              (cell.n > 0 && cell_factor(cell, sel.base, sel.cont, reg, cutoff,
                                         f16, work, sorted, s));
          ok[k] = good;
          if (!good && drop)
            continue;

          for (int j = 0; j < cell.n; ++j) {
            double val = cell.v[j];
            if (sel.ok && good) {
              val = s * work[j];
              if (rint)
                val = std::nearbyint(val);
            }
            if (val != 0) {
              out.i.push_back(cell.idx[j]);
              out.x.push_back(val);
            }
          }
          out.p.push_back(static_cast<int>(out.i.size()));
        }
      },
      n, workers);
  Rcpp::checkUserInterrupt();

  size_t total = 0;
  for (int t = 0; t < used; ++t)
    total += chunks[t].i.size();

  std::vector<double> ox;
  std::vector<int> oi, p;
  ox.reserve(total);
  oi.reserve(total);
  p.reserve(static_cast<size_t>(n) + 1);
  p.push_back(0);
  int offset = 0;
  for (int t = 0; t < used; ++t) {
    const auto &chunk = chunks[t];
    for (size_t j = 1; j < chunk.p.size(); ++j)
      p.push_back(offset + chunk.p[j]);
    oi.insert(oi.end(), chunk.i.begin(), chunk.i.end());
    ox.insert(ox.end(), chunk.x.begin(), chunk.x.end());
    offset += static_cast<int>(chunk.i.size());
  }

  Rcpp::LogicalVector ok_out(n);
  for (int k = 0; k < n; ++k)
    ok_out[k] = ok[k];

  return Rcpp::List::create(
      Rcpp::Named("i") = Rcpp::wrap(oi), Rcpp::Named("p") = Rcpp::wrap(p),
      Rcpp::Named("x") = Rcpp::wrap(ox), Rcpp::Named("success") = ok_out,
      Rcpp::Named("n_out") = static_cast<int>(p.size()) - 1);
}

} // namespace

// [[Rcpp::export(rng=false)]]
SEXP setup_parallel_executor(SEXP executor) {
  Rtatami::set_executor(executor);
  return R_NilValue;
}

//' Two smallest unique non-zero values of the first `max_cells` non-empty cells
//' (for auto_detect).
//' @keywords internal
// [[Rcpp::export(rng=false)]]
Rcpp::NumericMatrix first_two_cpp(SEXP x, bool by_col, int max_cells = 100) {
  Reader rd(x, by_col);
  return wrap_first_two(first_two_for_group(rd, {}, 0, max_cells));
}

//' Select (base, cont) by voting over the first 100 non-empty cells.
//' Returns c(base, cont) or NA when no candidate succeeds.
//' @keywords internal
// [[Rcpp::export(rng=false)]]
Rcpp::NumericVector select_base_cpp(SEXP x, bool by_col,
                                    Rcpp::NumericVector bases,
                                    Rcpp::NumericVector conts, double cutoff,
                                    bool reg, bool f16) {
  Reader rd(x, by_col);
  const Selection sel = select_base_for_group(
      rd, {}, 0, Rcpp::as<std::vector<double>>(bases),
      Rcpp::as<std::vector<double>>(conts), cutoff, reg, f16);
  if (!sel.ok)
    return Rcpp::NumericVector::create(NA_REAL, NA_REAL);
  return Rcpp::NumericVector::create(sel.base, sel.cont);
}

//' Denormalize every cell. Returns the CSC/CSR-style triplet of the cell-major
//' result. This compatibility wrapper uses one group and one thread.
//' @keywords internal
// [[Rcpp::export(rng=false)]]
Rcpp::List unscale_cpp(SEXP x, bool by_col, double base, double cont,
                       double cutoff, bool reg, bool f16, bool rint,
                       bool drop) {
  auto mat = prepare_matrix(x, by_col, 1);
  return unscale_selected(mat, by_col, {}, {Selection{base, cont, true}},
                          cutoff, reg, f16, rint, drop, 1, 0);
}

//' Select parameters per group and denormalize in one C++ call. `auto_fit` is
//' called only for groups requiring optimization; all R callbacks finish before
//' the parallel section starts.
//' @keywords internal
// [[Rcpp::export(rng=false)]]
Rcpp::List denormalize_cpp(SEXP x, bool by_col, Rcpp::IntegerVector group_id,
                           Rcpp::NumericVector bases, Rcpp::NumericVector conts,
                           bool fit_auto, bool auto_fallback,
                           Rcpp::Function auto_fit, double cutoff, bool reg,
                           bool f16, bool rint, bool drop, int nthreads,
                           double nnz_hint) {
  if (nthreads < 1)
    Rcpp::stop("nthreads must be at least 1.");

  auto mat = prepare_matrix(x, by_col, nthreads);
  const int n = by_col ? mat->ncol() : mat->nrow();
  const std::vector<int> groups = Rcpp::as<std::vector<int>>(group_id);
  if (!groups.empty() && static_cast<int>(groups.size()) != n)
    Rcpp::stop("group_id must have one entry per cell.");
  const int n_groups =
      groups.empty() ? 1 : *std::max_element(groups.begin(), groups.end());
  for (int g : groups)
    if (g < 1)
      Rcpp::stop("group_id must contain positive 1-based IDs.");

  const std::vector<double> base_candidates =
      Rcpp::as<std::vector<double>>(bases);
  const std::vector<double> cont_candidates =
      Rcpp::as<std::vector<double>>(conts);
  std::vector<Selection> selected(n_groups);
  Reader rd(mat, by_col);
  for (int g = 0; g < n_groups; ++g) {
    if (!fit_auto)
      selected[g] = select_base_for_group(rd, groups, g, base_candidates,
                                          cont_candidates, cutoff, reg, f16);
    if (!selected[g].ok && (fit_auto || auto_fallback))
      selected[g] = fit_base_for_group(rd, groups, g, auto_fit);
  }

  Rcpp::NumericMatrix selection = wrap_selection(selected);
  if (n_groups == 1 && !selected[0].ok) {
    return Rcpp::List::create(Rcpp::Named("selection") = selection,
                              Rcpp::Named("global_failure") = true);
  }

  Rcpp::List out = unscale_selected(mat, by_col, groups, selected, cutoff, reg,
                                    f16, rint, drop, nthreads, nnz_hint);
  out["selection"] = selection;
  out["global_failure"] = false;
  return out;
}
