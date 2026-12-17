#ifndef INFERCSN_GREEDY_L0_H
#define INFERCSN_GREEDY_L0_H

#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <R_ext/RS.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

struct NetworkEdge {
  int regulator;
  int target;
  double weight;
};

struct TargetFit {
  std::vector<double> coefficient;
  double r2;
  double rss;
  double bic;
  std::vector<int> support;
  std::vector<double> support_inverse;

  TargetFit() : r2(0.0), rss(0.0), bic(std::numeric_limits<double>::infinity()) {}
};

struct LagBranch {
  std::vector<std::vector<int> > states;
  std::vector<double> transition_weight;
  int steps;
};

struct GramView {
  const double* data;
  int stride;
  const int* map;
  bool sym;

  GramView(const double* ptr, int p_stride, const int* cand_map = nullptr, bool exact_sym = false)
      : data(ptr), stride(p_stride), map(cand_map), sym(exact_sym) {}

  inline int global_idx(int i) const {
    return map ? map[i] : i;
  }

  inline const double* col_ptr(int j) const {
    return data + static_cast<size_t>(map ? map[j] : j) * stride;
  }

  inline double operator()(int i, int j) const {
    const int gi = map ? map[i] : i;
    const int gj = map ? map[j] : j;
    return data[static_cast<size_t>(gi) * stride + gj];
  }
};

struct GreedyWorkspace {
  std::vector<int> eligible;
  std::vector<int> g_elig;
  std::vector<int> selected;
  std::vector<int> best_path_selected;
  std::vector<int> current_support;
  std::vector<int> best_support;
  std::vector<int> trial_support;
  std::vector<int> active_list;
  std::vector<int> g_sub;
  std::vector<char> used_pos;
  std::vector<char> current_used;
  std::vector<char> outside_valid;
  std::vector<double> res_var;
  std::vector<double> res_cross;
  std::vector<double> diag_vals;
  std::vector<double> diag_active;
  std::vector<double> q_buf;
  std::vector<double> z_y;
  std::vector<double> w_buf;
  std::vector<double> current_beta;
  std::vector<double> current_lower;
  std::vector<double> best_beta;
  std::vector<double> current_inverse;
  std::vector<double> last_inverse;
  std::vector<double> active_projection;
  std::vector<double> outside_variance;
  std::vector<double> outside_cross;
  std::vector<double> selected_cross;
  std::vector<double> removal_sse;
  std::vector<double> removal_variance;
  std::vector<double> rhs_buf;
  std::vector<double> chol_z;
  std::vector<double> chol_linv;
  std::vector<double> work_lower;
};

[[maybe_unused]] static std::vector<int> lag_transition_key(
    const LagBranch& branch,
    int row
) {
  const std::vector<int>& source = branch.states[row];
  const std::vector<int>& destination = branch.states[row + branch.steps];
  std::vector<int> key;
  key.reserve(source.size() + destination.size() + 1);
  key.insert(key.end(), source.begin(), source.end());
  key.push_back(-1);
  key.insert(key.end(), destination.begin(), destination.end());
  return key;
}

static double list_numeric_or_default(const List& params, const char* name, double value) {
  if (!params.containsElementNamed(name)) {
    return value;
  }
  SEXP item = params[name];
  if (Rf_isNull(item)) {
    return value;
  }
  NumericVector x(item);
  if (x.size() == 0 || !R_finite(x[0])) {
    return value;
  }
  return x[0];
}

[[maybe_unused]] static int list_int_or_default(const List& params, const char* name, int value) {
  return static_cast<int>(list_numeric_or_default(params, name, static_cast<double>(value)));
}

[[maybe_unused]] static std::vector<char> gene_mask_from_param(
    const List& params,
    const char* name,
    const CharacterVector& gene_names,
    int p
) {
  std::vector<char> mask(p, 1);
  if (!params.containsElementNamed(name)) {
    return mask;
  }
  SEXP item = params[name];
  if (Rf_isNull(item)) {
    return mask;
  }
  CharacterVector requested(item);
  if (requested.size() == 0) {
    return mask;
  }

  std::map<std::string, int> index;
  for (int i = 0; i < p; ++i) {
    if (!CharacterVector::is_na(gene_names[i])) {
      index[as<std::string>(gene_names[i])] = i;
    }
  }

  std::vector<char> selected(p, 0);
  int selected_count = 0;
  for (int i = 0; i < requested.size(); ++i) {
    if (CharacterVector::is_na(requested[i])) {
      continue;
    }
    const std::string gene = as<std::string>(requested[i]);
    std::map<std::string, int>::const_iterator found = index.find(gene);
    if (found == index.end()) {
      continue;
    }
    if (!selected[found->second]) {
      selected[found->second] = 1;
      ++selected_count;
    }
  }
  return selected_count > 0 ? selected : mask;
}

[[maybe_unused]] static int effective_lag_steps(int state_count, double lag_fraction, int lag_steps) {
  if (state_count < 2) {
    return 0;
  }
  if (lag_steps > 0) {
    return std::min(lag_steps, state_count - 1);
  }
  int fraction_steps = 0;
  if (lag_fraction > 0.0 && R_finite(lag_fraction)) {
    fraction_steps = static_cast<int>(
      std::ceil(static_cast<double>(state_count) * lag_fraction)
    );
  }
  return std::min(std::max(1, fraction_steps), state_count - 1);
}

[[maybe_unused]] static std::vector<std::vector<int> > pseudotime_states(
    const NumericVector& pseudotime
) {
  std::vector<std::pair<double, int> > ordered;
  ordered.reserve(pseudotime.size());
  for (int i = 0; i < pseudotime.size(); ++i) {
    if (R_finite(pseudotime[i])) {
      ordered.push_back(std::make_pair(pseudotime[i], i));
    }
  }
  std::sort(
    ordered.begin(),
    ordered.end(),
    [](const std::pair<double, int>& left,
       const std::pair<double, int>& right) {
      if (left.first == right.first) {
        return left.second < right.second;
      }
      return left.first < right.first;
    }
  );

  std::vector<std::vector<int> > states;
  int i = 0;
  while (i < static_cast<int>(ordered.size())) {
    int j = i + 1;
    while (j < static_cast<int>(ordered.size()) &&
           ordered[j].first == ordered[i].first) {
      ++j;
    }
    std::vector<int> cells;
    cells.reserve(j - i);
    for (int pos = i; pos < j; ++pos) {
      cells.push_back(ordered[pos].second);
    }
    states.push_back(cells);
    i = j;
  }
  return states;
}

static bool solve_linear_system(
    std::vector<double> a,
    std::vector<double> b,
    int k,
    std::vector<double>& solution
) {
  solution.assign(k, 0.0);
  if (k <= 0) {
    return true;
  }
  double matrix_scale = 0.0;
  for (int i = 0; i < k; ++i) {
    matrix_scale = std::max(
      matrix_scale,
      std::fabs(a[static_cast<size_t>(i) * k + i])
    );
  }
  const double pivot_tolerance = 1e-10 * std::max(1.0, matrix_scale);
  for (int col = 0; col < k; ++col) {
    int pivot = col;
    double pivot_abs = std::fabs(a[static_cast<size_t>(col) * k + col]);
    for (int row = col + 1; row < k; ++row) {
      const double candidate = std::fabs(a[static_cast<size_t>(row) * k + col]);
      if (candidate > pivot_abs) {
        pivot = row;
        pivot_abs = candidate;
      }
    }
    if (pivot_abs <= pivot_tolerance) {
      return false;
    }
    if (pivot != col) {
      for (int j = col; j < k; ++j) {
        std::swap(a[static_cast<size_t>(col) * k + j], a[static_cast<size_t>(pivot) * k + j]);
      }
      std::swap(b[col], b[pivot]);
    }
    const double diag = a[static_cast<size_t>(col) * k + col];
    for (int row = col + 1; row < k; ++row) {
      const double factor = a[static_cast<size_t>(row) * k + col] / diag;
      if (factor == 0.0) {
        continue;
      }
      a[static_cast<size_t>(row) * k + col] = 0.0;
      for (int j = col + 1; j < k; ++j) {
        a[static_cast<size_t>(row) * k + j] -= factor * a[static_cast<size_t>(col) * k + j];
      }
      b[row] -= factor * b[col];
    }
  }
  for (int row = k - 1; row >= 0; --row) {
    double rhs = b[row];
    for (int col = row + 1; col < k; ++col) {
      rhs -= a[static_cast<size_t>(row) * k + col] * solution[col];
    }
    const double diag = a[static_cast<size_t>(row) * k + row];
    if (std::fabs(diag) <= pivot_tolerance) {
      return false;
    }
    solution[row] = rhs / diag;
  }
  return true;
}

static bool cholesky_factor_subset_view(
    const GramView& gram,
    const std::vector<int>& subset,
    std::vector<double>& lower
) {
  const int k = static_cast<int>(subset.size());
  lower.assign(static_cast<size_t>(k) * k, 0.0);
  if (k == 0) {
    return true;
  }
  double matrix_scale = 0.0;
  for (int i = 0; i < k; ++i) {
    matrix_scale = std::max(matrix_scale, std::fabs(gram(subset[i], subset[i])));
  }
  const double tol = 1e-10 * std::max(1.0, matrix_scale);
  for (int i = 0; i < k; ++i) {
    const int si = subset[i];
    const double* row_i = gram.sym ? gram.col_ptr(si) : nullptr;
    double* li = lower.data() + static_cast<size_t>(i) * k;
    for (int j = 0; j < i; ++j) {
      const double* lj = lower.data() + static_cast<size_t>(j) * k;
      double sum = row_i ? row_i[gram.global_idx(subset[j])] : gram(si, subset[j]);
      for (int m = 0; m < j; ++m) {
        sum -= li[m] * lj[m];
      }
      li[j] = sum / lj[j];
    }
    double diag = row_i ? row_i[gram.global_idx(si)] : gram(si, si);
    for (int m = 0; m < i; ++m) {
      diag -= li[m] * li[m];
    }
    if (!std::isfinite(diag) || diag <= tol) {
      return false;
    }
    li[i] = std::sqrt(diag);
  }
  return true;
}

static bool cholesky_solve_from_lower_ws(
    const std::vector<double>& lower,
    const std::vector<double>& rhs,
    int k,
    std::vector<double>& solution,
    std::vector<double>& z
) {
  solution.assign(k, 0.0);
  if (k == 0) {
    return true;
  }
  z.resize(k);
  for (int i = 0; i < k; ++i) {
    const double* li = lower.data() + static_cast<size_t>(i) * k;
    double sum = rhs[i];
    for (int j = 0; j < i; ++j) {
      sum -= li[j] * z[j];
    }
    z[i] = sum / li[i];
  }
  for (int i = k - 1; i >= 0; --i) {
    double sum = z[i];
    for (int j = i + 1; j < k; ++j) {
      sum -= lower[static_cast<size_t>(j) * k + i] * solution[j];
    }
    solution[i] = sum / lower[static_cast<size_t>(i) * k + i];
  }
  return true;
}

inline bool cholesky_solve_from_lower(
    const std::vector<double>& lower,
    const std::vector<double>& rhs,
    int k,
    std::vector<double>& solution
) {
  std::vector<double> z;
  return cholesky_solve_from_lower_ws(lower, rhs, k, solution, z);
}

static void cholesky_invert_from_lower_ws(
    const std::vector<double>& lower,
    int k,
    std::vector<double>& inverse,
    std::vector<double>& linv
) {
  inverse.assign(static_cast<size_t>(k) * k, 0.0);
  if (k == 0) {
    return;
  }
  linv.assign(static_cast<size_t>(k) * k, 0.0);
  for (int i = 0; i < k; ++i) {
    const double inv_diag = 1.0 / lower[static_cast<size_t>(i) * k + i];
    linv[static_cast<size_t>(i) * k + i] = inv_diag;
    const double* li = lower.data() + static_cast<size_t>(i) * k;
    for (int j = 0; j < i; ++j) {
      double sum = 0.0;
      for (int m = j; m < i; ++m) {
        sum -= li[m] * linv[static_cast<size_t>(m) * k + j];
      }
      linv[static_cast<size_t>(i) * k + j] = sum * inv_diag;
    }
  }
  for (int i = 0; i < k; ++i) {
    for (int j = 0; j <= i; ++j) {
      double sum = 0.0;
      for (int m = i; m < k; ++m) {
        sum += linv[static_cast<size_t>(m) * k + i] * linv[static_cast<size_t>(m) * k + j];
      }
      inverse[static_cast<size_t>(i) * k + j] = sum;
      inverse[static_cast<size_t>(j) * k + i] = sum;
    }
  }
}

static bool fit_subset_coefficients_view_ws(
    const GramView& gram,
    const std::vector<double>& xty,
    const std::vector<int>& subset,
    std::vector<double>& beta,
    GreedyWorkspace& ws,
    std::vector<double>* lower_out = nullptr
) {
  const int k = static_cast<int>(subset.size());
  if (k == 0) {
    beta.clear();
    if (lower_out) lower_out->clear();
    return true;
  }
  ws.rhs_buf.resize(k);
  for (int i = 0; i < k; ++i) {
    ws.rhs_buf[i] = xty[subset[i]];
  }
  if (cholesky_factor_subset_view(gram, subset, ws.work_lower)) {
    const bool ok = cholesky_solve_from_lower_ws(ws.work_lower, ws.rhs_buf, k, beta, ws.chol_z);
    if (ok && lower_out) {
      lower_out->swap(ws.work_lower);
    }
    return ok;
  }
  if (lower_out) lower_out->clear();
  std::vector<double> lhs(static_cast<size_t>(k) * k, 0.0);
  for (int i = 0; i < k; ++i) {
    for (int j = 0; j < k; ++j) {
      lhs[static_cast<size_t>(i) * k + j] = gram(subset[i], subset[j]);
    }
  }
  return solve_linear_system(std::move(lhs), ws.rhs_buf, k, beta);
}

static bool invert_subset_gram_spd_view(
    const GramView& gram,
    const std::vector<int>& subset,
    std::vector<double>& inverse
) {
  const int k = static_cast<int>(subset.size());
  if (k == 0) {
    inverse.clear();
    return true;
  }
  std::vector<double> lower;
  std::vector<double> linv;
  if (cholesky_factor_subset_view(gram, subset, lower)) {
    cholesky_invert_from_lower_ws(lower, k, inverse, linv);
    return true;
  }
  return false;
}

static bool invert_subset_gram_view(
    const GramView& gram,
    const std::vector<int>& subset,
    std::vector<double>& inverse
) {
  const int k = static_cast<int>(subset.size());
  inverse.assign(static_cast<size_t>(k) * k, 0.0);
  if (k == 0) {
    return true;
  }
  std::vector<double> work(static_cast<size_t>(k) * k, 0.0);
  std::vector<int> inverse_columns(k);
  double matrix_scale = 0.0;
  for (int row = 0; row < k; ++row) {
    inverse_columns[row] = row;
    for (int column = 0; column < k; ++column) {
      work[static_cast<size_t>(row) * k + column] = gram(subset[row], subset[column]);
    }
    inverse[static_cast<size_t>(row) * k + row] = 1.0;
    matrix_scale = std::max(matrix_scale, std::fabs(work[static_cast<size_t>(row) * k + row]));
  }
  const double pivot_tolerance = 1e-10 * std::max(1.0, matrix_scale);
  for (int column = 0; column < k; ++column) {
    int pivot = column;
    double pivot_abs = std::fabs(work[static_cast<size_t>(column) * k + column]);
    for (int row = column + 1; row < k; ++row) {
      const double candidate = std::fabs(work[static_cast<size_t>(row) * k + column]);
      if (candidate > pivot_abs) {
        pivot = row;
        pivot_abs = candidate;
      }
    }
    if (pivot_abs <= pivot_tolerance) {
      return false;
    }
    if (pivot != column) {
      std::swap(inverse_columns[column], inverse_columns[pivot]);
      for (int item = 0; item < k; ++item) {
        std::swap(work[static_cast<size_t>(column) * k + item], work[static_cast<size_t>(pivot) * k + item]);
        std::swap(inverse[static_cast<size_t>(column) * k + item], inverse[static_cast<size_t>(pivot) * k + item]);
      }
      for (int row = 0; row < k; ++row) {
        std::swap(inverse[static_cast<size_t>(row) * k + column], inverse[static_cast<size_t>(row) * k + pivot]);
      }
    }
    const double diagonal = work[static_cast<size_t>(column) * k + column];
    for (int item = column; item < k; ++item) {
      work[static_cast<size_t>(column) * k + item] /= diagonal;
    }
    for (int item = 0; item <= column; ++item) {
      inverse[static_cast<size_t>(column) * k + item] /= diagonal;
    }
    for (int row = 0; row < k; ++row) {
      if (row == column) continue;
      const double factor = work[static_cast<size_t>(row) * k + column];
      if (factor == 0.0) continue;
      for (int item = column; item < k; ++item) {
        work[static_cast<size_t>(row) * k + item] -= factor * work[static_cast<size_t>(column) * k + item];
      }
      for (int item = 0; item <= column; ++item) {
        inverse[static_cast<size_t>(row) * k + item] -= factor * inverse[static_cast<size_t>(column) * k + item];
      }
    }
  }
  std::vector<double> ordered_inverse(static_cast<size_t>(k) * k);
  for (int row = 0; row < k; ++row) {
    for (int column = 0; column < k; ++column) {
      ordered_inverse[static_cast<size_t>(row) * k + inverse_columns[column]] =
        inverse[static_cast<size_t>(row) * k + column];
    }
  }
  inverse.swap(ordered_inverse);
  return true;
}

inline bool invert_subset_gram(
    const std::vector<double>& gram,
    const std::vector<int>& subset,
    int p,
    std::vector<double>& inverse
) {
  return invert_subset_gram_view(GramView(gram.data(), p, nullptr, false), subset, inverse);
}

static void residual_candidate_statistics_view(
    const GramView& gram,
    const std::vector<double>& xty,
    const std::vector<int>& subset,
    const std::vector<double>& beta,
    const std::vector<double>& inverse,
    const std::vector<int>& active_list,
    GreedyWorkspace& ws
) {
  const int k = static_cast<int>(subset.size());
  const int m = static_cast<int>(active_list.size());
  ws.outside_variance.assign(m, 0.0);
  ws.outside_cross.assign(m, 0.0);
  ws.outside_valid.assign(m, 0);
  ws.diag_active.resize(m);
  if (m == 0) {
    ws.active_projection.clear();
    return;
  }

  if (k == 0) {
    ws.active_projection.clear();
    for (int pos = 0; pos < m; ++pos) {
      const int regulator = active_list[pos];
      const double diag = gram(regulator, regulator);
      ws.diag_active[pos] = diag;
      const double variance_tolerance = 1e-10 * std::max(1.0, std::fabs(diag));
      ws.outside_variance[pos] = diag;
      ws.outside_cross[pos] = xty[regulator];
      if (diag > variance_tolerance && R_finite(diag)) {
        ws.outside_valid[pos] = 1;
      }
    }
    return;
  }

  ws.g_sub.resize(k);
  for (int row = 0; row < k; ++row) {
    ws.g_sub[row] = gram.global_idx(subset[row]);
  }
  const int* gsub_ptr = ws.g_sub.data();

  ws.selected_cross.resize(static_cast<size_t>(k) * m);
  ws.active_projection.resize(static_cast<size_t>(k) * m);

  if (gram.sym) {
    for (int pos = 0; pos < m; ++pos) {
      const int regulator = active_list[pos];
      const double* col_r = gram.col_ptr(regulator);
      ws.diag_active[pos] = col_r[gram.global_idx(regulator)];
      double* dst = ws.selected_cross.data() + static_cast<size_t>(pos) * k;
      for (int row = 0; row < k; ++row) {
        dst[row] = col_r[gsub_ptr[row]];
      }
    }
  } else {
    for (int pos = 0; pos < m; ++pos) {
      const int regulator = active_list[pos];
      ws.diag_active[pos] = gram(regulator, regulator);
      double* dst = ws.selected_cross.data() + static_cast<size_t>(pos) * k;
      for (int row = 0; row < k; ++row) {
        dst[row] = gram(subset[row], regulator);
      }
    }
  }

  if (k <= 8) {
    const double* inv_data = inverse.data();
    for (int pos = 0; pos < m; ++pos) {
      const double* g_col = ws.selected_cross.data() + static_cast<size_t>(pos) * k;
      double* p_col = ws.active_projection.data() + static_cast<size_t>(pos) * k;
      for (int r = 0; r < k; ++r) {
        const double* inv_row = inv_data + static_cast<size_t>(r) * k;
        double sum = 0.0;
        for (int c = 0; c < k; ++c) {
          sum += inv_row[c] * g_col[c];
        }
        p_col[r] = sum;
      }
    }
  } else {
    const char no_transpose = 'N';
    const double one = 1.0;
    const double zero = 0.0;
    F77_CALL(dgemm)(
      &no_transpose,
      &no_transpose,
      &k,
      &m,
      &k,
      &one,
      const_cast<double*>(inverse.data()),
      &k,
      ws.selected_cross.data(),
      &k,
      &zero,
      ws.active_projection.data(),
      &k FCONE FCONE
    );
  }

  for (int pos = 0; pos < m; ++pos) {
    const int regulator = active_list[pos];
    const double* g_col = ws.selected_cross.data() + static_cast<size_t>(pos) * k;
    const double* p_col = ws.active_projection.data() + static_cast<size_t>(pos) * k;
    double this_cross = xty[regulator];
    const double diag = ws.diag_active[pos];
    double this_variance = diag;
    for (int index = 0; index < k; ++index) {
      this_cross -= g_col[index] * beta[index];
      this_variance -= g_col[index] * p_col[index];
    }
    const double variance_tolerance = 1e-10 * std::max(1.0, std::fabs(diag));
    ws.outside_variance[pos] = this_variance;
    ws.outside_cross[pos] = this_cross;
    if (this_variance <= variance_tolerance || !R_finite(this_variance)) {
      continue;
    }
    ws.outside_valid[pos] = 1;
  }
}

[[maybe_unused]] static void symmetric_crossproduct(
    const std::vector<double>& matrix,
    int rows,
    int columns,
    std::vector<double>& result
) {
  result.assign(static_cast<size_t>(columns) * columns, 0.0);
  if (rows <= 0 || columns <= 0) {
    return;
  }
  const char uplo = 'U';
  const char transpose = 'T';
  const double one = 1.0;
  const double zero = 0.0;
  F77_CALL(dsyrk)(
    &uplo,
    &transpose,
    &columns,
    &rows,
    &one,
    matrix.data(),
    &rows,
    &zero,
    result.data(),
    &columns FCONE FCONE
  );
  for (int col = 0; col < columns; ++col) {
    for (int row = 0; row < col; ++row) {
      result[static_cast<size_t>(row) * columns + col] =
        result[static_cast<size_t>(col) * columns + row];
    }
  }
}

[[maybe_unused]] static void accumulate_weighted_crossproducts(
    std::vector<double>& predictors,
    std::vector<double>& responses,
    const std::vector<double>& weights,
    int rows,
    int columns,
    std::vector<double>& predictor_gram,
    std::vector<double>& predictor_response,
    std::vector<double>& response_ss
) {
  for (int row = 0; row < rows; ++row) {
    const double root_weight = std::sqrt(std::max(0.0, weights[row]));
    for (int column = 0; column < columns; ++column) {
      predictors[static_cast<size_t>(column) * rows + row] *= root_weight;
      responses[static_cast<size_t>(column) * rows + row] *= root_weight;
    }
  }

  const char uplo = 'U';
  const char transpose = 'T';
  const char no_transpose = 'N';
  const double one = 1.0;
  F77_CALL(dsyrk)(
    &uplo,
    &transpose,
    &columns,
    &rows,
    &one,
    predictors.data(),
    &rows,
    &one,
    predictor_gram.data(),
    &columns FCONE FCONE
  );
  for (int col = 0; col < columns; ++col) {
    for (int row = 0; row < col; ++row) {
      predictor_gram[static_cast<size_t>(row) * columns + col] =
        predictor_gram[static_cast<size_t>(col) * columns + row];
    }
  }

  F77_CALL(dgemm)(
    &transpose,
    &no_transpose,
    &columns,
    &columns,
    &rows,
    &one,
    responses.data(),
    &rows,
    predictors.data(),
    &rows,
    &one,
    predictor_response.data(),
    &columns FCONE FCONE
  );

  for (int target = 0; target < columns; ++target) {
    const double* response = &responses[static_cast<size_t>(target) * rows];
    double sum_squares = 0.0;
    for (int row = 0; row < rows; ++row) {
      sum_squares += response[row] * response[row];
    }
    response_ss[target] += sum_squares;
  }
}

static double subset_sse_view(
    const GramView& gram,
    const std::vector<double>& xty,
    const std::vector<int>& subset,
    const std::vector<double>& beta,
    double y_ss
) {
  double explained = 0.0;
  const int s = static_cast<int>(subset.size());
  for (int i = 0; i < s; ++i) {
    explained += 2.0 * beta[i] * xty[subset[i]];
    for (int j = 0; j < s; ++j) {
      explained -= beta[i] * beta[j] * gram(subset[i], subset[j]);
    }
  }
  return std::max(0.0, y_ss - explained);
}

static inline double subset_bic(
    double sse,
    int support_size,
    int n_obs,
    int n_candidates = 0,
    double ebic_gamma = 0.0
) {
  const double n = static_cast<double>(std::max(1, n_obs));
  double val = n * std::log(std::max(sse / n, 1e-12)) +
    static_cast<double>(support_size) * std::log(n);
  if (ebic_gamma > 0.0 && support_size > 0 && n_candidates >= support_size && n_candidates > 1) {
    const double lchoose = std::lgamma(static_cast<double>(n_candidates + 1)) -
      std::lgamma(static_cast<double>(support_size + 1)) -
      std::lgamma(static_cast<double>(n_candidates - support_size + 1));
    val += 2.0 * ebic_gamma * lchoose;
  }
  return val;
}

static TargetFit fit_target_greedy_from_gram_view_ws(
    const GramView& gram,
    const std::vector<double>& xty,
    const std::vector<char>& allowed,
    int target,
    int p,
    int n_obs,
    int max_support,
    double min_improvement,
    double y_ss,
    GreedyWorkspace& ws,
    double ebic_gamma = 0.0
) {
  TargetFit out;
  out.coefficient.assign(p, 0.0);
  ws.eligible.clear();
  ws.g_elig.clear();
  for (int r = 0; r < p; ++r) {
    if (allowed[r] && r != target) {
      ws.eligible.push_back(r);
      ws.g_elig.push_back(gram.global_idx(r));
    }
  }
  const int n_candidates = static_cast<int>(ws.eligible.size());
  const double baseline_bic = subset_bic(y_ss, 0, n_obs, n_candidates, ebic_gamma);
  out.rss = y_ss;
  out.bic = baseline_bic;
  if (y_ss <= 0.0 || max_support <= 0 || n_obs < 2 || n_candidates == 0) {
    return out;
  }

  ws.selected.clear();
  ws.used_pos.assign(n_candidates, 0);
  ws.res_var.resize(n_candidates);
  ws.res_cross.resize(n_candidates);
  ws.diag_vals.resize(n_candidates);
  const int* elig_ptr = ws.eligible.data();
  const int* gelig_ptr = ws.g_elig.data();
  double* rvar_ptr = ws.res_var.data();
  double* rcross_ptr = ws.res_cross.data();
  double* diag_ptr = ws.diag_vals.data();
  for (int pos = 0; pos < n_candidates; ++pos) {
    const int r = elig_ptr[pos];
    const double d = gram(r, r);
    diag_ptr[pos] = d;
    rvar_ptr[pos] = d;
    rcross_ptr[pos] = xty[r];
  }

  int q_cap = std::min(max_support, 16);
  const size_t need_init = static_cast<size_t>(q_cap) * n_candidates;
  if (ws.q_buf.size() < need_init) {
    ws.q_buf.resize(need_init);
  }
  ws.z_y.clear();
  ws.w_buf.clear();
  double z_y_norm2 = 0.0;

  double path_sse = y_ss;
  double path_bic = baseline_bic;
  double best_path_bic = baseline_bic;
  ws.best_path_selected.clear();
  const double forward_bic_tolerance = 1e-10;

  for (int step = 0; step < max_support; ++step) {
    int best_pos = -1;
    double best_sse = path_sse;
    for (int pos = 0; pos < n_candidates; ++pos) {
      if (ws.used_pos[pos]) continue;
      const double rv = rvar_ptr[pos];
      const double tol = 1e-10 * std::max(1.0, std::fabs(diag_ptr[pos]));
      if (!R_finite(rv) || rv <= tol) continue;
      const double rc = rcross_ptr[pos];
      const double sse = std::max(0.0, path_sse - (rc * rc) / rv);
      if (sse >= path_sse - min_improvement) {
        continue;
      }
      const double tie_tolerance = 1e-12 * (1.0 + std::fabs(best_sse));
      if (best_pos < 0 || sse < best_sse - tie_tolerance ||
          (std::fabs(sse - best_sse) <= tie_tolerance && elig_ptr[pos] < elig_ptr[best_pos])) {
        best_sse = sse;
        best_pos = pos;
      }
    }

    if (best_pos < 0) {
      break;
    }
    const int s = static_cast<int>(ws.selected.size());
    const double cand_bic = subset_bic(best_sse, s + 1, n_obs, n_candidates, ebic_gamma);
    const double current_tol = forward_bic_tolerance * (1.0 + std::fabs(path_bic));
    if (cand_bic >= path_bic - current_tol) {
      break;
    }

    const int a_reg = elig_ptr[best_pos];
    const double schur = rvar_ptr[best_pos];
    const double tol = 1e-10 * std::max(1.0, std::fabs(diag_ptr[best_pos]));
    if (!R_finite(schur) || schur <= tol) {
      break;
    }
    const double inv_l = 1.0 / std::sqrt(schur);
    const double z_new = rcross_ptr[best_pos] * inv_l;

    if (s >= q_cap) {
      q_cap = std::min(max_support, q_cap * 2);
      ws.q_buf.resize(static_cast<size_t>(q_cap) * n_candidates);
    }

    ws.w_buf.resize(s);
    for (int t = 0; t < s; ++t) {
      ws.w_buf[t] = ws.q_buf[static_cast<size_t>(t) * n_candidates + best_pos];
    }

    ws.selected.push_back(a_reg);
    ws.used_pos[best_pos] = 1;
    ws.z_y.push_back(z_new);
    z_y_norm2 += z_new * z_new;

    double* row_s = ws.q_buf.data() + static_cast<size_t>(s) * n_candidates;
    if (gram.sym) {
      const double* col_a = gram.col_ptr(a_reg);
      for (int pos = 0; pos < n_candidates; ++pos) {
        row_s[pos] = col_a[gelig_ptr[pos]];
      }
    } else {
      for (int pos = 0; pos < n_candidates; ++pos) {
        row_s[pos] = gram(elig_ptr[pos], a_reg);
      }
    }
    for (int t = 0; t < s; ++t) {
      const double wt = ws.w_buf[t];
      if (wt == 0.0) continue;
      const double* qt = ws.q_buf.data() + static_cast<size_t>(t) * n_candidates;
      for (int pos = 0; pos < n_candidates; ++pos) {
        row_s[pos] -= wt * qt[pos];
      }
    }
    for (int pos = 0; pos < n_candidates; ++pos) {
      const double qv = row_s[pos] * inv_l;
      row_s[pos] = qv;
      rvar_ptr[pos] -= qv * qv;
      rcross_ptr[pos] -= qv * z_new;
    }

    path_sse = std::max(0.0, y_ss - z_y_norm2);
    path_bic = subset_bic(path_sse, s + 1, n_obs, n_candidates, ebic_gamma);
    if (path_bic < best_path_bic) {
      best_path_bic = path_bic;
      ws.best_path_selected = ws.selected;
    }
  }

  if (ws.best_path_selected.empty()) {
    return out;
  }

  ws.current_support = ws.best_path_selected;
  std::sort(ws.current_support.begin(), ws.current_support.end());
  if (!fit_subset_coefficients_view_ws(gram, xty, ws.current_support, ws.current_beta, ws, &ws.current_lower)) {
    return out;
  }
  double current_sse = subset_sse_view(gram, xty, ws.current_support, ws.current_beta, y_ss);
  double current_bic = subset_bic(current_sse, static_cast<int>(ws.current_support.size()), n_obs, n_candidates, ebic_gamma);
  const double bic_tolerance = 1e-10;
  ws.last_inverse.clear();
  ws.current_used.assign(p, 0);

  while (true) {
    ws.best_support = ws.current_support;
    ws.best_beta = ws.current_beta;
    double best_sse = current_sse;
    double best_bic = current_bic;
    bool best_beta_valid = true;

    const int support_size = static_cast<int>(ws.current_support.size());
    std::fill(ws.current_used.begin(), ws.current_used.end(), 0);
    for (int regulator : ws.current_support) {
      ws.current_used[regulator] = 1;
    }
    if (!ws.current_lower.empty()) {
      cholesky_invert_from_lower_ws(ws.current_lower, support_size, ws.current_inverse, ws.chol_linv);
    } else if (!invert_subset_gram_spd_view(gram, ws.current_support, ws.current_inverse)) {
      if (!invert_subset_gram_view(gram, ws.current_support, ws.current_inverse)) {
        break;
      }
    }

    ws.active_list.clear();
    for (int r : ws.eligible) {
      if (!ws.current_used[r]) {
        ws.active_list.push_back(r);
      }
    }
    const int m_active = static_cast<int>(ws.active_list.size());

    residual_candidate_statistics_view(
      gram,
      xty,
      ws.current_support,
      ws.current_beta,
      ws.current_inverse,
      ws.active_list,
      ws
    );

    const double current_tol_main = bic_tolerance * (1.0 + std::fabs(current_bic));

    auto consider_scored = [&](std::vector<int>& trial_sup, double trial_sse) {
      std::sort(trial_sup.begin(), trial_sup.end());
      const double trial_bic = subset_bic(
        trial_sse,
        static_cast<int>(trial_sup.size()),
        n_obs,
        n_candidates,
        ebic_gamma
      );
      if (trial_bic >= current_bic - current_tol_main) {
        return;
      }
      const double best_tol = bic_tolerance * (1.0 + std::fabs(best_bic));
      if (trial_bic < best_bic - best_tol ||
          (std::fabs(trial_bic - best_bic) <= best_tol &&
           trial_sup < ws.best_support)) {
        ws.best_support.swap(trial_sup);
        best_sse = trial_sse;
        best_bic = trial_bic;
        best_beta_valid = false;
      }
    };

    auto score_is_competitive = [&](double trial_bic) {
      if (trial_bic >= current_bic - current_tol_main) {
        return false;
      }
      const double best_tol = bic_tolerance * (1.0 + std::fabs(best_bic));
      return trial_bic <= best_bic + best_tol;
    };

    ws.removal_sse.assign(support_size, current_sse);
    ws.removal_variance.assign(support_size, 0.0);
    for (int remove = 0; remove < support_size; ++remove) {
      const double inverse_diagonal =
        ws.current_inverse[static_cast<size_t>(remove) * support_size + remove];
      if (inverse_diagonal <= 0.0 || !R_finite(inverse_diagonal)) {
        continue;
      }
      const double residual_variance = 1.0 / inverse_diagonal;
      ws.removal_variance[remove] = residual_variance;
      const double r_sse = std::max(
        0.0,
        current_sse + ws.current_beta[remove] * ws.current_beta[remove] * residual_variance
      );
      ws.removal_sse[remove] = r_sse;
      const double trial_bic = subset_bic(r_sse, support_size - 1, n_obs, n_candidates, ebic_gamma);
      if (!score_is_competitive(trial_bic)) {
        continue;
      }
      ws.trial_support = ws.current_support;
      ws.trial_support.erase(ws.trial_support.begin() + remove);
      consider_scored(ws.trial_support, r_sse);
    }

    if (support_size < max_support) {
      for (int pos = 0; pos < m_active; ++pos) {
        if (!ws.outside_valid[pos]) continue;
        const double trial_sse = std::max(
          0.0,
          current_sse - ws.outside_cross[pos] * ws.outside_cross[pos] / ws.outside_variance[pos]
        );
        const double trial_bic = subset_bic(trial_sse, support_size + 1, n_obs, n_candidates, ebic_gamma);
        if (!score_is_competitive(trial_bic)) {
          continue;
        }
        ws.trial_support = ws.current_support;
        ws.trial_support.push_back(ws.active_list[pos]);
        consider_scored(ws.trial_support, trial_sse);
      }
    }

    if (support_size > 0 && m_active > 0) {
      double swap_sse_ceiling = current_sse;
      const double* rem_var_ptr = ws.removal_variance.data();
      const double* rem_sse_ptr = ws.removal_sse.data();
      const double* cur_beta_ptr = ws.current_beta.data();
      for (int pos = 0; pos < m_active; ++pos) {
        const int regulator = ws.active_list[pos];
        const double out_v = ws.outside_variance[pos];
        const double out_c = ws.outside_cross[pos];
        const double trial_variance_tolerance = 1e-10 * std::max(1.0, std::fabs(ws.diag_active[pos]));
        const double* proj_ptr = ws.active_projection.data() + static_cast<size_t>(pos) * support_size;
        for (int remove = 0; remove < support_size; ++remove) {
          const double removed_variance = rem_var_ptr[remove];
          if (removed_variance <= 0.0) continue;
          const double removed_projection = proj_ptr[remove];
          const double pv = removed_projection * removed_variance;
          const double trial_variance = out_v + removed_projection * pv;
          if (trial_variance <= trial_variance_tolerance || !R_finite(trial_variance)) {
            continue;
          }
          const double trial_cross = out_c + cur_beta_ptr[remove] * pv;
          const double trial_sse = std::max(0.0, rem_sse_ptr[remove] - trial_cross * trial_cross / trial_variance);
          if (trial_sse >= swap_sse_ceiling) {
            continue;
          }
          const double trial_bic = subset_bic(trial_sse, support_size, n_obs, n_candidates, ebic_gamma);
          if (!score_is_competitive(trial_bic)) {
            continue;
          }
          ws.trial_support = ws.current_support;
          ws.trial_support[remove] = regulator;
          consider_scored(ws.trial_support, trial_sse);
          if (static_cast<int>(ws.best_support.size()) == support_size &&
              best_sse < swap_sse_ceiling) {
            swap_sse_ceiling = best_sse * (1.0 + 1e-9) + 1e-12;
          }
        }
      }
    }

    if (ws.best_support == ws.current_support) {
      ws.last_inverse.swap(ws.current_inverse);
      break;
    }
    if (!best_beta_valid) {
      if (!fit_subset_coefficients_view_ws(gram, xty, ws.best_support, ws.best_beta, ws, &ws.current_lower)) {
        ws.last_inverse.swap(ws.current_inverse);
        break;
      }
      best_sse = subset_sse_view(gram, xty, ws.best_support, ws.best_beta, y_ss);
      best_bic = subset_bic(best_sse, static_cast<int>(ws.best_support.size()), n_obs, n_candidates, ebic_gamma);
      if (best_bic >= current_bic - current_tol_main) {
        ws.last_inverse.swap(ws.current_inverse);
        break;
      }
    } else {
      ws.current_lower.clear();
    }
    ws.current_support.swap(ws.best_support);
    ws.current_beta.swap(ws.best_beta);
    current_sse = best_sse;
    current_bic = best_bic;
  }

  const double deletion_bic_tolerance = 1e-8;
  bool have_valid_inverse = !ws.last_inverse.empty();
  while (!ws.current_support.empty()) {
    if (have_valid_inverse) {
      ws.current_inverse.swap(ws.last_inverse);
      have_valid_inverse = false;
    } else if (!invert_subset_gram_spd_view(gram, ws.current_support, ws.current_inverse)) {
      if (!invert_subset_gram_view(gram, ws.current_support, ws.current_inverse)) {
        break;
      }
    }
    const int support_size = static_cast<int>(ws.current_support.size());
    ws.best_support = ws.current_support;
    double best_sse = current_sse;
    double best_bic = current_bic;
    for (int remove = 0; remove < support_size; ++remove) {
      const double inverse_diagonal = ws.current_inverse[
        static_cast<size_t>(remove) * support_size + remove
      ];
      if (inverse_diagonal <= 0.0 || !R_finite(inverse_diagonal)) {
        continue;
      }
      const double trial_sse = std::max(
        0.0,
        current_sse + ws.current_beta[remove] * ws.current_beta[remove] / inverse_diagonal
      );
      const double trial_bic = subset_bic(trial_sse, support_size - 1, n_obs, n_candidates, ebic_gamma);
      const double current_tol = deletion_bic_tolerance * (1.0 + std::fabs(current_bic));
      if (trial_bic >= current_bic - current_tol) {
        continue;
      }
      ws.trial_support = ws.current_support;
      ws.trial_support.erase(ws.trial_support.begin() + remove);
      const double best_tol = deletion_bic_tolerance * (1.0 + std::fabs(best_bic));
      if (ws.best_support == ws.current_support || trial_bic < best_bic - best_tol ||
          (std::fabs(trial_bic - best_bic) <= best_tol &&
           ws.trial_support < ws.best_support)) {
        ws.best_support.swap(ws.trial_support);
        best_sse = trial_sse;
        best_bic = trial_bic;
      }
    }
    if (ws.best_support == ws.current_support) {
      ws.last_inverse.swap(ws.current_inverse);
      break;
    }
    if (!fit_subset_coefficients_view_ws(gram, xty, ws.best_support, ws.best_beta, ws)) {
      ws.last_inverse.swap(ws.current_inverse);
      break;
    }
    ws.current_support.swap(ws.best_support);
    ws.current_beta.swap(ws.best_beta);
    current_sse = best_sse;
    current_bic = best_bic;
  }

  for (int idx = 0; idx < static_cast<int>(ws.current_support.size()); ++idx) {
    out.coefficient[ws.current_support[idx]] = ws.current_beta[idx];
  }
  out.r2 = std::max(0.0, 1.0 - current_sse / y_ss);
  out.rss = current_sse;
  out.bic = current_bic;
  out.support = ws.current_support;
  out.support_inverse = ws.last_inverse;
  return out;
}

inline TargetFit fit_target_greedy_from_gram(
    const std::vector<double>& gram,
    const std::vector<double>& xty,
    const std::vector<char>& allowed,
    int target,
    int p,
    int n_obs,
    int max_support,
    double min_improvement,
    double y_ss,
    double ebic_gamma = 0.0
) {
  GreedyWorkspace ws;
  return fit_target_greedy_from_gram_view_ws(
    GramView(gram.data(), p, nullptr, true),
    xty, allowed, target, p, n_obs, max_support, min_improvement, y_ss, ws, ebic_gamma
  );
}

static inline double selected_deletion_delta_bic(
    double beta, double inverse_diagonal, const TargetFit& fit,
    int selected_count, int n_obs, int n_candidates = 0, double ebic_gamma = 0.0
) {
  if (!R_finite(beta) || beta == 0.0 ||
      !R_finite(inverse_diagonal) || inverse_diagonal <= 0.0) {
    stop("Invalid selected coefficient or inverse Gram diagonal.");
  }
  const double removed_rss = fit.rss + beta * beta / inverse_diagonal;
  const double delta = subset_bic(removed_rss, selected_count - 1, n_obs, n_candidates, ebic_gamma) - fit.bic;
  const double tolerance = 1e-8 * (1.0 + std::fabs(fit.bic));
  if (delta < -tolerance) {
    stop("Selected support is not deletion-local-optimal.");
  }
  return std::max(0.0, delta);
}

#endif
