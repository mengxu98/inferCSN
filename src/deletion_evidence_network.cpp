#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

#include "greedy_l0.h"

using namespace Rcpp;

static bool same_deletion_evidence(double value, double anchor) {
  return std::fabs(value - anchor) <= 1e-12 * (1.0 + std::fabs(anchor));
}

// [[Rcpp::export(rng = false)]]
NumericVector deletion_rank_weight_cpp(NumericVector coefficient,
                                       NumericVector deletion_delta_bic,
                                       IntegerVector order) {
  const int n = coefficient.size();
  NumericVector scores(n, 0.0);
  std::vector<int> selected;
  selected.reserve(order.size());
  for (int k = 0; k < order.size(); ++k) {
    const int i = order[k] - 1;
    if (R_finite(coefficient[i]) && coefficient[i] != 0.0 &&
        R_finite(deletion_delta_bic[i]) && deletion_delta_bic[i] >= 0.0) {
      selected.push_back(i);
    }
  }
  int groups = 0;
  std::vector<int> group_of(selected.size());
  for (int i = 0; i < static_cast<int>(selected.size()); ) {
    const double anchor = deletion_delta_bic[selected[i]];
    int j = i + 1;
    while (j < static_cast<int>(selected.size()) &&
           same_deletion_evidence(deletion_delta_bic[selected[j]], anchor)) {
      ++j;
    }
    for (int k = i; k < j; ++k) group_of[k] = groups;
    ++groups;
    i = j;
  }
  for (int k = 0; k < static_cast<int>(selected.size()); ++k) {
    const double magnitude = 1.0 -
      (static_cast<double>(group_of[k]) + 0.5) / static_cast<double>(groups);
    const int index = selected[k];
    scores[index] = coefficient[index] < 0.0 ? -magnitude : magnitude;
  }
  return scores;
}

static std::vector<LagBranch> make_lag_branches(
    const NumericMatrix& pseudotime,
    double lag_fraction,
    int requested_lag_steps,
    std::map<std::vector<int>, int>& transition_multiplicity
) {
  std::vector<LagBranch> lag_branches;
  lag_branches.reserve(pseudotime.ncol());
  for (int branch = 0; branch < pseudotime.ncol(); ++branch) {
    NumericVector branch_time = pseudotime(_, branch);
    std::vector<std::vector<int> > branch_states = pseudotime_states(branch_time);
    const int branch_steps = effective_lag_steps(
      static_cast<int>(branch_states.size()),
      lag_fraction,
      requested_lag_steps
    );
    if (branch_steps <= 0) {
      continue;
    }
    if (static_cast<int>(branch_states.size()) - branch_steps < 2) {
      continue;
    }
    LagBranch lag_branch;
    lag_branch.states.swap(branch_states);
    lag_branch.steps = branch_steps;
    lag_branches.push_back(lag_branch);
  }
  std::sort(
    lag_branches.begin(),
    lag_branches.end(),
    [](const LagBranch& left, const LagBranch& right) {
      if (left.states != right.states) {
        return std::lexicographical_compare(
          left.states.begin(), left.states.end(),
          right.states.begin(), right.states.end()
        );
      }
      return left.steps < right.steps;
    }
  );
  lag_branches.erase(
    std::unique(
      lag_branches.begin(),
      lag_branches.end(),
      [](const LagBranch& left, const LagBranch& right) {
        return left.steps == right.steps && left.states == right.states;
      }
    ),
    lag_branches.end()
  );
  for (const LagBranch& branch : lag_branches) {
    const int lag_n = static_cast<int>(branch.states.size()) - branch.steps;
    for (int row = 0; row < lag_n; ++row) {
      ++transition_multiplicity[lag_transition_key(branch, row)];
    }
  }
  for (LagBranch& branch : lag_branches) {
    const int lag_n = static_cast<int>(branch.states.size()) - branch.steps;
    branch.transition_weight.assign(lag_n, 1.0);
    for (int row = 0; row < lag_n; ++row) {
      const int multiplicity = transition_multiplicity[lag_transition_key(branch, row)];
      branch.transition_weight[row] = 1.0 / static_cast<double>(multiplicity);
    }
  }
  return lag_branches;
}

struct LagExpression {
  std::vector<double> x;
  std::vector<double> y;
  std::vector<char> predictor_valid;
  std::vector<char> response_valid;
};

static LagExpression lag_expression_branch(
    const NumericMatrix& expression,
    const LagBranch& branch,
    int cores
) {
  const int n = expression.nrow();
  const int p = expression.ncol();
  const double* expression_values = expression.begin();
  const auto expression_at = [expression_values, n](int gene, int cell) {
    return expression_values[static_cast<size_t>(gene) * n + cell];
  };
  const int lag_n = static_cast<int>(branch.states.size()) - branch.steps;
  LagExpression result;
  result.x.assign(static_cast<size_t>(p) * lag_n, 0.0);
  result.y.assign(static_cast<size_t>(p) * lag_n, 0.0);
  result.predictor_valid.assign(p, 0);
  result.response_valid.assign(p, 0);
  std::vector<double>& lag_x = result.x;
  std::vector<double>& lag_y = result.y;
  #pragma omp parallel for num_threads(cores)
  for (int gene = 0; gene < p; ++gene) {
    double x_sum = 0.0;
    double y_sum = 0.0;
    double x_weight_sum = 0.0;
    double y_weight_sum = 0.0;
    std::vector<char> x_row_valid(lag_n, 0);
    std::vector<char> y_row_valid(lag_n, 0);
    for (int row = 0; row < lag_n; ++row) {
      const std::vector<int>& x_cells = branch.states[row];
      const std::vector<int>& y_cells = branch.states[row + branch.steps];
      double x_state_sum = 0.0;
      double y_state_sum = 0.0;
      int x_state_n = 0;
      int y_state_n = 0;
      for (int cell : x_cells) {
        const double value = expression_at(gene, cell);
        if (R_finite(value)) {
          x_state_sum += value;
          ++x_state_n;
        }
      }
      for (int cell : y_cells) {
        const double value = expression_at(gene, cell);
        if (R_finite(value)) {
          y_state_sum += value;
          ++y_state_n;
        }
      }
      if (x_state_n > 0) {
        const double x_value = x_state_sum / static_cast<double>(x_state_n);
        lag_x[static_cast<size_t>(gene) * lag_n + row] = x_value;
        x_row_valid[row] = 1;
        x_sum += branch.transition_weight[row] * x_value;
        x_weight_sum += branch.transition_weight[row];
      }
      if (y_state_n > 0) {
        const double y_value = y_state_sum / static_cast<double>(y_state_n);
        lag_y[static_cast<size_t>(gene) * lag_n + row] = y_value;
        y_row_valid[row] = 1;
        y_sum += branch.transition_weight[row] * y_value;
        y_weight_sum += branch.transition_weight[row];
      }
    }
    const double x_mean = x_weight_sum > 0.0
      ? x_sum / x_weight_sum
      : 0.0;
    const double y_mean = y_weight_sum > 0.0
      ? y_sum / y_weight_sum
      : 0.0;
    double x_ss = 0.0;
    double y_ss = 0.0;
    for (int row = 0; row < lag_n; ++row) {
      const double x_value = lag_x[static_cast<size_t>(gene) * lag_n + row];
      const double y_value = lag_y[static_cast<size_t>(gene) * lag_n + row];
      if (x_row_valid[row]) {
        const double centered_x = x_value - x_mean;
        lag_x[static_cast<size_t>(gene) * lag_n + row] = centered_x;
        x_ss += branch.transition_weight[row] * centered_x * centered_x;
      }
      if (y_row_valid[row]) {
        const double centered_y = y_value - y_mean;
        lag_y[static_cast<size_t>(gene) * lag_n + row] = centered_y;
        y_ss += branch.transition_weight[row] * centered_y * centered_y;
      }
    }
    if (x_weight_sum > 0.0 && x_ss > 0.0) {
      const double x_scale = std::sqrt(x_ss / x_weight_sum);
      result.predictor_valid[gene] = 1;
      for (int row = 0; row < lag_n; ++row) {
        lag_x[static_cast<size_t>(gene) * lag_n + row] /= x_scale;
      }
    }
    if (y_weight_sum > 0.0 && y_ss > 0.0) {
      const double y_scale = std::sqrt(y_ss / y_weight_sum);
      result.response_valid[gene] = 1;
      for (int row = 0; row < lag_n; ++row) {
        lag_y[static_cast<size_t>(gene) * lag_n + row] /= y_scale;
      }
    }
  }
  return result;
}

// [[Rcpp::export]]
List prepare_lagged_expression(
    NumericMatrix expression,
    NumericMatrix pseudotime,
    double lag_fraction,
    int lag_steps,
    int cores
) {
  std::map<std::vector<int>, int> multiplicity;
  const std::vector<LagBranch> branches = make_lag_branches(
    pseudotime, lag_fraction, lag_steps, multiplicity
  );
  if (branches.empty()) {
    return List::create(_["x"] = expression, _["y"] = expression, _["lagged"] = false);
  }
  int rows = 0;
  for (const LagBranch& branch : branches) {
    rows += static_cast<int>(branch.states.size()) - branch.steps;
  }
  const int p = expression.ncol();
  NumericMatrix x(rows, p), y(rows, p);
  int offset = 0;
  for (const LagBranch& branch : branches) {
    const int lag_n = static_cast<int>(branch.states.size()) - branch.steps;
    const LagExpression aligned = lag_expression_branch(expression, branch, cores);
    for (int gene = 0; gene < p; ++gene) {
      for (int row = 0; row < lag_n; ++row) {
        const double scale = std::sqrt(branch.transition_weight[row]);
        x(offset + row, gene) = aligned.x[static_cast<size_t>(gene) * lag_n + row] * scale;
        y(offset + row, gene) = aligned.y[static_cast<size_t>(gene) * lag_n + row] * scale;
      }
    }
    offset += lag_n;
  }
  x.attr("dimnames") = List::create(R_NilValue, colnames(expression));
  y.attr("dimnames") = List::create(R_NilValue, colnames(expression));
  return List::create(_["x"] = x, _["y"] = y, _["lagged"] = true);
}

// [[Rcpp::export]]
DataFrame infer_network(
    NumericMatrix expression,
    CharacterVector gene_names,
    NumericMatrix pseudotime,
    List params
) {
  const int n = expression.nrow();
  const int p = expression.ncol();
  const double* expression_values = expression.begin();
  const auto expression_at = [expression_values, n](int gene, int cell) {
    return expression_values[static_cast<size_t>(gene) * n + cell];
  };
  const int fwl_design_mode = list_int_or_default(params, "return_fwl_design", 0);
  const int complete_fwl_mode = list_int_or_default(params, "complete_fwl_ranking", 0);
  const bool return_fwl_design = fwl_design_mode != 0;
  if (p == 0 || n < 2) {
    DataFrame network = DataFrame::create(
      _["regulator"] = CharacterVector(),
      _["target"] = CharacterVector(),
      _["standardized_beta"] = NumericVector(),
      _["deletion_delta_bic"] = NumericVector(),
      _["weight"] = NumericVector(),
      _["stringsAsFactors"] = false
    );
    if (return_fwl_design) {
      network.attr("fwl_design") = List::create(_["lagged"] = false);
    }
    return network;
  }

  int max_support = static_cast<int>(list_numeric_or_default(params, "max_support_size", 0.0));
  if (max_support <= 0) {
    max_support = p - 1;
  } else {
    max_support = std::min(max_support, p - 1);
  }
  max_support = std::max(0, max_support);
  const double min_improvement = std::max(0.0, list_numeric_or_default(params, "min_improvement", 1e-10));
  const double ebic_gamma = std::max(0.0, list_numeric_or_default(params, "ebic_gamma", 0.0));
  const double lag_fraction = list_numeric_or_default(params, "pseudotime_lag_fraction", 0.05);
  const int requested_lag_steps = list_int_or_default(params, "pseudotime_lag_steps", 0);
  const int cores = std::max(1, list_int_or_default(params, "cores", 1));

  if (pseudotime.ncol() > 0 && pseudotime.nrow() != n) {
    stop("`pseudotime` must contain one row per cell");
  }
  std::map<std::vector<int>, int> transition_multiplicity;
  std::vector<LagBranch> lag_branches = make_lag_branches(
    pseudotime, lag_fraction, requested_lag_steps, transition_multiplicity
  );
  const bool use_lag = !lag_branches.empty();

  const std::vector<char> regulator_mask = gene_mask_from_param(params, "regulators", gene_names, p);
  const std::vector<char> target_mask = gene_mask_from_param(params, "targets", gene_names, p);

  struct SparseRawEdge {
    int regulator;
    int target;
    double beta;
    double evidence;
    double weight;
  };

  std::vector<double> static_gram;
  std::vector<double> static_cross;
  std::vector<double> static_y_ss(p, 0.0);
  std::vector<char> static_valid(p, 0);
  std::vector<int> static_reg_idx;
  std::vector<int> static_reg_pos(p, -1);
  bool use_rect_static = false;

  if (!use_lag) {
    std::vector<double> standardized(
      static_cast<size_t>(p) * static_cast<size_t>(n),
      0.0
    );
    #pragma omp parallel for num_threads(cores)
    for (int gene = 0; gene < p; ++gene) {
      if (!regulator_mask[gene] && !target_mask[gene]) {
        continue;
      }
      double sum = 0.0;
      int finite_count = 0;
      for (int cell = 0; cell < n; ++cell) {
        const double value = expression_at(gene, cell);
        if (R_finite(value)) {
          sum += value;
          ++finite_count;
        }
      }
      if (finite_count < 2) {
        continue;
      }
      const double mean = sum / static_cast<double>(finite_count);
      double ss = 0.0;
      for (int cell = 0; cell < n; ++cell) {
        const double value = expression_at(gene, cell);
        const double centered_value = R_finite(value) ? value - mean : 0.0;
        standardized[static_cast<size_t>(gene) * n + cell] = centered_value;
        ss += centered_value * centered_value;
      }
      if (ss <= 0.0) {
        continue;
      }
      const double scale = std::sqrt(ss / static_cast<double>(finite_count - 1));
      static_valid[gene] = 1;
      double yss_val = 0.0;
      for (int cell = 0; cell < n; ++cell) {
        const double v = standardized[static_cast<size_t>(gene) * n + cell] / scale;
        standardized[static_cast<size_t>(gene) * n + cell] = v;
        yss_val += v * v;
      }
      static_y_ss[gene] = yss_val;
    }

    static_reg_idx.reserve(p);
    for (int gene = 0; gene < p; ++gene) {
      if (regulator_mask[gene] && static_valid[gene]) {
        static_reg_pos[gene] = static_cast<int>(static_reg_idx.size());
        static_reg_idx.push_back(gene);
      }
    }
    const int r_cnt = static_cast<int>(static_reg_idx.size());
    if (r_cnt > 0 && r_cnt < p && !return_fwl_design && !complete_fwl_mode) {
      use_rect_static = true;
      std::vector<double> reg_mat(static_cast<size_t>(r_cnt) * n);
      for (int i = 0; i < r_cnt; ++i) {
        std::copy_n(
          standardized.data() + static_cast<size_t>(static_reg_idx[i]) * n,
          n,
          reg_mat.data() + static_cast<size_t>(i) * n
        );
      }
      symmetric_crossproduct(reg_mat, n, r_cnt, static_gram);
      static_cross.assign(static_cast<size_t>(r_cnt) * p, 0.0);
      const char trans = 'T';
      const char notrans = 'N';
      const double one = 1.0;
      const double zero = 0.0;
      F77_CALL(dgemm)(
        &trans, &notrans, &r_cnt, &p, &n, &one,
        reg_mat.data(), &n,
        standardized.data(), &n,
        &zero, static_cross.data(), &r_cnt FCONE FCONE
      );
    } else {
      symmetric_crossproduct(standardized, n, p, static_gram);
    }
  }

  const int lag_n_total = static_cast<int>(transition_multiplicity.size());
  std::vector<double> lag_predictor_gram;
  std::vector<double> lag_cross;
  std::vector<double> lag_y_ss_vec;
  std::vector<char> lag_predictor_valid(p, 0);
  std::vector<char> lag_response_valid(p, 0);
  const bool keep_alignment = return_fwl_design && use_lag;
  NumericMatrix fwl_x, fwl_y;
  int fwl_offset = 0;
  int fwl_rows_total = n;
  if (use_lag) {
    int rows = 0;
    for (const LagBranch& branch : lag_branches) {
      rows += static_cast<int>(branch.states.size()) - branch.steps;
    }
    fwl_rows_total = rows;
    if (keep_alignment) {
      fwl_x = NumericMatrix(rows, p);
      fwl_y = NumericMatrix(rows, p);
    }
  }
  if (use_lag) {
    lag_predictor_gram.assign(static_cast<size_t>(p) * p, 0.0);
    lag_cross.assign(static_cast<size_t>(p) * p, 0.0);
    lag_y_ss_vec.assign(p, 0.0);

    for (const LagBranch& branch : lag_branches) {
      const int lag_n = static_cast<int>(branch.states.size()) - branch.steps;

      LagExpression aligned = lag_expression_branch(expression, branch, cores);
      if (keep_alignment) {
        for (int gene = 0; gene < p; ++gene) {
          for (int row = 0; row < lag_n; ++row) {
            const double scale = std::sqrt(branch.transition_weight[row]);
            const size_t position = static_cast<size_t>(gene) * lag_n + row;
            fwl_x(fwl_offset + row, gene) = aligned.x[position] * scale;
            fwl_y(fwl_offset + row, gene) = aligned.y[position] * scale;
          }
        }
        fwl_offset += lag_n;
      }
      for (int gene = 0; gene < p; ++gene) {
        lag_predictor_valid[gene] |= aligned.predictor_valid[gene];
        lag_response_valid[gene] |= aligned.response_valid[gene];
      }

      accumulate_weighted_crossproducts(
        aligned.x,
        aligned.y,
        branch.transition_weight,
        lag_n,
        p,
        lag_predictor_gram,
        lag_cross,
        lag_y_ss_vec
      );
    }
  }

  const int active_n = use_lag ? lag_n_total : n;
  const int active_groups = use_lag ? static_cast<int>(lag_branches.size()) : 1;
  const int active_max_support = std::max(0, std::min(max_support, active_n - active_groups - 1));

  std::vector<std::vector<SparseRawEdge>> per_target_edges(p);
  int thread_error = 0;

  if (use_rect_static) {
    const int r_cnt = static_cast<int>(static_reg_idx.size());
    const GramView gview(static_gram.data(), r_cnt, nullptr, true);
    #pragma omp parallel num_threads(cores) if (cores > 1 && p > 1)
    {
      GreedyWorkspace ws;
      std::vector<double> xty(r_cnt);
      std::vector<char> allowed(r_cnt, 1);
      std::vector<double> support_inverse_buf;
      #pragma omp for schedule(dynamic)
      for (int target = 0; target < p; ++target) {
        if (!target_mask[target] || !static_valid[target]) continue;
        const double y_ss = static_y_ss[target];
        if (y_ss <= 0.0) continue;
        const double* col_ptr = static_cross.data() + static_cast<size_t>(target) * r_cnt;
        std::copy_n(col_ptr, r_cnt, xty.data());
        std::fill(allowed.begin(), allowed.end(), 1);
        const int self_pos = static_reg_pos[target];
        if (self_pos >= 0) allowed[self_pos] = 0;
        const int n_cand = self_pos >= 0 ? (r_cnt - 1) : r_cnt;
        if (n_cand <= 0) continue;

        const TargetFit fit = fit_target_greedy_from_gram_view_ws(
          gview, xty, allowed, self_pos, r_cnt, active_n,
          std::min(active_max_support, n_cand), min_improvement, y_ss,
          ws, ebic_gamma
        );
        if (fit.support.empty()) continue;
        const int selected_count = static_cast<int>(fit.support.size());
        const std::vector<double>* inv_ptr = &fit.support_inverse;
        if (inv_ptr->size() != static_cast<size_t>(selected_count) * selected_count) {
          if (!invert_subset_gram_spd_view(gview, fit.support, support_inverse_buf) &&
              !invert_subset_gram_view(gview, fit.support, support_inverse_buf)) {
            #pragma omp atomic write
            thread_error = 1;
            continue;
          }
          inv_ptr = &support_inverse_buf;
        }
        auto& out_vec = per_target_edges[target];
        out_vec.reserve(selected_count);
        const double tol = 1e-8 * (1.0 + std::fabs(fit.bic));
        for (int selected = 0; selected < selected_count; ++selected) {
          const int local_reg = fit.support[selected];
          const double beta = fit.coefficient[local_reg];
          if (!R_finite(beta) || beta == 0.0) continue;
          const double inv_diag = (*inv_ptr)[static_cast<size_t>(selected) * selected_count + selected];
          if (!R_finite(inv_diag) || inv_diag <= 0.0) {
            #pragma omp atomic write
            thread_error = 2;
            break;
          }
          const double removed_rss = fit.rss + beta * beta / inv_diag;
          const double delta = subset_bic(removed_rss, selected_count - 1, active_n, n_cand, ebic_gamma) - fit.bic;
          if (delta < -tol) {
            #pragma omp atomic write
            thread_error = 3;
            break;
          }
          out_vec.push_back({static_reg_idx[local_reg], target, beta, std::max(0.0, delta), 0.0});
        }
      }
    }
  } else {
    const std::vector<double>& active_gram = use_lag ? lag_predictor_gram : static_gram;
    const std::vector<double>& active_cross = use_lag ? lag_cross : static_gram;
    const std::vector<char>& active_predictor_valid = use_lag ? lag_predictor_valid : static_valid;
    const std::vector<char>& active_response_valid = use_lag ? lag_response_valid : static_valid;
    const GramView gview(active_gram.data(), p, nullptr, true);

    #pragma omp parallel num_threads(cores) if (cores > 1 && p > 1)
    {
      GreedyWorkspace ws;
      std::vector<double> xty(p, 0.0);
      std::vector<char> allowed(p, 1);
      std::vector<double> support_inverse_buf;
      #pragma omp for schedule(dynamic)
      for (int target = 0; target < p; ++target) {
        if (!target_mask[target] || !active_response_valid[target]) continue;
        for (int regulator = 0; regulator < p; ++regulator) {
          xty[regulator] = active_cross[static_cast<size_t>(regulator) * p + target];
        }
        const double y_ss = use_lag ? lag_y_ss_vec[target] : static_y_ss[target];
        if (y_ss <= 0.0) continue;
        std::fill(allowed.begin(), allowed.end(), 1);
        allowed[target] = 0;
        int n_cand = 0;
        for (int regulator = 0; regulator < p; ++regulator) {
          if (!regulator_mask[regulator] || !active_predictor_valid[regulator]) {
            allowed[regulator] = 0;
          } else if (regulator != target) {
            ++n_cand;
          }
        }
        if (n_cand <= 0) continue;

        const TargetFit fit = fit_target_greedy_from_gram_view_ws(
          gview, xty, allowed, target, p, active_n, active_max_support,
          min_improvement, y_ss, ws, ebic_gamma
        );
        if (fit.support.empty()) continue;
        const int selected_count = static_cast<int>(fit.support.size());
        const std::vector<double>* inv_ptr = &fit.support_inverse;
        if (inv_ptr->size() != static_cast<size_t>(selected_count) * selected_count) {
          if (!invert_subset_gram_spd_view(gview, fit.support, support_inverse_buf) &&
              !invert_subset_gram_view(gview, fit.support, support_inverse_buf)) {
            #pragma omp atomic write
            thread_error = 1;
            continue;
          }
          inv_ptr = &support_inverse_buf;
        }
        auto& out_vec = per_target_edges[target];
        out_vec.reserve(selected_count);
        const double tol = 1e-8 * (1.0 + std::fabs(fit.bic));
        for (int selected = 0; selected < selected_count; ++selected) {
          const int regulator = fit.support[selected];
          const double beta = fit.coefficient[regulator];
          if (!R_finite(beta) || beta == 0.0) continue;
          const double inv_diag = (*inv_ptr)[static_cast<size_t>(selected) * selected_count + selected];
          if (!R_finite(inv_diag) || inv_diag <= 0.0) {
            #pragma omp atomic write
            thread_error = 2;
            break;
          }
          const double removed_rss = fit.rss + beta * beta / inv_diag;
          const double delta = subset_bic(removed_rss, selected_count - 1, active_n, n_cand, ebic_gamma) - fit.bic;
          if (delta < -tol) {
            #pragma omp atomic write
            thread_error = 3;
            break;
          }
          out_vec.push_back({regulator, target, beta, std::max(0.0, delta), 0.0});
        }
      }
    }
  }

  if (thread_error == 1) stop("Selected support Gram matrix is not identifiable.");
  if (thread_error == 2) stop("Invalid selected coefficient or inverse Gram diagonal.");
  if (thread_error == 3) stop("Selected support is not deletion-local-optimal.");

  size_t total_selected = 0;
  for (int target = 0; target < p; ++target) {
    total_selected += per_target_edges[target].size();
  }
  std::vector<SparseRawEdge> all_edges;
  all_edges.reserve(total_selected);
  for (int target = 0; target < p; ++target) {
    for (const auto& e : per_target_edges[target]) {
      if (e.regulator != e.target && R_finite(e.beta) && e.beta != 0.0 &&
          R_finite(e.evidence) && e.evidence >= 0.0) {
        all_edges.push_back(e);
      }
    }
  }

  std::sort(all_edges.begin(), all_edges.end(), [p](const SparseRawEdge& a, const SparseRawEdge& b) {
    if (a.evidence != b.evidence) return a.evidence > b.evidence;
    const size_t idx_a = static_cast<size_t>(a.regulator) * p + a.target;
    const size_t idx_b = static_cast<size_t>(b.regulator) * p + b.target;
    return idx_a < idx_b;
  });

  int groups = 0;
  for (size_t i = 0; i < all_edges.size(); ) {
    const double anchor = all_edges[i].evidence;
    size_t j = i + 1;
    while (j < all_edges.size() && same_deletion_evidence(all_edges[j].evidence, anchor)) {
      ++j;
    }
    ++groups;
    i = j;
  }
  int group_index = 0;
  for (size_t i = 0; i < all_edges.size(); ) {
    const double anchor = all_edges[i].evidence;
    size_t j = i + 1;
    while (j < all_edges.size() && same_deletion_evidence(all_edges[j].evidence, anchor)) {
      ++j;
    }
    const double magnitude = 1.0 - (static_cast<double>(group_index) + 0.5) / static_cast<double>(groups);
    for (size_t k = i; k < j; ++k) {
      all_edges[k].weight = all_edges[k].beta < 0.0 ? -magnitude : magnitude;
    }
    ++group_index;
    i = j;
  }

  if (complete_fwl_mode != 0) {
    const std::vector<double>& gram_fwl = use_lag ? lag_predictor_gram : static_gram;
    const std::vector<double>& cross_fwl = use_lag ? lag_cross : static_gram;
    const std::vector<double>& yss_fwl = use_lag ? lag_y_ss_vec : static_y_ss;
    const int n_rank = use_lag ? fwl_rows_total : n;
    const double inv_n = 1.0 / static_cast<double>(std::max(1, n_rank));
    const double eps_r = 1e-12 * static_cast<double>(std::max(1, n_rank));
    std::vector<double> diag_x(p);
    for (int i = 0; i < p; ++i) {
      diag_x[i] = gram_fwl[static_cast<size_t>(i) * p + i];
    }

    std::vector<std::vector<int>> supports_by_tgt(p);
    std::vector<char> sel_flat(static_cast<size_t>(p) * p, 0);
    struct FullRankEdge {
      int regulator;
      int target;
      double weight;
    };
    std::vector<FullRankEdge> ranked_edges;
    ranked_edges.reserve(static_cast<size_t>(p) * (p > 0 ? p - 1 : 0));
    int n_selected_edges = 0;
    for (const auto& e : all_edges) {
      sel_flat[static_cast<size_t>(e.target) * p + e.regulator] = 1;
      const double w_scaled = (e.weight >= 0.0 ? 1.0 : -1.0) * (0.5 + 0.5 * std::fabs(e.weight));
      ranked_edges.push_back({e.regulator, e.target, w_scaled});
      ++n_selected_edges;
    }
    for (int t = 0; t < p; ++t) {
      for (int r = 0; r < p; ++r) {
        if (r != t && sel_flat[static_cast<size_t>(t) * p + r]) {
          supports_by_tgt[t].push_back(r);
        }
      }
    }

    struct TailItem {
      int regulator;
      int target;
      double score;
      int sign;
    };
    std::vector<TailItem> tail_items;
    tail_items.reserve(static_cast<size_t>(p) * (p > 0 ? p - 1 : 0));
    int total_fallbacks = 0;
    std::vector<double> lower, cs, beta, h, z_tmp;
    for (int target = 0; target < p; ++target) {
      const double qy = yss_fwl[target];
      if (!std::isfinite(qy) || qy <= 1e-12) continue;
      const std::vector<int>& S = supports_by_tgt[target];
      const int k = static_cast<int>(S.size());
      bool solved_cond = false;
      if (k > 0) {
        lower.assign(static_cast<size_t>(k) * k, 0.0);
        double scale = 0.0;
        for (int i = 0; i < k; ++i) scale = std::max(scale, std::fabs(diag_x[S[i]]));
        const double tol = 1e-10 * std::max(1.0, scale);
        bool chol_ok = true;
        for (int i = 0; i < k && chol_ok; ++i) {
          const double* g_si = gram_fwl.data() + static_cast<size_t>(S[i]) * p;
          double* li = lower.data() + static_cast<size_t>(i) * k;
          for (int j = 0; j < i; ++j) {
            const double* lj = lower.data() + static_cast<size_t>(j) * k;
            double sum = g_si[S[j]];
            for (int m = 0; m < j; ++m) sum -= li[m] * lj[m];
            li[j] = sum / lj[j];
          }
          double diag = diag_x[S[i]];
          for (int m = 0; m < i; ++m) diag -= li[m] * li[m];
          if (!std::isfinite(diag) || diag <= tol) {
            chol_ok = false;
            break;
          }
          li[i] = std::sqrt(diag);
        }
        if (chol_ok) {
          cs.resize(k);
          for (int i = 0; i < k; ++i) cs[i] = cross_fwl[static_cast<size_t>(S[i]) * p + target];
          cholesky_solve_from_lower_ws(lower, cs, k, beta, z_tmp);
          double explained = 0.0;
          for (int i = 0; i < k; ++i) explained += beta[i] * cs[i];
          const double R = std::max(qy - explained, eps_r);
          const double log_num = std::max(R * inv_n, 1e-12);
          h.resize(k);
          for (int u = 0; u < p; ++u) {
            if (u == target || sel_flat[static_cast<size_t>(target) * p + u]) continue;
            const double* g_u = gram_fwl.data() + static_cast<size_t>(u) * p;
            double dot_beta = 0.0;
            double h_norm2 = 0.0;
            for (int i = 0; i < k; ++i) {
              const double g_su = g_u[S[i]];
              dot_beta += g_su * beta[i];
              const double* li = lower.data() + static_cast<size_t>(i) * k;
              double sum = g_su;
              for (int j = 0; j < i; ++j) sum -= li[j] * h[j];
              const double hi = sum / li[i];
              h[i] = hi;
              h_norm2 += hi * hi;
            }
            const double r_num = cross_fwl[static_cast<size_t>(u) * p + target] - dot_beta;
            const double r_den_raw = diag_x[u] - h_norm2;
            const double tol_u = 1e-10 * std::max(1.0, std::fabs(diag_x[u]));
            if (!std::isfinite(r_den_raw) || r_den_raw <= tol_u) continue;
            const double u_gain = (r_num * r_num) / r_den_raw;
            const double lrt = static_cast<double>(n_rank) *
              std::log(log_num / std::max((R - u_gain) * inv_n, 1e-12));
            if (std::isfinite(lrt) && lrt > 0.0) {
              tail_items.push_back({u, target, lrt, r_num >= 0.0 ? 1 : -1});
            }
          }
          solved_cond = true;
        } else {
          ++total_fallbacks;
        }
      }
      if (!solved_cond) {
        const double log_num = std::max(qy * inv_n, 1e-12);
        for (int u = 0; u < p; ++u) {
          if (u == target || sel_flat[static_cast<size_t>(target) * p + u]) continue;
          const double r_num = cross_fwl[static_cast<size_t>(u) * p + target];
          const double r_den_raw = diag_x[u];
          const double tol_u = 1e-10 * std::max(1.0, std::fabs(r_den_raw));
          if (!std::isfinite(r_den_raw) || r_den_raw <= tol_u) continue;
          const double u_gain = (r_num * r_num) / r_den_raw;
          const double lrt = static_cast<double>(n_rank) *
            std::log(log_num / std::max((qy - u_gain) * inv_n, 1e-12));
          if (std::isfinite(lrt) && lrt > 0.0) {
            tail_items.push_back({u, target, lrt, r_num >= 0.0 ? 1 : -1});
          }
        }
      }
    }

    const size_t n_tail = tail_items.size();
    if (n_tail > 0) {
      std::vector<size_t> t_ord(n_tail);
      for (size_t i = 0; i < n_tail; ++i) t_ord[i] = i;
      std::sort(t_ord.begin(), t_ord.end(), [&](size_t a, size_t b) {
        return tail_items[a].score < tail_items[b].score;
      });
      const double denom = static_cast<double>(n_tail + 1);
      for (size_t i = 0; i < n_tail; ) {
        size_t j = i + 1;
        while (j < n_tail && tail_items[t_ord[j]].score == tail_items[t_ord[i]].score) ++j;
        const double avg_rank = 0.5 * static_cast<double>(i + 1 + j);
        const double mag = 0.499999 * avg_rank / denom;
        for (size_t k_i = i; k_i < j; ++k_i) {
          const auto& it = tail_items[t_ord[k_i]];
          ranked_edges.push_back({it.regulator, it.target, it.sign > 0 ? mag : -mag});
        }
        i = j;
      }
    }

    std::sort(ranked_edges.begin(), ranked_edges.end(), [](const FullRankEdge& a, const FullRankEdge& b) {
      const double aa = std::fabs(a.weight);
      const double bb = std::fabs(b.weight);
      if (aa != bb) return aa > bb;
      if (a.regulator != b.regulator) return a.regulator < b.regulator;
      return a.target < b.target;
    });

    CharacterVector out_reg(ranked_edges.size());
    CharacterVector out_tgt(ranked_edges.size());
    NumericVector out_w(ranked_edges.size());
    for (size_t i = 0; i < ranked_edges.size(); ++i) {
      out_reg[i] = gene_names[ranked_edges[i].regulator];
      out_tgt[i] = gene_names[ranked_edges[i].target];
      out_w[i] = ranked_edges[i].weight;
    }
    DataFrame full_net = DataFrame::create(
      _["regulator"] = out_reg,
      _["target"] = out_tgt,
      _["weight"] = out_w,
      _["stringsAsFactors"] = false
    );
    full_net.attr("n_selected") = n_selected_edges;
    full_net.attr("singular_fallbacks") = total_fallbacks;
    return full_net;
  }

  std::sort(all_edges.begin(), all_edges.end(), [](const SparseRawEdge& left, const SparseRawEdge& right) {
    const double left_abs = std::fabs(left.weight);
    const double right_abs = std::fabs(right.weight);
    if (left_abs != right_abs) return left_abs > right_abs;
    if (left.regulator != right.regulator) return left.regulator < right.regulator;
    return left.target < right.target;
  });

  CharacterVector regulators(all_edges.size());
  CharacterVector targets(all_edges.size());
  NumericVector standardized_betas(all_edges.size());
  NumericVector deletion_delta_bics(all_edges.size());
  NumericVector weights(all_edges.size());
  for (size_t i = 0; i < all_edges.size(); ++i) {
    regulators[i] = gene_names[all_edges[i].regulator];
    targets[i] = gene_names[all_edges[i].target];
    standardized_betas[i] = all_edges[i].beta;
    deletion_delta_bics[i] = all_edges[i].evidence;
    weights[i] = all_edges[i].weight;
  }

  DataFrame network = DataFrame::create(
    _["regulator"] = regulators,
    _["target"] = targets,
    _["standardized_beta"] = standardized_betas,
    _["deletion_delta_bic"] = deletion_delta_bics,
    _["weight"] = weights,
    _["stringsAsFactors"] = false
  );
  if (return_fwl_design) {
    if (fwl_design_mode >= 2) {
      if (keep_alignment) {
        NumericMatrix g_out(p, p);
        NumericMatrix c_out(p, p);
        NumericVector q_out(p);
        std::copy_n(lag_predictor_gram.data(), static_cast<size_t>(p) * p, g_out.begin());
        for (int col = 0; col < p; ++col) {
          q_out[col] = lag_y_ss_vec[col];
          for (int row = 0; row < p; ++row) {
            c_out(row, col) = lag_cross[static_cast<size_t>(row) * p + col];
          }
        }
        network.attr("fwl_design") = List::create(
          _["lagged"] = true, _["x"] = fwl_x, _["y"] = fwl_y,
          _["gram"] = g_out, _["cross"] = c_out, _["y_ss"] = q_out, _["n_rank"] = fwl_rows_total
        );
      } else {
        NumericMatrix g_out(p, p);
        NumericVector q_out(p);
        std::copy_n(static_gram.data(), static_cast<size_t>(p) * p, g_out.begin());
        for (int col = 0; col < p; ++col) {
          q_out[col] = static_y_ss[col];
        }
        network.attr("fwl_design") = List::create(
          _["lagged"] = false, _["gram"] = g_out, _["cross"] = g_out, _["y_ss"] = q_out, _["n_rank"] = n
        );
      }
    } else if (keep_alignment) {
      network.attr("fwl_design") = List::create(
        _["lagged"] = true, _["x"] = fwl_x, _["y"] = fwl_y
      );
    } else {
      network.attr("fwl_design") = List::create(_["lagged"] = false);
    }
  }
  return network;
}

struct BatchTargetResult {
  std::vector<int> predictors;
  std::vector<double> betas;
  std::vector<double> delta_bics;
  int candidate_size = 0;
  int support_size = 0;
  double rss = NA_REAL;
  double bic = NA_REAL;
  int status_code = 0;
  int error_code = 0;
};

static bool gram_is_finite_and_symmetric(const double* gram_values, int p, bool& exact_sym) {
  exact_sym = true;
  for (int col = 0; col < p; ++col) {
    const double* col_ptr = gram_values + static_cast<size_t>(col) * p;
    for (int row = 0; row <= col; ++row) {
      const double a = col_ptr[row];
      const double b = gram_values[static_cast<size_t>(row) * p + col];
      if (!std::isfinite(a) || !std::isfinite(b)) {
        return false;
      }
      if (a != b) {
        exact_sym = false;
        if (std::fabs(a - b) > 1e-12 * (1.0 + std::fabs(a))) {
          return false;
        }
      }
    }
  }
  return true;
}

// [[Rcpp::export]]
List solve_greedy_l0_batch(
    NumericMatrix gram_matrix,
    NumericMatrix xty_matrix,
    NumericVector y_ss,
    List candidate_predictors,
    int n_obs,
    int max_support_size,
    double min_improvement,
    int cores = 1,
    double ebic_gamma = 0.0
) {
  const int p = gram_matrix.nrow();
  const int targets = xty_matrix.ncol();
  if (p < 1 || gram_matrix.ncol() != p || xty_matrix.nrow() != p ||
      y_ss.size() != targets || candidate_predictors.size() != targets ||
      n_obs < 3) {
    stop("Invalid batch dimensions.");
  }

  const double* gram_values = gram_matrix.begin();
  const double* xty_values = xty_matrix.begin();
  const double* y_ss_values = y_ss.begin();
  const double min_imp = std::max(0.0, min_improvement);
  const double gamma = std::max(0.0, ebic_gamma);
  [[maybe_unused]] const int n_threads = std::max(1, cores);

  std::vector<std::vector<int>> all_candidates(targets);
  std::vector<int> seen(p, -1);
  for (int target = 0; target < targets; ++target) {
    IntegerVector supplied = candidate_predictors[target];
    std::vector<int>& cand = all_candidates[target];
    cand.reserve(supplied.size());
    const double* target_xty = xty_values + static_cast<size_t>(target) * p;
    for (int index = 0; index < supplied.size(); ++index) {
      const int supplied_index = supplied[index];
      if (supplied_index == NA_INTEGER || supplied_index < 1 || supplied_index > p) {
        stop("Candidate predictor indices must be unique and one-based.");
      }
      const int predictor = supplied_index - 1;
      if (seen[predictor] == target) {
        stop("Candidate predictor indices must be unique and one-based.");
      }
      seen[predictor] = target;
      const double diagonal = gram_values[static_cast<size_t>(predictor) * p + predictor];
      const double cross = target_xty[predictor];
      if (!std::isfinite(diagonal) || !std::isfinite(cross)) {
        stop("Batch Gram and cross-products must be finite.");
      }
      if (diagonal > 0.0) {
        cand.push_back(predictor);
      }
    }
  }

  const size_t gram_elems = static_cast<size_t>(p) * p;
  bool exact_sym_gram = false;
  bool fast_symmetric_gram = (gram_elems <= 16 * 1024 * 1024) &&
    gram_is_finite_and_symmetric(gram_values, p, exact_sym_gram);
  std::vector<double> shared_row_gram;
  bool use_shared_row = false;
  if (!fast_symmetric_gram && targets > 1 && gram_elems <= 16 * 1024 * 1024) {
    const bool all_fin = std::all_of(
      gram_values, gram_values + gram_elems,
      [](double value) { return std::isfinite(value); }
    );
    if (all_fin) {
      shared_row_gram.resize(gram_elems);
      for (int row = 0; row < p; ++row) {
        for (int column = 0; column < p; ++column) {
          shared_row_gram[static_cast<size_t>(row) * p + column] =
            gram_values[static_cast<size_t>(column) * p + row];
        }
      }
      use_shared_row = true;
    }
  }

  std::vector<BatchTargetResult> results(targets);

  #pragma omp parallel num_threads(n_threads) if (n_threads > 1 && targets > 1)
  {
    GreedyWorkspace ws;
    std::vector<double> local_xty;
    std::vector<double> local_gram;
    std::vector<char> allowed;
    std::vector<double> support_inverse_buf;

    #pragma omp for schedule(dynamic)
    for (int target = 0; target < targets; ++target) {
      BatchTargetResult& res = results[target];
      const std::vector<int>& candidate = all_candidates[target];
      const int k = static_cast<int>(candidate.size());
      res.candidate_size = k;
      if (k == 0) {
        res.status_code = 1;
        continue;
      }
      const double target_yss = y_ss_values[target];
      if (!std::isfinite(target_yss) || target_yss <= 0.0) {
        res.status_code = 2;
        continue;
      }

      const double* target_xty = xty_values + static_cast<size_t>(target) * p;
      local_xty.resize(k);
      for (int left = 0; left < k; ++left) {
        local_xty[left] = target_xty[candidate[left]];
      }

      const double* g_ptr = nullptr;
      int g_stride = 0;
      const int* g_map = nullptr;
      bool g_sym = false;
      if (fast_symmetric_gram) {
        g_ptr = gram_values;
        g_stride = p;
        g_map = candidate.data();
        g_sym = exact_sym_gram;
      } else if (use_shared_row) {
        g_ptr = shared_row_gram.data();
        g_stride = p;
        g_map = candidate.data();
        g_sym = false;
      } else {
        local_gram.resize(static_cast<size_t>(k) * k);
        bool non_finite_gram = false;
        for (int right = 0; right < k && !non_finite_gram; ++right) {
          const double* source = gram_values + static_cast<size_t>(candidate[right]) * p;
          for (int left = 0; left < k; ++left) {
            const double value = source[candidate[left]];
            if (!std::isfinite(value)) {
              non_finite_gram = true;
              break;
            }
            local_gram[static_cast<size_t>(left) * k + right] = value;
          }
        }
        if (non_finite_gram) {
          res.error_code = 1;
          continue;
        }
        g_ptr = local_gram.data();
        g_stride = k;
        g_map = nullptr;
        g_sym = false;
      }

      const GramView gview(g_ptr, g_stride, g_map, g_sym);
      allowed.assign(k, 1);
      const int requested_support = max_support_size <= 0
        ? k
        : std::min(max_support_size, k);
      const int support_cap = std::max(0, std::min(requested_support, n_obs - 2));
      const TargetFit fit = fit_target_greedy_from_gram_view_ws(
        gview, local_xty, allowed, -1, k, n_obs, support_cap,
        min_imp, target_yss, ws, gamma
      );
      res.rss = fit.rss;
      res.bic = fit.bic;
      res.support_size = static_cast<int>(fit.support.size());
      res.status_code = fit.support.empty() ? 3 : 4;
      if (fit.support.empty()) {
        continue;
      }

      const int selected_count = static_cast<int>(fit.support.size());
      const std::vector<double>* inv_ptr = &fit.support_inverse;
      if (inv_ptr->size() != static_cast<size_t>(selected_count) * selected_count) {
        if (!invert_subset_gram_spd_view(gview, fit.support, support_inverse_buf) &&
            !invert_subset_gram_view(gview, fit.support, support_inverse_buf)) {
          res.error_code = 2;
          continue;
        }
        inv_ptr = &support_inverse_buf;
      }

      res.predictors.reserve(selected_count);
      res.betas.reserve(selected_count);
      res.delta_bics.reserve(selected_count);
      const double tol = 1e-8 * (1.0 + std::fabs(fit.bic));
      for (int selected = 0; selected < selected_count; ++selected) {
        const int local_predictor = fit.support[selected];
        const double beta = fit.coefficient[local_predictor];
        if (!std::isfinite(beta) || beta == 0.0) {
          res.error_code = 3;
          break;
        }
        const double inverse_diagonal = (*inv_ptr)[
          static_cast<size_t>(selected) * selected_count + selected
        ];
        if (!std::isfinite(inverse_diagonal) || inverse_diagonal <= 0.0) {
          res.error_code = 3;
          break;
        }
        const double removed_rss = fit.rss + beta * beta / inverse_diagonal;
        const double delta = subset_bic(removed_rss, selected_count - 1, n_obs, k, gamma) - fit.bic;
        if (delta < -tol) {
          res.error_code = 4;
          break;
        }
        res.predictors.push_back(candidate[local_predictor] + 1);
        res.betas.push_back(beta);
        res.delta_bics.push_back(std::max(0.0, delta));
      }
    }
  }

  for (int target = 0; target < targets; ++target) {
    if (results[target].error_code == 1) stop("Batch Gram matrix must be finite.");
    if (results[target].error_code == 2) stop("Selected support Gram matrix is not identifiable.");
    if (results[target].error_code == 3) stop("Invalid selected coefficient or inverse Gram diagonal.");
    if (results[target].error_code == 4) stop("Selected support is not deletion-local-optimal.");
  }

  size_t total_edges = 0;
  for (int target = 0; target < targets; ++target) {
    total_edges += results[target].predictors.size();
  }
  std::vector<int> edge_predictor;
  std::vector<int> edge_target;
  std::vector<double> edge_beta;
  std::vector<double> edge_delta_bic;
  edge_predictor.reserve(total_edges);
  edge_target.reserve(total_edges);
  edge_beta.reserve(total_edges);
  edge_delta_bic.reserve(total_edges);

  IntegerVector candidate_size(targets);
  IntegerVector support_size(targets);
  NumericVector rss(targets, NA_REAL);
  NumericVector bic(targets, NA_REAL);
  CharacterVector status(targets, "unprocessed");

  for (int target = 0; target < targets; ++target) {
    const BatchTargetResult& res = results[target];
    candidate_size[target] = res.candidate_size;
    support_size[target] = res.support_size;
    rss[target] = res.rss;
    bic[target] = res.bic;
    if (res.status_code == 1) status[target] = "no_variable_candidate";
    else if (res.status_code == 2) status[target] = "constant_response";
    else if (res.status_code == 3) status[target] = "empty_support";
    else if (res.status_code == 4) status[target] = "fit";
    for (size_t i = 0; i < res.predictors.size(); ++i) {
      edge_predictor.push_back(res.predictors[i]);
      edge_target.push_back(target + 1);
      edge_beta.push_back(res.betas[i]);
      edge_delta_bic.push_back(res.delta_bics[i]);
    }
  }

  return List::create(
    _["predictor_index"] = wrap(edge_predictor),
    _["target_index"] = wrap(edge_target),
    _["standardized_beta"] = wrap(edge_beta),
    _["deletion_delta_bic"] = wrap(edge_delta_bic),
    _["candidate_size"] = candidate_size,
    _["support_size"] = support_size,
    _["rss"] = rss,
    _["bic"] = bic,
    _["status"] = status,
    _["n_obs"] = n_obs
  );
}

struct FwlTargetResult {
  std::vector<int> predictors;
  std::vector<double> scores;
  std::vector<int> signs;
  int singular_fallback = 0;
};

// [[Rcpp::export]]
List compute_fwl_tail_cpp(
    NumericMatrix gram_matrix,
    NumericMatrix xty_matrix,
    NumericVector y_ss,
    List support_indices,
    List candidate_predictors,
    int n_obs,
    int cores = 1
) {
  const int p = gram_matrix.nrow();
  const int targets = xty_matrix.ncol();
  if (p < 1 || gram_matrix.ncol() != p || xty_matrix.nrow() != p ||
      y_ss.size() != targets || support_indices.size() != targets ||
      candidate_predictors.size() != targets || n_obs < 2) {
    stop("Invalid FWL tail dimensions.");
  }

  const double* gram_values = gram_matrix.begin();
  const double* xty_values = xty_matrix.begin();
  const double* y_ss_values = y_ss.begin();
  [[maybe_unused]] const int n_threads = std::max(1, cores);
  const double inv_n = 1.0 / static_cast<double>(n_obs);
  const double eps_r = 1e-12 * static_cast<double>(n_obs);

  std::vector<std::vector<int>> all_supports(targets);
  std::vector<std::vector<int>> all_unselected(targets);
  std::vector<char> in_support(p, 0);
  for (int target = 0; target < targets; ++target) {
    IntegerVector sup = support_indices[target];
    std::vector<int>& s_vec = all_supports[target];
    s_vec.reserve(sup.size());
    for (int i = 0; i < sup.size(); ++i) {
      const int idx = sup[i];
      if (idx == NA_INTEGER || idx < 1 || idx > p) {
        stop("Support indices must be one-based and within bounds.");
      }
      if (!in_support[idx - 1]) {
        in_support[idx - 1] = 1;
        s_vec.push_back(idx - 1);
      }
    }
    IntegerVector cand = candidate_predictors[target];
    std::vector<int>& u_vec = all_unselected[target];
    u_vec.reserve(cand.size());
    for (int i = 0; i < cand.size(); ++i) {
      const int idx = cand[i];
      if (idx == NA_INTEGER || idx < 1 || idx > p) {
        stop("Candidate indices must be one-based and within bounds.");
      }
      if (!in_support[idx - 1]) {
        u_vec.push_back(idx - 1);
      }
    }
    for (int s : s_vec) {
      in_support[s] = 0;
    }
  }

  std::vector<double> diag_x(p);
  for (int i = 0; i < p; ++i) {
    diag_x[i] = gram_values[static_cast<size_t>(i) * p + i];
  }

  std::vector<FwlTargetResult> results(targets);

  #pragma omp parallel for num_threads(n_threads) schedule(dynamic) if (n_threads > 1 && targets > 1)
  for (int target = 0; target < targets; ++target) {
    const double qy = y_ss_values[target];
    if (!std::isfinite(qy) || qy <= 1e-12) {
      continue;
    }
    const std::vector<int>& S = all_supports[target];
    const std::vector<int>& U = all_unselected[target];
    if (U.empty()) {
      continue;
    }
    const double* c_col = xty_values + static_cast<size_t>(target) * p;
    FwlTargetResult& res = results[target];
    res.predictors.reserve(U.size());
    res.scores.reserve(U.size());
    res.signs.reserve(U.size());

    const int k = static_cast<int>(S.size());
    bool solved_conditional = false;
    if (k > 0) {
      std::vector<double> lower(static_cast<size_t>(k) * k, 0.0);
      double scale = 0.0;
      for (int i = 0; i < k; ++i) {
        scale = std::max(scale, std::fabs(diag_x[S[i]]));
      }
      const double tol = 1e-10 * std::max(1.0, scale);
      bool chol_ok = true;
      for (int i = 0; i < k && chol_ok; ++i) {
        const double* g_si = gram_values + static_cast<size_t>(S[i]) * p;
        double* li = lower.data() + static_cast<size_t>(i) * k;
        for (int j = 0; j < i; ++j) {
          const double* lj = lower.data() + static_cast<size_t>(j) * k;
          double sum = g_si[S[j]];
          for (int m = 0; m < j; ++m) {
            sum -= li[m] * lj[m];
          }
          li[j] = sum / lj[j];
        }
        double diag = diag_x[S[i]];
        for (int m = 0; m < i; ++m) {
          diag -= li[m] * li[m];
        }
        if (!std::isfinite(diag) || diag <= tol) {
          chol_ok = false;
          break;
        }
        li[i] = std::sqrt(diag);
      }

      if (chol_ok) {
        std::vector<double> cs(k);
        for (int i = 0; i < k; ++i) {
          cs[i] = c_col[S[i]];
        }
        std::vector<double> beta;
        cholesky_solve_from_lower(lower, cs, k, beta);
        double explained = 0.0;
        for (int i = 0; i < k; ++i) {
          explained += beta[i] * cs[i];
        }
        const double R = std::max(qy - explained, eps_r);
        const double log_num = std::max(R * inv_n, 1e-12);
        std::vector<double> h(k);
        for (int u : U) {
          const double* g_u = gram_values + static_cast<size_t>(u) * p;
          double dot_beta = 0.0;
          double h_norm2 = 0.0;
          for (int i = 0; i < k; ++i) {
            const double g_su = g_u[S[i]];
            dot_beta += g_su * beta[i];
            const double* li = lower.data() + static_cast<size_t>(i) * k;
            double sum = g_su;
            for (int j = 0; j < i; ++j) {
              sum -= li[j] * h[j];
            }
            const double hi = sum / li[i];
            h[i] = hi;
            h_norm2 += hi * hi;
          }
          const double r_num = c_col[u] - dot_beta;
          const double r_den_raw = diag_x[u] - h_norm2;
          const double tol_u = 1e-10 * std::max(1.0, std::fabs(diag_x[u]));
          if (!std::isfinite(r_den_raw) || r_den_raw <= tol_u) {
            continue;
          }
          const double u_gain = (r_num * r_num) / r_den_raw;
          const double lrt = static_cast<double>(n_obs) *
            std::log(log_num / std::max((R - u_gain) * inv_n, 1e-12));
          if (std::isfinite(lrt) && lrt > 0.0) {
            res.predictors.push_back(u + 1);
            res.scores.push_back(lrt);
            res.signs.push_back(r_num >= 0.0 ? 1 : -1);
          }
        }
        solved_conditional = true;
      } else {
        res.singular_fallback = 1;
      }
    }

    if (!solved_conditional) {
      const double log_num = std::max(qy * inv_n, 1e-12);
      for (int u : U) {
        const double r_num = c_col[u];
        const double r_den_raw = diag_x[u];
        const double tol_u = 1e-10 * std::max(1.0, std::fabs(r_den_raw));
        if (!std::isfinite(r_den_raw) || r_den_raw <= tol_u) {
          continue;
        }
        const double u_gain = (r_num * r_num) / r_den_raw;
        const double lrt = static_cast<double>(n_obs) *
          std::log(log_num / std::max((qy - u_gain) * inv_n, 1e-12));
        if (std::isfinite(lrt) && lrt > 0.0) {
          res.predictors.push_back(u + 1);
          res.scores.push_back(lrt);
          res.signs.push_back(r_num >= 0.0 ? 1 : -1);
        }
      }
    }
  }

  size_t total_tail = 0;
  int total_fallbacks = 0;
  for (int target = 0; target < targets; ++target) {
    total_tail += results[target].predictors.size();
    total_fallbacks += results[target].singular_fallback;
  }
  IntegerVector out_pred(total_tail);
  IntegerVector out_tgt(total_tail);
  NumericVector out_score(total_tail);
  IntegerVector out_sign(total_tail);
  size_t pos = 0;
  for (int target = 0; target < targets; ++target) {
    const FwlTargetResult& res = results[target];
    for (size_t i = 0; i < res.predictors.size(); ++i) {
      out_pred[pos] = res.predictors[i];
      out_tgt[pos] = target + 1;
      out_score[pos] = res.scores[i];
      out_sign[pos] = res.signs[i];
      ++pos;
    }
  }
  return List::create(
    _["predictor_index"] = out_pred,
    _["target_index"] = out_tgt,
    _["score"] = out_score,
    _["sign"] = out_sign,
    _["singular_fallbacks"] = total_fallbacks
  );
}
