#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

#include "greedy_l0.h"

using namespace Rcpp;

static bool same_deletion_evidence(double value, double anchor) {
  return std::fabs(value - anchor) <= 1e-12 * (1.0 + std::fabs(anchor));
}

static std::vector<double> signed_deletion_rank_scores(
    const std::vector<double>& beta,
    const std::vector<double>& evidence) {
  std::vector<double> scores(beta.size(), 0.0);
  std::vector<int> selected;
  selected.reserve(beta.size());
  for (int i = 0; i < static_cast<int>(beta.size()); ++i) {
    if (R_finite(beta[i]) && beta[i] != 0.0 &&
        R_finite(evidence[i]) && evidence[i] >= 0.0) {
      selected.push_back(i);
    }
  }
  std::sort(selected.begin(), selected.end(), [&](int left, int right) {
    if (evidence[left] != evidence[right]) {
      return evidence[left] > evidence[right];
    }
    return left < right;
  });
  int groups = 0;
  for (int i = 0; i < static_cast<int>(selected.size()); ) {
    const double anchor = evidence[selected[i]];
    int j = i + 1;
    while (j < static_cast<int>(selected.size()) &&
           same_deletion_evidence(evidence[selected[j]], anchor)) {
      ++j;
    }
    ++groups;
    i = j;
  }
  int group_index = 0;
  for (int i = 0; i < static_cast<int>(selected.size()); ) {
    const double anchor = evidence[selected[i]];
    int j = i + 1;
    while (j < static_cast<int>(selected.size()) &&
           same_deletion_evidence(evidence[selected[j]], anchor)) {
      ++j;
    }
    const double magnitude = 1.0 -
      (static_cast<double>(group_index) + 0.5) /
      static_cast<double>(groups);
    for (int k = i; k < j; ++k) {
      const int index = selected[k];
      scores[index] = beta[index] < 0.0 ? -magnitude : magnitude;
    }
    ++group_index;
    i = j;
  }
  return scores;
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
  const bool return_fwl_design = list_int_or_default(params, "return_fwl_design", 0) != 0;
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

  std::vector<std::string> regulators;
  std::vector<std::string> targets;
  std::vector<double> standardized_betas;
  std::vector<double> deletion_delta_bics;
  std::vector<double> weights;
  regulators.reserve(static_cast<size_t>(p) * std::max(max_support, 0));
  targets.reserve(static_cast<size_t>(p) * std::max(max_support, 0));
  standardized_betas.reserve(static_cast<size_t>(p) * std::max(max_support, 0));
  deletion_delta_bics.reserve(static_cast<size_t>(p) * std::max(max_support, 0));
  weights.reserve(static_cast<size_t>(p) * std::max(max_support, 0));

  std::vector<double> core_raw(static_cast<size_t>(p) * p, 0.0);
  std::vector<double> core_evidence(static_cast<size_t>(p) * p, 0.0);

  std::vector<double> static_gram;
  std::vector<char> static_valid(p, 0);
  if (!use_lag) {
    std::vector<double> standardized(
      static_cast<size_t>(p) * static_cast<size_t>(n),
      0.0
    );
    #pragma omp parallel for num_threads(cores)
    for (int gene = 0; gene < p; ++gene) {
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
      for (int cell = 0; cell < n; ++cell) {
        standardized[static_cast<size_t>(gene) * n + cell] /= scale;
      }
    }

    symmetric_crossproduct(standardized, n, p, static_gram);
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
  if (keep_alignment) {
    int rows = 0;
    for (const LagBranch& branch : lag_branches) {
      rows += static_cast<int>(branch.states.size()) - branch.steps;
    }
    fwl_x = NumericMatrix(rows, p);
    fwl_y = NumericMatrix(rows, p);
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

  const std::vector<double>& active_gram = use_lag
    ? lag_predictor_gram
    : static_gram;
  const std::vector<double>& active_cross = use_lag
    ? lag_cross
    : static_gram;
  const std::vector<char>& active_predictor_valid = use_lag
    ? lag_predictor_valid
    : static_valid;
  const std::vector<char>& active_response_valid = use_lag
    ? lag_response_valid
    : static_valid;
  const int active_n = use_lag ? lag_n_total : n;
  const int active_groups = use_lag
    ? static_cast<int>(lag_branches.size())
    : 1;
  const int active_max_support = std::max(
    0,
    std::min(max_support, active_n - active_groups - 1)
  );

  #pragma omp parallel for num_threads(cores) schedule(dynamic)
  for (int target = 0; target < p; ++target) {
    if (!target_mask[target] || !active_response_valid[target]) {
      continue;
    }
    std::vector<double> xty(p, 0.0);
    for (int regulator = 0; regulator < p; ++regulator) {
      xty[regulator] = active_cross[static_cast<size_t>(regulator) * p + target];
    }
    const double y_ss = use_lag
      ? lag_y_ss_vec[target]
      : static_gram[static_cast<size_t>(target) * p + target];
    if (y_ss <= 0.0) {
      continue;
    }
    std::vector<char> allowed(p, 1);
    allowed[target] = 0;
    for (int regulator = 0; regulator < p; ++regulator) {
      if (!regulator_mask[regulator] || !active_predictor_valid[regulator]) {
        allowed[regulator] = 0;
      }
    }

    const TargetFit fit = fit_target_greedy_from_gram(
      active_gram,
      xty,
      allowed,
      target,
      p,
      active_n,
      active_max_support,
      min_improvement,
      y_ss
    );
    if (!fit.support.empty()) {
      std::vector<double> support_inverse;
      if (!invert_subset_gram(active_gram, fit.support, p, support_inverse)) {
        stop("Selected support Gram matrix is not identifiable.");
      }
      const int selected_count = static_cast<int>(fit.support.size());
      for (int selected = 0; selected < selected_count; ++selected) {
        const int regulator = fit.support[selected];
        const double beta = fit.coefficient[regulator];
        const double inverse_diagonal = support_inverse[
          static_cast<size_t>(selected) * selected_count + selected
        ];
        const double delta_bic = selected_deletion_delta_bic(
          beta, inverse_diagonal, fit, selected_count, active_n
        );
        const size_t edge_index =
          static_cast<size_t>(regulator) * p + target;
        core_raw[edge_index] = beta;
        core_evidence[edge_index] = delta_bic;
      }
    }
  }

  const std::vector<double> network_scores =
    signed_deletion_rank_scores(core_raw, core_evidence);
  std::vector<NetworkEdge> edges;
  edges.reserve(static_cast<size_t>(p) * std::max(max_support, 0));
  for (int target = 0; target < p; ++target) {
    if (!target_mask[target]) {
      continue;
    }
    for (int regulator = 0; regulator < p; ++regulator) {
      const double weight = network_scores[static_cast<size_t>(regulator) * p + target];
      if (regulator != target && weight != 0.0) {
        edges.push_back({regulator, target, weight});
      }
    }
  }
  std::sort(edges.begin(), edges.end(), [](const NetworkEdge& left, const NetworkEdge& right) {
    const double left_abs = std::fabs(left.weight);
    const double right_abs = std::fabs(right.weight);
    if (left_abs != right_abs) {
      return left_abs > right_abs;
    }
    if (left.regulator != right.regulator) {
      return left.regulator < right.regulator;
    }
    return left.target < right.target;
  });
  for (const NetworkEdge& edge : edges) {
    regulators.push_back(as<std::string>(gene_names[edge.regulator]));
    targets.push_back(as<std::string>(gene_names[edge.target]));
    const size_t edge_index =
      static_cast<size_t>(edge.regulator) * p + edge.target;
    standardized_betas.push_back(core_raw[edge_index]);
    deletion_delta_bics.push_back(core_evidence[edge_index]);
    weights.push_back(edge.weight);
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
    if (keep_alignment) {
      network.attr("fwl_design") = List::create(
        _["lagged"] = true, _["x"] = fwl_x, _["y"] = fwl_y
      );
    } else {
      network.attr("fwl_design") = List::create(_["lagged"] = false);
    }
  }
  return network;
}

static void copy_candidate_gram(
    const double* gram_values,
    int p,
    const std::vector<int>& candidate,
    std::vector<double>& local_gram
) {
  const int k = static_cast<int>(candidate.size());
  for (int first_left = 0; first_left < k; first_left += 32) {
    const int last_left = std::min(k, first_left + 32);
    for (int first_right = 0; first_right < k; first_right += 32) {
      const int last_right = std::min(k, first_right + 32);
      for (int right = first_right; right < last_right; ++right) {
        const double* source = gram_values + static_cast<size_t>(candidate[right]) * p;
        for (int left = first_left; left < last_left; ++left) {
          const double value = source[candidate[left]];
          if (!std::isfinite(value)) stop("Batch Gram matrix must be finite.");
          local_gram[static_cast<size_t>(left) * k + right] = value;
        }
      }
    }
  }
}

// [[Rcpp::export]]
List solve_greedy_l0_batch(
    NumericMatrix gram_matrix,
    NumericMatrix xty_matrix,
    NumericVector y_ss,
    List candidate_predictors,
    int n_obs,
    int max_support_size,
    double min_improvement
) {
  const int p = gram_matrix.nrow();
  const int targets = xty_matrix.ncol();
  if (p < 1 || gram_matrix.ncol() != p || xty_matrix.nrow() != p ||
      y_ss.size() != targets || candidate_predictors.size() != targets ||
      n_obs < 3) {
    stop("Invalid batch dimensions.");
  }

  std::vector<int> edge_predictor;
  std::vector<int> edge_target;
  std::vector<double> edge_beta;
  std::vector<double> edge_delta_bic;
  IntegerVector candidate_size(targets);
  IntegerVector support_size(targets);
  NumericVector rss(targets, NA_REAL);
  NumericVector bic(targets, NA_REAL);
  CharacterVector status(targets, "unprocessed");

  const double* gram_values = gram_matrix.begin();
  const double* xty_values = xty_matrix.begin();
  std::vector<int> candidate;
  std::vector<int> seen(p, -1);
  std::vector<double> local_gram;
  std::vector<double> local_xty;
  std::vector<char> allowed;
  std::vector<double> support_inverse;

  size_t elements_until_scan = static_cast<size_t>(p) * p;
  bool scanned_shared_gram = targets <= 1 || elements_until_scan > 8 * 1024 * 1024;
  bool shared_gram_is_finite = false;
  std::vector<double> shared_row_gram;

  for (int target = 0; target < targets; ++target) {
    IntegerVector supplied = candidate_predictors[target];
    candidate.clear();
    candidate.reserve(supplied.size());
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
      if (diagonal > 0.0) candidate.push_back(predictor);
    }
    candidate_size[target] = static_cast<int>(candidate.size());
    if (candidate.empty()) {
      status[target] = "no_variable_candidate";
      continue;
    }
    if (!R_finite(y_ss[target]) || y_ss[target] <= 0.0) {
      status[target] = "constant_response";
      continue;
    }

    const int k = static_cast<int>(candidate.size());
    local_gram.resize(static_cast<size_t>(k) * k);
    local_xty.resize(k);
    allowed.assign(k, 1);
    for (int left = 0; left < k; ++left) {
      local_xty[left] = target_xty[candidate[left]];
    }
    if (!scanned_shared_gram) {
      const size_t local_size = static_cast<size_t>(k) * k;
      if (local_size >= elements_until_scan) {
        shared_gram_is_finite = std::all_of(
          gram_values, gram_values + static_cast<size_t>(p) * p,
          [](double value) { return std::isfinite(value); }
        );
        if (shared_gram_is_finite) {
          shared_row_gram.resize(static_cast<size_t>(p) * p);
          for (int row = 0; row < p; ++row) {
            for (int column = 0; column < p; ++column) {
              shared_row_gram[static_cast<size_t>(row) * p + column] =
                gram_values[static_cast<size_t>(column) * p + row];
            }
          }
        }
        scanned_shared_gram = true;
      } else {
        elements_until_scan -= local_size;
      }
    }
    if (shared_gram_is_finite) {
      for (int left = 0; left < k; ++left) {
        const double* source = shared_row_gram.data() + static_cast<size_t>(candidate[left]) * p;
        double* destination = local_gram.data() + static_cast<size_t>(left) * k;
        for (int right = 0; right < k; ++right) {
          destination[right] = source[candidate[right]];
        }
      }
    } else {
      copy_candidate_gram(gram_values, p, candidate, local_gram);
    }
    const int requested_support = max_support_size <= 0
      ? k
      : std::min(max_support_size, k);
    const int support_cap = std::max(0, std::min(requested_support, n_obs - 2));
    const TargetFit fit = fit_target_greedy_from_gram(
      local_gram, local_xty, allowed, -1, k, n_obs, support_cap,
      std::max(0.0, min_improvement), y_ss[target]
    );
    rss[target] = fit.rss;
    bic[target] = fit.bic;
    support_size[target] = static_cast<int>(fit.support.size());
    status[target] = fit.support.empty() ? "empty_support" : "fit";
    if (fit.support.empty()) continue;

    if (!invert_subset_gram(local_gram, fit.support, k, support_inverse)) {
      stop("Selected support Gram matrix is not identifiable.");
    }
    const int selected_count = static_cast<int>(fit.support.size());
    for (int selected = 0; selected < selected_count; ++selected) {
      const int local_predictor = fit.support[selected];
      const double beta = fit.coefficient[local_predictor];
      const double inverse_diagonal = support_inverse[
        static_cast<size_t>(selected) * selected_count + selected
      ];
      const double delta_bic = selected_deletion_delta_bic(
        beta, inverse_diagonal, fit, selected_count, n_obs
      );
      edge_predictor.push_back(candidate[local_predictor] + 1);
      edge_target.push_back(target + 1);
      edge_beta.push_back(beta);
      edge_delta_bic.push_back(delta_bic);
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
