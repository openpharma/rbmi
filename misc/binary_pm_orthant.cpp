// One independent shift per subject. R supplies all integration points so the
// compiled and reference evaluators can be compared with identical inputs.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {
template<bool log_scale>
double subject_log_probability(const double* mu, const double* signs,
                               const Rcpp::NumericMatrix& L,
                               const Rcpp::NumericMatrix& points, const double* shift,
                               std::vector<double>& e, std::vector<double>& log_weights) {
    const int k = L.nrow(), m = points.ncol();
    const double first = R::pnorm(signs[0] * mu[0] / L(0, 0), 0, 1, true, log_scale);
    if (log_scale && first == R_NegInf) return R_NegInf;
    double sum_weights = 0;
    for (int p = 0; p < m; ++p) {
        double mass = first, weight = log_scale ? 0 : 1;
        for (int j = 0; j < k - 1; ++j) {
            const double sum = points(j, p) + shift[j];
            double u = sum - std::floor(sum);
            if (u == 0) u = std::numeric_limits<double>::epsilon() / 2;
            double quantile;
            if (log_scale) {
                const double log_u = signs[j] > 0 ? std::log1p(-u) : std::log(u);
                quantile = R::qnorm(mass + log_u, 0, 1, true, true);
            } else {
                const double q = mass * (signs[j] > 0 ? 1 - u : u);
                // Re-evaluate this subject on the log scale when ordinary
                // probabilities lose precision or reach a quantile endpoint.
                if (q < std::numeric_limits<double>::min() || q >= 1) return NA_REAL;
                quantile = R::qnorm(q, 0, 1, true, false);
            }
            e[j] = -signs[j] * quantile;
            double mean = mu[j + 1];
            for (int h = 0; h <= j; ++h) mean += L(j + 1, h) * e[h];
            mass = R::pnorm(signs[j + 1] * mean / L(j + 1, j + 1), 0, 1, true, log_scale);
            if (log_scale) {
                weight += mass;
                if (weight == R_NegInf) break;
            } else {
                weight *= mass;
            }
        }
        if (log_scale) log_weights[p] = weight;
        else sum_weights += weight;
    }
    if (!log_scale) {
        if (sum_weights / m < std::numeric_limits<double>::min()) return NA_REAL;
        return std::log(first) + std::log(sum_weights / m);
    }
    const double maximum = *std::max_element(log_weights.begin(), log_weights.end());
    if (maximum == R_NegInf) return R_NegInf;
    for (double w : log_weights) sum_weights += std::exp(w - maximum);
    return first + maximum + std::log(sum_weights / m);
}
}

// [[Rcpp::export]]
double binary_pm_block(Rcpp::NumericVector mu, Rcpp::NumericVector signs,
                       Rcpp::NumericMatrix L, Rcpp::NumericMatrix points,
                       Rcpp::NumericMatrix shifts) {
    const int k = L.nrow(), n = shifts.ncol(), m = points.ncol();
    if (k < 1 || L.ncol() != k || mu.size() != static_cast<R_xlen_t>(n) * k ||
        signs.size() != mu.size() || shifts.nrow() != k - 1 ||
        points.nrow() < k - 1 || m < 1)
        Rcpp::stop("Inconsistent orthant block dimensions");
    std::vector<double> e(k), log_weights(m);
    double total = 0;
    for (int i = 0; i < n; ++i) {
        const R_xlen_t row = static_cast<R_xlen_t>(i) * k;
        if (k == 1) {
            total += R::pnorm(signs[row] * mu[row] / L(0, 0), 0, 1, true, true);
            continue;
        }
        const double* shift = shifts.begin() + static_cast<R_xlen_t>(i) * (k - 1);
        double lp = subject_log_probability<false>(mu.begin() + row, signs.begin() + row,
                                                   L, points, shift, e, log_weights);
        if (!std::isfinite(lp))
            lp = subject_log_probability<true>(mu.begin() + row, signs.begin() + row,
                                               L, points, shift, e, log_weights);
        total += lp;
    }
    return total;
}
