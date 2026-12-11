// Exact whole-record bootstrap using integer resampling counts.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
constexpr double missing = std::numeric_limits<double>::quiet_NaN();

class Resampler {
public:
    Resampler(uint64_t seed, uint32_t size) : n(size), limit(-size % size) {
        seed = (seed ^ (seed >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
        seed = (seed ^ (seed >> 27)) * UINT64_C(0x94d049bb133111eb);
        state = (seed ^ (seed >> 31)) | 1;
    }
    uint32_t index() {
        for (;;) {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            const uint32_t bits = static_cast<uint32_t>((state * UINT64_C(2685821657736338717)) >> 32);
            const uint64_t product = uint64_t(bits) * n;
            if (static_cast<uint32_t>(product) >= limit) return static_cast<uint32_t>(product >> 32);
        }
    }
private:
    uint64_t state;
    uint32_t n, limit;
};

double digamma(double x) {
    double sum = 0;
    for (; x < 7; x += 1) sum -= 1 / x;
    const double inv = 1 / x;
    const double z = inv * inv;
    return sum + std::log(x) - 0.5 * inv - z * (1.0 / 12 - z * (1.0 / 120 - z * (1.0 / 252 - z / 240)));
}

struct Moment {
    double value, dx, dy;
};

// Stoppa moments of earnings divided by the public threshold, on the log scale.
// x = log(alpha - 2), y = log(theta).
Moment moment(double x, double y, int order) {
    const double alpha_minus_two = std::exp(x);
    const double alpha = 2 + alpha_minus_two;
    const double theta = std::exp(y);
    const double d = order / alpha;
    const double k = order == 2 ? alpha_minus_two / alpha : 1 - d;
    const double z = 1 + theta;
    double log_ratio, theta_derivative;
    if (z > 1e5) {
        // Avoid subtracting two nearly equal log-Gamma values at large theta.
        const double c = d * (d + 1) / 2;
        log_ratio = d * std::log(z) - c / z;
        theta_derivative = d / z + c / (z * z);
    } else {
        log_ratio = std::lgamma(z) - std::lgamma(theta + k);
        theta_derivative = digamma(z) - digamma(theta + k);
    }
    return {std::lgamma(k) + log_ratio,
            d * alpha_minus_two / alpha * (digamma(k) - digamma(theta + k)),
            theta * theta_derivative};
}

using Parameters = std::array<double, 2>;

bool newton(double log_mean, double log_second, Parameters& pars) {
    double x = pars[0], y = pars[1];
    for (int iteration = 0; iteration < 15; ++iteration) {
        const Moment first = moment(x, y, 1), second = moment(x, y, 2);
        const double e1 = first.value - log_mean, e2 = second.value - log_second;
        const double error = std::max(std::abs(e1), std::abs(e2));
        if (error < 2e-9) {
            pars = {x, y};
            return true;
        }
        const double determinant = first.dx * second.dy - first.dy * second.dx;
        if (!std::isfinite(determinant) || std::abs(determinant) < 1e-15) return false;
        const double dx = (second.dy * e1 - first.dy * e2) / determinant;
        const double dy = (first.dx * e2 - second.dx * e1) / determinant;
        bool improved = false;
        for (double step = 1; step >= 1.0 / 128; step *= 0.5) {
            const double nx = x - step * dx, ny = y - step * dy;
            if (nx < -23 || nx > 10 || ny < -22 || ny > 120) continue;
            const double trial = std::max(std::abs(moment(nx, ny, 1).value - log_mean),
                                          std::abs(moment(nx, ny, 2).value - log_second));
            if (trial < error) {
                x = nx;
                y = ny;
                improved = true;
                break;
            }
        }
        if (!improved) return false;
    }
    return false;
}

double solve_mean(double x, double log_mean) {
    double lo = -22, hi = std::max(2.0, (2 + std::exp(x)) * log_mean + 2);
    double candidate = std::clamp((2 + std::exp(x)) * log_mean - 0.57, lo, hi);
    for (int i = 0; i < 34; ++i) {
        const Moment first = moment(x, candidate, 1);
        const double error = first.value - log_mean;
        if (std::abs(error) < 1e-11) return candidate;
        if (error < 0) lo = candidate; else hi = candidate;
        const double next = candidate - error / first.dy;
        candidate = next > lo && next < hi ? next : (lo + hi) / 2;
    }
    return candidate;
}

bool solve_moments(double log_mean, double log_second, Parameters& pars) {
    if (newton(log_mean, log_second, pars)) return true;
    pars = {std::log(3.0), 0.0};
    if (newton(log_mean, log_second, pars)) return true;
    // Bracket the shape parameter after matching the mean at each trial value.
    double lo = -22, hi = 10;
    for (int i = 0; i < 48; ++i) {
        const double x = (lo + hi) / 2, y = solve_mean(x, log_mean);
        const double error = moment(x, y, 2).value - log_second;
        if (std::abs(error) < 2e-9 && std::abs(moment(x, y, 1).value - log_mean) < 2e-9) {
            pars = {x, y};
            return true;
        }
        if (error > 0) lo = x; else hi = x;
    }
    return false;
}


constexpr int quadrature_size = 48;

struct CappedMoments {
    double mean = 0, second = 0, difference = 0;
    double mean_alpha = 0, mean_shape = 0, second_alpha = 0, second_shape = 0;
};

class CappedTail {
public:
    CappedTail(double c, double cap) : span(cap - c), scale(span / c) {
        // Gauss-Legendre on t in [0,1], with z=t^3 to smooth the cusp at z=0.
        constexpr double pi = 3.14159265358979323846;
        for (int j = 0; j < quadrature_size / 2; ++j) {
            double root = std::cos(pi * (j + 0.75) / (quadrature_size + 0.5));
            double derivative = 0;
            for (int it = 0; it < 12; ++it) {
                double previous = 1, current = root;
                for (int k = 2; k <= quadrature_size; ++k) {
                    const double next = ((2*k - 1) * root * current - (k - 1) * previous) / k;
                    previous = current;
                    current = next;
                }
                derivative = quadrature_size * (root * current - previous) / (root * root - 1);
                const double step = current / derivative;
                if (std::abs(step) < 2e-16) break;
                root -= step;
            }
            const double w = 1 / ((1 - root * root) * derivative * derivative);
            set_node(j, (1 - root) / 2, w);
            set_node(quadrature_size - 1 - j, (1 + root) / 2, w);
        }
    }

    double dispersion(double excess_mean, double excess_variance, Parameters& params) const {
        const double mean = excess_mean / span;
        const double second = excess_variance / (span * span) + mean * mean;
        if (!(mean > 0 && mean < 1 && mean * mean < second && second < mean)) return missing;

        CappedMoments fitted;
        if (fit(mean, second, params, fitted)) return 2 * span * fitted.difference;

        // The mean is increasing in theta at fixed alpha. Use it to reduce the
        // fallback to a bracketed search in alpha, then check both residuals.
        double lo = -18, hi = 5;
        for (int i = 0; i < 48; ++i) {
            const double x = (lo + hi) / 2;
            const double y = match_mean(x, mean);
            const CappedMoments stats = evaluate(x, y);
            if (error(stats, mean, second) < 1e-8) {
                params = {x, y};
                return 2 * span * stats.difference;
            }
            if (stats.second > second) lo = x; else hi = x;
        }
        return missing;
    }

private:
    double span, scale;
    std::array<double, quadrature_size> weight{}, second_weight{}, log_ratio{};

    void set_node(int j, double t, double w) {
        const double z = t*t*t;
        weight[j] = 3*t*t*w;
        second_weight[j] = 2*z*weight[j];
        log_ratio[j] = std::log1p(scale*z);
    }

    CappedMoments evaluate(double x, double y) const {
        const double alpha = std::exp(x), shape = std::exp(y);
        CappedMoments m;
        for (int j = 0; j < quadrature_size; ++j) {
            const double a = alpha * log_ratio[j];
            const double e = std::exp(-a);
            const double q = a < 0.7 ? -std::expm1(-a) : 1 - e;
            const double log_q = a < 0.7 ? std::log(q) : std::log1p(-e);
            const double log_f = shape * log_q;
            const double f = std::exp(log_f), s = -std::expm1(log_f);
            const double dx = -f * shape * a * e / q;
            const double dy = -f * log_f;
            m.mean += weight[j] * s;
            m.second += second_weight[j] * s;
            m.difference += weight[j] * s * f;
            m.mean_alpha += weight[j] * dx;
            m.mean_shape += weight[j] * dy;
            m.second_alpha += second_weight[j] * dx;
            m.second_shape += second_weight[j] * dy;
        }
        return m;
    }

    static double error(const CappedMoments& m, double mean, double second) {
        return std::max(std::abs(m.mean / mean - 1), std::abs(m.second / second - 1));
    }

    bool fit(double mean, double second, Parameters& start, CappedMoments& stats) const {
        double x = start[0], y = start[1];
        stats = evaluate(x, y);
        for (int iteration = 0; iteration < 16; ++iteration) {
            const double residual = error(stats, mean, second);
            if (residual < 1e-8) {
                start = {x, y};
                return true;
            }
            const double det = stats.mean_alpha*stats.second_shape - stats.mean_shape*stats.second_alpha;
            if (!std::isfinite(det) || std::abs(det) < 1e-15) return false;
            const double e1 = stats.mean - mean, e2 = stats.second - second;
            const double dx = (stats.second_shape*e1 - stats.mean_shape*e2) / det;
            const double dy = (stats.mean_alpha*e2 - stats.second_alpha*e1) / det;
            bool improved = false;
            for (double step = 1; step >= 1.0/128; step *= 0.5) {
                const double nx = x-step*dx, ny = y-step*dy;
                if (nx < -20 || nx > 6 || ny < -25 || ny > 200) continue;
                const CappedMoments trial = evaluate(nx, ny);
                if (error(trial, mean, second) < residual) {
                    x = nx;
                    y = ny;
                    stats = trial;
                    improved = true;
                    break;
                }
            }
            if (!improved) return false;
        }
        return false;
    }

    double match_mean(double x, double mean) const {
        double lo = -25, hi = 200;
        double y = 0;
        for (int i = 0; i < 42; ++i) {
            const CappedMoments m = evaluate(x, y);
            const double residual = m.mean - mean;
            if (std::abs(residual) < 2e-12) return y;
            if (residual < 0) lo = y; else hi = y;
            const double next = y - residual / m.mean_shape;
            y = next > lo && next < hi ? next : (lo+hi)/2;
        }
        return y;
    }
};

struct Sample {
    std::vector<double> below, above;
};

std::array<double, 4> points(const Sample& s, const std::vector<double>& tail_log,
                             const std::vector<uint16_t>& weights, double c, double u,
                             bool half_line, const CappedTail& capped, Parameters& pars) {
    int n0 = 0, tail_count = 0, n1 = 0;
    double sum0 = 0, weighted_rank = 0, log_sum = 0;
    const size_t below_size = s.below.size();
    if (half_line) {
        for (size_t i = 0; i < below_size; ++i) {
            const int w = weights[i];
            const double earnings = s.below[i] * w;
            weighted_rank += earnings * (2 * n0 + w);
            sum0 += earnings;
            n0 += w;
            log_sum += w * tail_log[i];
            tail_count += w * (tail_log[i] > 0);
        }
    } else {
        for (size_t i = 0; i < below_size; ++i) {
            const int w = weights[i];
            const double earnings = s.below[i] * w;
            weighted_rank += earnings * (2 * n0 + w);
            sum0 += earnings;
            n0 += w;
        }
    }
    double sum1 = 0, square_sum1 = 0;
    for (size_t j = 0; j < s.above.size(); ++j) {
        const int w = weights[below_size + j];
        const double excess_ratio = s.above[j] / c;
        n1 += w;
        sum1 += w * excess_ratio;
        square_sum1 += w * excess_ratio * excess_ratio;
    }
    if (n0 == 0 || n1 == 0) return {missing, missing, missing, missing};
    const double mu1 = c * sum1 / n1;
    const double n = n0 + n1;
    const double body_pairs = weighted_rank - n0 * sum0;
    const double naive = (body_pairs + n1 * (n0 * c - sum0)) / (n * (sum0 + n1 * c));
    const double pcm = (body_pairs + n1 * (n0 * mu1 - sum0)) / (n * (sum0 + n1 * mu1));
    if (!half_line) {
        const double mean_ratio = sum1 / n1;
        const double variance = c*c*(square_sum1/n1 - mean_ratio*mean_ratio);
        const double d = capped.dispersion(mu1-c, variance, pars);
        const double stoppa = pcm + (n1*double(n1)*d) / (2*n*(sum0+n1*mu1));
        return {naive, pcm, stoppa, missing};
    }

    double stoppa = missing;
    const double mean_ratio = sum1 / n1;
    const double raw_second = square_sum1 / n1;
    if (mean_ratio > 1 && raw_second > mean_ratio * mean_ratio) {
        const double log_mean = std::log(mean_ratio);
        if (solve_moments(log_mean, std::log(raw_second), pars)) {
            const double log_max_mean = moment(pars[0], pars[1] + std::log(2.0), 1).value;
            const double d = 2 * mu1 * std::expm1(log_max_mean - log_mean);
            stoppa = pcm + (n1 * double(n1) * d) / (2 * n * (sum0 + n1 * mu1));
        }
    }

    double pareto = missing;
    const double alpha = tail_count / (log_sum + n1 * std::log(c / u));
    if (alpha > 1.05) {
        const double tail_mean = c * alpha / (alpha - 1);
        const double tail_diff = 2 * tail_mean / (2 * alpha - 1);
        pareto = (body_pairs + n1 * (n0 * tail_mean - sum0) + 0.5 * n1 * double(n1) * tail_diff) /
                 (n * (sum0 + n1 * tail_mean));
    }
    return {naive, pcm, stoppa, pareto};
}

double quantile(const std::vector<double>& sorted, double p) {
    const double j = p * (sorted.size() - 1);
    const size_t lo = static_cast<size_t>(j);
    return sorted[lo] + (j - lo) * (sorted[lo + 1] - sorted[lo]);
}

struct Interval { double lower = missing, upper = missing; int valid = 0; };
std::array<Interval, 4> resample(Sample& s, int repeats, double c, double u,
                                 bool half_line, const CappedTail& capped, uint64_t seed) {
    std::sort(s.below.begin(), s.below.end());
    const size_t n = s.below.size() + s.above.size();
    std::vector<double> tail_log;
    if (half_line) {
        tail_log.resize(s.below.size());
        for (size_t i = 0; i < s.below.size(); ++i) {
            tail_log[i] = s.below[i] > u ? std::log(s.below[i] / u) : 0;
        }
    }
    std::vector<uint16_t> weights(n, 1);
    Parameters start{std::log(3.0), 0.0};
    points(s, tail_log, weights, c, u, half_line, capped, start);
    std::array<std::vector<double>, 4> estimates;
    const int methods = half_line ? 4 : 3;
    Resampler rng(seed, static_cast<uint32_t>(n));
    for (int b = 0; b < repeats; ++b) {
        std::fill(weights.begin(), weights.end(), 0);
        for (size_t j = 0; j < n; ++j) ++weights[rng.index()];
        Parameters pars = start;
        const auto values = points(s, tail_log, weights, c, u, half_line, capped, pars);
        for (int i = 0; i < methods; ++i) {
            if (std::isfinite(values[i])) estimates[i].push_back(values[i]);
        }
    }
    std::array<Interval, 4> result{};
    for (int i = 0; i < methods; ++i) {
        auto& values = estimates[i];
        result[i].valid = static_cast<int>(values.size());
        if (result[i].valid == repeats) {
            std::sort(values.begin(), values.end());
            result[i].lower = quantile(values, 0.025);
            result[i].upper = quantile(values, 0.975);
        }
    }
    return result;
}

template <class T>
T read_value(std::ifstream& input) {
    T value{};
    input.read(reinterpret_cast<char*>(&value), sizeof(value));
    if (!input) throw std::runtime_error("Truncated bootstrap input.");
    return value;
}

void write_value(std::ofstream& output, double value) {
    if (std::isfinite(value)) output << value; else output << "NA";
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("Expected input and output paths.");
        std::ifstream input(argv[1], std::ios::binary);
        const int32_t sample_size = read_value<int32_t>(input), outer = read_value<int32_t>(input);
        const int32_t repeats = read_value<int32_t>(input), cell = read_value<int32_t>(input);
        const bool half_line = read_value<int32_t>(input) == 1;
        const double c = read_value<double>(input), u = read_value<double>(input);
        const double cap = read_value<double>(input);
        if (sample_size < 2 || sample_size > 65535 || outer < 1 || repeats < 2 || c <= 0 ||
            (half_line && !(u > 0 && u < c)) || (!half_line && !(cap > c))) throw std::runtime_error("Invalid bootstrap inputs.");
        std::vector<Sample> samples(outer);
        for (auto& sample : samples) {
            const int32_t n1 = read_value<int32_t>(input);
            if (n1 < 1 || n1 >= sample_size) throw std::runtime_error("Invalid topcoded count.");
            sample.below.resize(sample_size - n1);
            sample.above.resize(n1);
            for (double& y : sample.below) y = read_value<double>(input);
            for (double& y : sample.above) y = read_value<double>(input);
        }

        const CappedTail capped(c, half_line ? c + 1 : cap);
        std::vector<std::array<Interval, 4>> output(outer);
        #pragma omp parallel for schedule(dynamic, 1)
        for (int i = 0; i < outer; ++i) {
            const uint64_t seed = UINT64_C(0x9e3779b97f4a7c15) * uint64_t(100000LL * cell + i + 1);
            output[i] = resample(samples[i], repeats, c, u, half_line, capped, seed);
        }
        std::ofstream results(argv[2]);
        results << std::setprecision(16);
        const int methods = half_line ? 4 : 3;
        for (int i = 0; i < outer; ++i) {
            for (int m = 0; m < methods; ++m) {
                results << i + 1 << ',' << m + 1 << ',';
                write_value(results, output[i][m].lower);
                results << ',';
                write_value(results, output[i][m].upper);
                results << ',' << output[i][m].valid << '\n';
            }
        }
        if (!results) throw std::runtime_error("Failed to write bootstrap output.");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
