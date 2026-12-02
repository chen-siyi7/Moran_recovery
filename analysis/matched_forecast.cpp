#include <Rcpp.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <thread>
#include <vector>
// [[Rcpp::plugins(cpp17)]]

namespace {
constexpr int visits = 8;
constexpr int schemes = 3;
constexpr int measures = 3;

struct CountRates {
    double inverse_exit = 0;
    double increase = 0;
    double log_up = 0;
    double log_down = 0;
    double exit_difference = 0;
    double killing = 0;
};

struct Emission {
    int count;
    double probability;
};

struct Evidence {
    double log_ratio = 0;
    double killing = 0;
};

double uniform_open(std::mt19937_64& rng) {
    return (static_cast<double>(rng() >> 12) + 0.5) * 0x1p-52;
}

Evidence simulate_path(const std::vector<CountRates>& rates, int initial,
                       std::array<int,visits>& counts, std::mt19937_64& rng) {
    Evidence evidence;
    int state = initial;
    int visit = 0;
    double time = 0;
    while (visit < visits) {
        const auto& rate = rates[state];
        if (rate.inverse_exit == 0) {
            std::fill(counts.begin() + visit, counts.end(), state);
            break;
        }
        const double wait = -std::log(uniform_open(rng)) * rate.inverse_exit;
        const double next = time + wait;
        while (visit < visits && next >= visit+1) counts[visit++] = state;
        const double duration = std::min(wait, visits-time);
        evidence.log_ratio -= rate.exit_difference * duration;
        evidence.killing += rate.killing * duration;
        if (next >= visits) break;
        if (uniform_open(rng) < rate.increase) {
            evidence.log_ratio += rate.log_up;
            ++state;
        } else {
            evidence.log_ratio += rate.log_down;
            --state;
        }
        time = next;
    }
    return evidence;
}

double exact_log_likelihood(const double* kernel, const std::array<int,visits>& counts,
                            int initial, int states) {
    double out = 0;
    int previous = initial;
    for (const int next : counts) {
        out += std::log(kernel[previous*states + next]);
        previous = next;
    }
    return out;
}

double noisy_log_likelihood(const double* kernel, const std::array<int,visits>& counts,
                            const std::vector<std::vector<Emission>>& emissions,
                            int initial, int states, std::vector<double>& filtered,
                            std::vector<double>& updated, bool contiguous) {
    double out = 0;
    const auto* previous = &emissions[counts[0]];
    double sum = 0;
    for (std::size_t j=0; j<previous->size(); ++j) {
        const auto& e = (*previous)[j];
        filtered[j] = kernel[initial*states + e.count] * e.probability;
        sum += filtered[j];
    }
    out += std::log(sum);
    for (std::size_t j=0; j<previous->size(); ++j) filtered[j] /= sum;
    for (int i=1; i<visits; ++i) {
        const auto& current = emissions[counts[i]];
        sum = 0;
        if (contiguous) {
            const std::size_t count = current.size();
            std::fill_n(updated.begin(), count, 0.0);
            for (std::size_t k=0; k<previous->size(); ++k) {
                const auto* transition = kernel+(*previous)[k].count*states+current.front().count;
                const double weight = filtered[k];
                for (std::size_t j=0; j<count; ++j) {
                    updated[j] += weight*transition[j];
                }
            }
            for (std::size_t j=0; j<count; ++j) {
                updated[j] *= current[j].probability;
                sum += updated[j];
            }
        } else {
            for (std::size_t j=0; j<current.size(); ++j) {
                const auto& e = current[j];
                double mass = 0;
                for (std::size_t k=0; k<previous->size(); ++k) {
                    mass += filtered[k] * kernel[(*previous)[k].count*states + e.count];
                }
                updated[j] = mass * e.probability;
                sum += updated[j];
            }
        }
        out += std::log(sum);
        for (std::size_t j=0; j<current.size(); ++j) updated[j] /= sum;
        filtered.swap(updated);
        previous = &current;
    }
    return out;
}

Evidence observed_evidence(const std::array<double,3>& log_density) {
    return Evidence{log_density[1]-log_density[0],
                    log_density[2] - 0.5*(log_density[0]+log_density[1])};
}

void accumulate(Evidence& into, const Evidence& new_record) {
    into.log_ratio += new_record.log_ratio;
    into.killing += new_record.killing;
}

std::array<double,measures> score(const Evidence& evidence) {
    const double half_gap = 0.5 * std::abs(evidence.log_ratio);
    const double exponential = std::exp(-evidence.killing-half_gap);
    const double opposite = std::exp(-2*half_gap);
    return {0.5*exponential, 0.5*exponential/(1+opposite),
            0.5*std::exp(-evidence.killing+half_gap)*(1+opposite)};
}
}

// The kernel matrices store starting states in columns, as in count_transition.
// [[Rcpp::export]]
Rcpp::NumericMatrix matched_forecast_draws(Rcpp::NumericVector p_up,
        Rcpp::NumericVector p_down, Rcpp::NumericVector q_up,
        Rcpp::NumericVector q_down, Rcpp::List kernels, Rcpp::IntegerVector levels,
        int error_step, int trials, int workers, int seed, bool uniform_error=false) {
    const int states = p_up.size();
    const int N = states-1;
    const int initial = N/2;
    std::vector<CountRates> rates(states);
    for (int k=1; k<N; ++k) {
        const double up_p = std::sqrt(p_up[k]), up_q = std::sqrt(q_up[k]);
        const double down_p = std::sqrt(p_down[k]), down_q = std::sqrt(q_down[k]);
        const double aux_up = up_p*up_q, aux_down = down_p*down_q;
        const double total = aux_up+aux_down;
        const double diff_up = up_p-up_q, diff_down = down_p-down_q;
        rates[k] = {1/total, aux_up/total, std::log(q_up[k]/p_up[k]),
                    std::log(q_down[k]/p_down[k]),
                    (q_up[k]+q_down[k]) - (p_up[k]+p_down[k]),
                    0.5*(diff_up*diff_up+diff_down*diff_down)};
    }
    std::array<Rcpp::NumericMatrix,3> matrices{kernels[0],kernels[1],kernels[2]};
    const std::array<const double*,3> kernel{matrices[0].begin(), matrices[1].begin(),
                                             matrices[2].begin()};
    const std::array<int,5> multiplicities{1,4,6,4,1};
    std::vector<std::vector<Emission>> emissions(states);
    const int levels_of_error = uniform_error ? 2*error_step+1 : 5;
    for (int x=0; x<=N; ++x) {
        for (int e=0; e<levels_of_error; ++e) {
            const int offset = uniform_error ? e-error_step : error_step*(e-2);
            const int y = std::clamp(x+offset, 0, N);
            auto& destination = emissions[y];
            const double probability = uniform_error ? 1.0/levels_of_error : multiplicities[e]/16.0;
            if (!destination.empty() && destination.back().count==x) {
                destination.back().probability += probability;
            } else {
                destination.push_back({x,probability});
            }
        }
    }
    int max_support = 0;
    for (const auto& possible : emissions)
        max_support = std::max(max_support, static_cast<int>(possible.size()));
    const std::vector<int> checkpoints(levels.begin(), levels.end());
    Rcpp::NumericMatrix results(trials, checkpoints.size()*schemes*measures);
    double* output = results.begin();
    const int team_size = std::max(1,std::min(workers,trials));
    const std::uint64_t cover = (std::numeric_limits<std::uint64_t>::max() / levels_of_error) * levels_of_error;
    auto run = [&](int worker) {
        std::vector<double> filtered(max_support), updated(max_support);
        for (int trial=worker; trial<trials; trial+=team_size) {
            std::seed_seq seeds{seed,N,trial};
            std::mt19937_64 rng(seeds);
            std::array<Evidence,schemes> cumulative{};
            std::size_t level = 0;
            const int last = checkpoints.back();
            for (int record=1; record<=last; ++record) {
                std::array<int,visits> counts{}, noisy{};
                accumulate(cumulative[0],simulate_path(rates,initial,counts,rng));
                for (int i=0;i<visits;++i) {
                    auto draw = rng();
                    int offset;
                    if (uniform_error) {
                        while (draw >= cover) draw = rng();
                        offset = static_cast<int>(draw % levels_of_error)-error_step;
                    } else {
                        offset = error_step*(__builtin_popcount(static_cast<unsigned>(draw & 15))-2);
                    }
                    noisy[i] = std::clamp(counts[i]+offset, 0, N);
                }
                std::array<double,3> exact_log{}, noisy_log{};
                for (int law=0; law<3; ++law) {
                    exact_log[law] = exact_log_likelihood(kernel[law],counts,initial,states);
                    noisy_log[law] = noisy_log_likelihood(kernel[law],noisy,emissions,
                                                          initial,states,filtered,updated,uniform_error);
                }
                accumulate(cumulative[1],observed_evidence(exact_log));
                accumulate(cumulative[2],observed_evidence(noisy_log));
                if (record == checkpoints[level]) {
                    for (int j=0; j<schemes; ++j) {
                        const auto values = score(cumulative[j]);
                        for (int k=0; k<measures; ++k) {
                            const int col = (level*schemes+j)*measures+k;
                            output[trial+static_cast<std::size_t>(col)*trials] = values[k];
                        }
                    }
                    ++level;
                }
            }
        }
    };
    std::vector<std::thread> threads;
    for (int i=1; i<team_size; ++i) threads.emplace_back(run,i);
    run(0);
    for (auto& thread : threads) thread.join();
    return results;
}

// [[Rcpp::export]]
Rcpp::NumericMatrix fixed_jump_forecast_draws(Rcpp::NumericVector p_up,
        Rcpp::NumericVector p_down, Rcpp::NumericVector q_up,
        Rcpp::NumericVector q_down, int initial, int jumps, int cultures,
        int trials, int workers, int seed) {
    struct JumpRates {
        double auxiliary_up, log_up, log_down, direction_penalty;
        double inverse_mean_exit, log_exit_ratio, exit_difference, time_penalty;
    };
    const int N = p_up.size() - 1;
    if (p_down.size() != N+1 || q_up.size() != N+1 || q_down.size() != N+1 ||
        initial <= 0 || initial >= N || jumps < 1 || cultures < 1 || trials < 2 ||
        workers < 1) Rcpp::stop("Invalid fixed-jump experiment.");
    std::vector<JumpRates> rates(N+1);
    for (int k=1; k<N; ++k) {
        const double p_exit = p_up[k] + p_down[k];
        const double q_exit = q_up[k] + q_down[k];
        const double mean_exit = (p_exit + q_exit)/2;
        const double p_pos = p_up[k]/p_exit, p_neg = p_down[k]/p_exit;
        const double q_pos = q_up[k]/q_exit, q_neg = q_down[k]/q_exit;
        const double common_up = std::sqrt(p_pos*q_pos);
        const double common_down = std::sqrt(p_neg*q_neg);
        const double common = common_up + common_down;
        rates[k] = {common_up/common, std::log(q_pos/p_pos), std::log(q_neg/p_neg),
                    -std::log(common), 1/mean_exit, std::log(q_exit/p_exit),
                    q_exit-p_exit, std::log(mean_exit/std::sqrt(p_exit*q_exit))};
    }
    Rcpp::NumericMatrix output(trials, 2*measures);
    double* result = output.begin();
    const int team_size = std::min(workers, trials);
    auto run = [&](int worker) {
        for (int trial=worker; trial<trials; trial+=team_size) {
            std::seed_seq seeds{seed,N,initial,trial};
            std::mt19937_64 rng(seeds);
            Evidence directions, waits;
            for (int culture=0; culture<cultures; ++culture) {
                int state = initial;
                for (int event=0; event<jumps && state>0 && state<N; ++event) {
                    const auto& rate = rates[state];
                    const double wait = -std::log(uniform_open(rng))*rate.inverse_mean_exit;
                    const bool increases = uniform_open(rng) < rate.auxiliary_up;
                    directions.log_ratio += increases ? rate.log_up : rate.log_down;
                    directions.killing += rate.direction_penalty;
                    waits.log_ratio += rate.log_exit_ratio-rate.exit_difference*wait;
                    waits.killing += rate.time_penalty;
                    state += increases ? 1 : -1;
                }
            }
            accumulate(waits, directions);
            const auto scores_directions = score(directions);
            const auto scores_timed = score(waits);
            for (int j=0; j<measures; ++j) {
                result[trial+j*static_cast<std::size_t>(trials)] = scores_directions[j];
                result[trial+(j+measures)*static_cast<std::size_t>(trials)] = scores_timed[j];
            }
        }
    };
    std::vector<std::thread> threads;
    for (int i=1; i<team_size; ++i) threads.emplace_back(run,i);
    run(0);
    for (auto& thread : threads) thread.join();
    return output;
}
