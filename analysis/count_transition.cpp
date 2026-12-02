#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

// Uniformization of a birth-death generator applied to columns of a matrix.
// Forward columns are initial distributions. Backward columns are emissions.
// [[Rcpp::export]]
Rcpp::NumericMatrix count_transition(Rcpp::NumericMatrix input,
                                     Rcpp::NumericVector up, Rcpp::NumericVector down,
                                     double time, bool forward) {
    const int n = input.nrow();
    if (n < 2 || up.size() != n || down.size() != n || time < 0)
        Rcpp::stop("Invalid count states or time");
    double rate = 0;
    for (int i = 0; i < n; ++i) rate = std::max(rate, up[i] + down[i]);
    if (time == 0 || rate == 0) return Rcpp::clone(input);

    const int pieces = std::max(1, static_cast<int>(std::ceil(rate*time/128)));
    const double mean = rate*time/pieces;
    const int order = static_cast<int>(R::qpois(1e-16, mean, false, false)) + 5;
    std::vector<double> poisson(order + 1), stay(n), left(n), right(n);
    for (int j = 0; j <= order; ++j) poisson[j] = R::dpois(j, mean, false);
    for (int i = 0; i < n; ++i) {
        stay[i] = 1 - (up[i] + down[i])/rate;
        if (i > 0) left[i] = (forward ? up[i-1] : down[i])/rate;
        if (i < n-1) right[i] = (forward ? down[i+1] : up[i])/rate;
    }

    Rcpp::NumericMatrix output(n, input.ncol());
    std::vector<double> current(n), next(n), total(n);
    for (int col = 0; col < input.ncol(); ++col) {
        Rcpp::checkUserInterrupt();
        std::copy(input.begin()+col*n, input.begin()+(col+1)*n, current.begin());
        for (int part = 0; part < pieces; ++part) {
            for (int i = 0; i < n; ++i) total[i] = poisson[0]*current[i];
            for (int j = 1; j <= order; ++j) {
                next[0] = stay[0]*current[0] + right[0]*current[1];
                for (int i = 1; i < n-1; ++i)
                    next[i] = left[i]*current[i-1] + stay[i]*current[i] + right[i]*current[i+1];
                next[n-1] = left[n-1]*current[n-2] + stay[n-1]*current[n-1];
                for (int i = 0; i < n; ++i) total[i] += poisson[j]*next[i];
                next.swap(current);
            }
            total.swap(current);
        }
        std::copy(current.begin(), current.end(), output.begin()+col*n);
    }
    return output;
}

// Backward equation u' = A u + reward, u(0)=0. The tridiagonal factorization
// is shared by all time steps and reward columns (Crank-Nicolson).
// [[Rcpp::export]]
Rcpp::NumericMatrix integrated_rewards(Rcpp::NumericMatrix reward,
                                       Rcpp::NumericVector up, Rcpp::NumericVector down,
                                       double time, int steps) {
    const int n = reward.nrow();
    if (n < 2 || up.size()!=n || down.size()!=n || steps<1 || time<=0)
        Rcpp::stop("Invalid count states or integration grid");
    const double dt = time/steps;
    std::vector<double> lower(n), upper(n), pivot(n), multiplier(n), rhs(n), u(n);
    for (int i=0; i<n; ++i) {
        lower[i] = -.5*dt*down[i];
        upper[i] = -.5*dt*up[i];
        multiplier[i] = i==0 ? 0 : lower[i]/pivot[i-1];
        pivot[i] = 1-lower[i]-upper[i] - (i==0 ? 0 : multiplier[i]*upper[i-1]);
    }
    Rcpp::NumericMatrix output(n,reward.ncol());
    for (int col=0; col<reward.ncol(); ++col) {
        Rcpp::checkUserInterrupt();
        std::fill(u.begin(),u.end(),0);
        const double* forcing = reward.begin()+n*col;
        for (int k=0; k<steps; ++k) {
            for (int i=0; i<n; ++i) {
                double value = u[i]+dt*forcing[i];
                if (i>0) value -= lower[i]*(u[i-1]-u[i]);
                if (i<n-1) value -= upper[i]*(u[i+1]-u[i]);
                rhs[i] = value - (i==0 ? 0 : multiplier[i]*rhs[i-1]);
            }
            u[n-1] = rhs[n-1]/pivot[n-1];
            for (int i=n-2; i>=0; --i) u[i] = (rhs[i]-upper[i]*u[i+1])/pivot[i];
        }
        std::copy(u.begin(),u.end(),output.begin()+n*col);
    }
    return output;
}
