// Independent zero-dependency ISO C++17 cross-check for PC-1612 theorems T1-T4.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o cpp/crosscheck
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

// Standard 16-point Gauss-Legendre nodes/weights on [-1, 1] computed via Newton-Raphson.
struct GLRule {
    std::vector<double> x;
    std::vector<double> w;
};

GLRule make_gauss_legendre(int n) {
    GLRule r;
    r.x.resize(n);
    r.w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(kPi * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 60; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (static_cast<double>(j) - 1.0) * p3) / static_cast<double>(j);
            }
            pp = static_cast<double>(n) * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        r.x[i] = -z;
        r.x[n - 1 - i] = z;
        double w = 2.0 / ((1.0 - z * z) * pp * pp);
        r.w[i] = w;
        r.w[n - 1 - i] = w;
    }
    return r;
}

double c_hls(double s, double d) {
    return std::pow(kPi, 0.5 * s)
         * std::tgamma(0.5 * (d - s)) / std::tgamma(d - 0.5 * s)
         * std::pow(std::tgamma(d) / std::tgamma(0.5 * d), 1.0 - s / d);
}

// Compute Riemann zeta(s) for s in (0, 1) via Euler-Maclaurin on Dirichlet eta(s) = (1 - 2^{1-s}) zeta(s)
// using alternating series acceleration (Cohen-Villegas-Zagier) to machine precision!
double zeta_critical(double s) {
    const int n = 45;
    double d = std::pow(3.0 + std::sqrt(8.0), static_cast<double>(n));
    d = 0.5 * (d + 1.0 / d);
    double b = -1.0, c = -d, sum = 0.0;
    for (int k = 0; k < n; ++k) {
        c = b - c;
        sum += c / std::pow(static_cast<double>(k + 1), s);
        b = (static_cast<double>(k + n) * static_cast<double>(k - n) * b)
          / ((static_cast<double>(k) + 0.5) * static_cast<double>(k + 1));
    }
    double eta = sum / d;
    return eta / (1.0 - std::pow(2.0, 1.0 - s));
}

// Analytic continuation of zeta(s-2) via functional equation:
// zeta(z) = 2^z * pi^(z-1) * sin(pi*z/2) * Gamma(1-z) * zeta(1-z), valid for z = s-2 in (-2, -1)!
double zeta_s_minus_2(double s) {
    double z = s - 2.0;
    return std::pow(2.0, z) * std::pow(kPi, z - 1.0)
         * std::sin(0.5 * kPi * z) * std::tgamma(1.0 - z) * zeta_critical(1.0 - z);
}

double A_half(double u) {
    double th = kPi * u;
    double ct = std::cos(th) / std::sin(th);
    return -(ct + ct * ct * ct / 3.0) / kPi;
}

double t1_explicit_1d(int N, double s, double M_tilde, double Delta, double h, double w) {
    const double R = 0.5;
    double d0_max = 2.0 * R + Delta + w;
    double d1_worst = Delta + h - w;
    double kappa = s * (std::pow(d0_max, -s - 1.0) - std::pow(d1_worst, -s - 1.0));
    // nu = (1/2)*(nu_0 + nu_1) introduces 1/2 in H_tilde, hence 1/4 in var_lb and 1/2 in B.
    double var_lb = (static_cast<double>(N) * static_cast<double>(N) * kappa * kappa) / (48.0 * M_tilde * M_tilde);
    double B = 0.5 * static_cast<double>(N) * (std::pow(Delta - w, -s) - std::pow(2.0 * R + Delta + h + w, -s));
    double delta = var_lb / B;
    double L_nu = std::pow(4.0 * w, -s);
    double L_rho_ub = std::pow(M_tilde, s) * static_cast<double>(N);
    double Lam_ub = 0.5 * c_hls(s, 1.0) * std::pow(static_cast<double>(N), 1.0 - s);
    double p = 1.0 + s;
    double eps_unc = std::pow(delta / (p * Lam_ub * L_nu), 1.0 / s);
    double eps_star = (eps_unc < 1.0) ? eps_unc : 1.0;
    return (eps_star * delta - Lam_ub * L_nu * std::pow(eps_star, p))
         / (L_rho_ub + L_nu * std::pow(eps_star, p));
}

double t3_sin_s05_gap_N2(int N, const GLRule& gl24, const GLRule& gl32) {
    const double s = 0.5;
    double W = 0.0;
    for (int k = 1; k < N; ++k) {
        int npan = std::max(8, N - k);
        double span = static_cast<double>(N - k);
        for (int p = 0; p < npan; ++p) {
            double a = span * static_cast<double>(p) / static_cast<double>(npan);
            double b = span * static_cast<double>(p + 1) / static_cast<double>(npan);
            double mid = 0.5 * (a + b), half = 0.5 * (b - a);
            for (std::size_t i = 0; i < gl24.x.size(); ++i) {
                double t = mid + half * gl24.x[i];
                double d = static_cast<double>(N) * (A_half((t + static_cast<double>(k)) / N) - A_half(t / N));
                W += half * gl24.w[i] * std::pow(d, -s);
            }
        }
    }
    const std::vector<double> half_e = {
        0.0, 1e-6, 1e-5, 1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.025, 0.05, 0.1, 0.18, 0.28, 0.39, 0.5
    };
    std::vector<double> uedges = half_e;
    for (int idx = static_cast<int>(half_e.size()) - 2; idx >= 0; --idx) {
        uedges.push_back(1.0 - half_e[static_cast<std::size_t>(idx)]);
    }
    double I_D = 0.0;
    for (std::size_t p = 0; p + 1 < uedges.size(); ++p) {
        double a = uedges[p], b = uedges[p + 1];
        double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        for (std::size_t i = 0; i < gl24.x.size(); ++i) {
            double u = mid + half * gl24.x[i];
            double wu = half * gl24.w[i];
            double fac = std::pow(1.0 - u, 1.0 - s) / (1.0 - s);
            for (std::size_t j = 0; j < gl32.x.size(); ++j) {
                double tau = 0.5 * (gl32.x[j] + 1.0);
                double wtau = 0.5 * gl32.w[j];
                double du = (1.0 - u) * std::pow(tau, 1.0 / (1.0 - s));
                double w = u + du;
                double ratio = (A_half(w) - A_half(u)) / du;
                I_D += wu * wtau * std::pow(ratio, -s) * fac;
            }
        }
    }
    double D2 = std::pow(static_cast<double>(N), 2.0 - s) * I_D;
    double L = 0.5 * static_cast<double>(N);
    double q = (D2 - W) / L;
    double zs = -zeta_critical(0.5);
    return (zs - q) * static_cast<double>(N) * static_cast<double>(N);
}

double t4_flat_box_q(int N, double s) {
    double D2 = std::pow(static_cast<double>(N), 2.0 - s) / ((1.0 - s) * (2.0 - s));
    double H = 0.0;
    for (int k = 1; k < N; ++k) {
        H += static_cast<double>(N - k) * std::pow(static_cast<double>(k), -s);
    }
    return (D2 - H) / static_cast<double>(N);
}

}  // namespace

int main() {
    auto gl24 = make_gauss_legendre(24);
    auto gl32 = make_gauss_legendre(32);

    // T1 checks (synthetic large-M_tilde formula regression checks ONLY, NOT claimed increment bounds!)
    double hls_31 = c_hls(1.0, 3.0);
    double hls_15 = c_hls(0.5, 1.0);
    double gap_1d_1 = t1_explicit_1d(1, 0.5, 1000.0, 0.5, 2.5, 0.25);
    double gap_1d_2 = t1_explicit_1d(2, 0.5, 10000.0, 0.5, 2.5, 0.25);
    double gap_1d_4 = t1_explicit_1d(4, 0.8, 10000.0, 0.5, 2.5, 0.25);

    // T2 checks
    double q075_s05 = 4.0 / (3.0 * kPi);
    double bulk_peak_05 = std::pow(0.5, 2.0);
    double alpha_crit_05 = 0.5 / (2.0 - 0.5);

    // T3 checks
    double z_05 = -zeta_critical(0.5);
    double z_m15 = -zeta_s_minus_2(0.5);
    double A_star_02 = (kPi * kPi * 1.2 / (6.0 * 0.2)) * (-zeta_s_minus_2(0.2));
    double A_star_05 = (kPi * kPi * 1.5 / (6.0 * 0.5)) * z_m15;
    double A_star_08 = (kPi * kPi * 1.8 / (6.0 * 0.8)) * (-zeta_s_minus_2(0.8));
    double sin_n2 = t3_sin_s05_gap_N2(2, gl24, gl32);
    double sin_n4 = t3_sin_s05_gap_N2(4, gl24, gl32);
    double sin_n8 = t3_sin_s05_gap_N2(8, gl24, gl32);

    // T4 checks
    double box_10_05 = t4_flat_box_q(10, 0.5);
    double box_50_05 = t4_flat_box_q(50, 0.5);
    double c0_1d_05 = (std::pow(2.0, 0.5) * 1.5 - 1.0) / (0.5 * 1.5);
    double c0_3d = 0.9 * std::pow(4.0 * kPi / 3.0, 1.0 / 3.0);

    // Sanity guards
    if (!(hls_31 > 2.29 && gap_1d_1 > 0.0 && sin_n8 > A_star_05 && c0_1d_05 > z_05)) {
        std::cerr << "FAIL: C++17 sanity check failed\n";
        return 1;
    }

    std::cout << std::setprecision(16)
              << "{\n"
              << "  \"t1_c_hls_d3_s1\": " << hls_31 << ",\n"
              << "  \"t1_c_hls_d1_s05\": " << hls_15 << ",\n"
              << "  \"t1_formula_reg_N1_s05_M1000\": " << gap_1d_1 << ",\n"
              << "  \"t1_formula_reg_N2_s05_M10000\": " << gap_1d_2 << ",\n"
              << "  \"t1_formula_reg_N4_s08_M10000\": " << gap_1d_4 << ",\n"
              << "  \"t2_q075_s05\": " << q075_s05 << ",\n"
              << "  \"t2_bulk_to_peak_s05\": " << bulk_peak_05 << ",\n"
              << "  \"t2_alpha_crit_s05\": " << alpha_crit_05 << ",\n"
              << "  \"t3_neg_zeta_05\": " << z_05 << ",\n"
              << "  \"t3_neg_zeta_m15\": " << z_m15 << ",\n"
              << "  \"t3_A_star_02\": " << A_star_02 << ",\n"
              << "  \"t3_A_star_05\": " << A_star_05 << ",\n"
              << "  \"t3_A_star_08\": " << A_star_08 << ",\n"
              << "  \"t3_sin_s05_gap_N2\": " << sin_n2 << ",\n"
              << "  \"t3_sin_s05_gap_N4\": " << sin_n4 << ",\n"
              << "  \"t3_sin_s05_gap_N8\": " << sin_n8 << ",\n"
              << "  \"t4_box_N10_s05\": " << box_10_05 << ",\n"
              << "  \"t4_box_N50_s05\": " << box_50_05 << ",\n"
              << "  \"t4_c0_1d_05\": " << c0_1d_05 << ",\n"
              << "  \"t4_c0_3d\": " << c0_3d << "\n"
              << "}\n";
    return 0;
}
