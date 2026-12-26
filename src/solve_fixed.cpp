// Portable ISO C++17 repaired solver & Fokker-Planck verifier for PC-015336.
// Dimensionless sextic order-parameter reference model:
//   U(z; a, b, c, h) = (a/2) z^2 - (c/3) z^3 + (b/4) z^4 + (1/6) z^6 - h z
//
// Subcommands:
//   eq-shard <t> <out.json> [L=4.0] [bins=4096]
//     Evaluates exact equilibrium quantities on the 96x96 shard (V = 32 << t)
//     using centered moments (eliminating catastrophic cancellation), log-shift
//     stabilization, 17-digit output, and both centered & raw Binder cumulants.
//   replay-check <t> <archive_results_t.json>
//     Replays archived solve.cpp PRNG/Euler-Maruyama & quadrature bit-for-bit
//     against all 9216 rows and prints max differences and pass status.
//   fp-grid <t> <nx> <ny> <nz> <L> <substeps> <mode:archive|noCSD> <out.json> [T_eff=30.72] [z0=-0.55] [ramp_amp=0.25]
//     Zero-MC-noise 1D Chang-Cooper positivity-preserving, mass-conserving
//     Fokker-Planck PDE solver (implicit backward Euler via Thomas algorithm).
//     mode=archive uses the archived critical-slowing-down mobility Gamma_j = 1/(1+(1+t)y/(a_j+0.05))
//     with fixed ramp step dtau=0.12 (ramp duration 256*0.12=30.72). mode=noCSD switches slowing down
//     OFF using uniform step dt = T_eff/(256*substeps) (Gamma_j = 1 when T_eff = 30.72).
//     Outputs [qx,qy,x,y,mean,k2,k3,k4,T_eff,min_p,mass_err,edge_mass,kl_eq].
//   fp-point <V> <a> <b> <h> <y> <t> <nz> <L> <substeps> <T_eff_override> <z0> <sigma0> [ramp_amp=0.25]
//     Single-point Fokker-Planck evolution from narrow Gaussian N(z0, sigma0^2).
//     If T_eff_override <= 0, uses the archived critical-slowing-down step dt_j = Gamma_j * 0.12.
//     If T_eff_override > 0, uses uniform dt (switches slowing down off; 30.72 => Gamma_j = 1).
//   mc-point <V> <a> <b> <h> <y> <t> <samples> <substeps> <T_eff_override> <seed>
//     Fixed-or-archived Langevin MC reporting both biased plug-in k4 and
//     Fisher's unbiased k4 estimator plus exact Gaussian-null SE.
//   eq-point <V> <a> <b> <h> <L> <bins>
//     Single-point high-precision equilibrium evaluation (centered moments).
//
// Compile:
//   g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror src/solve_fixed.cpp -o solve_fixed

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr int kGridN = 96;
constexpr int kArchSteps = 256;

struct EqResult {
    double mean;
    double var;      // kappa_2
    double chi;      // V * kappa_2
    double k3;       // kappa_3
    double k4;       // kappa_4
    double binder_c; // centered: 1 - mu4 / (3 * mu2^2)
    double binder_r; // archived raw: 1 - M4 / (3 * M2^2)
    double norm_tail_est;
};

struct Moments4 {
    double m1;
    double k2;
    double k3;
    double k4;
};

inline double potential_phi(double z, double V, double a, double b, double c, double h) {
    const double z2 = z * z;
    return -V * (z2 * (0.5 * a + z * (-c / 3.0 + z * (0.25 * b + z2 / 6.0))) - h * z);
}

inline double drift_neg_dU(double z, double a, double b, double c, double h) {
    const double z2 = z * z;
    return h - a * z + c * z2 - z * z2 * (b + z2);
}

EqResult eval_equilibrium(double V, double a, double b, double c, double h, double L, int bins) {
    if (V <= 0.0 || L <= 0.0 || bins < 16) {
        throw std::invalid_argument("Invalid parameters for eval_equilibrium");
    }
    const double dz = (2.0 * L) / static_cast<double>(bins);
    std::vector<double> phi(static_cast<std::size_t>(bins));
    double max_phi = -std::numeric_limits<double>::infinity();
    for (int j = 0; j < bins; ++j) {
        const double z = -L + (static_cast<double>(j) + 0.5) * dz;
        const double p = potential_phi(z, V, a, b, c, h);
        phi[static_cast<std::size_t>(j)] = p;
        if (p > max_phi) {
            max_phi = p;
        }
    }
    double Z = 0.0;
    double m1 = 0.0;
    double raw2 = 0.0;
    double raw4 = 0.0;
    double w_edge = 0.0;
    std::vector<double> w(static_cast<std::size_t>(bins));
    for (int j = 0; j < bins; ++j) {
        const double z = -L + (static_cast<double>(j) + 0.5) * dz;
        const double wj = std::exp(phi[static_cast<std::size_t>(j)] - max_phi);
        w[static_cast<std::size_t>(j)] = wj;
        Z += wj;
        m1 += wj * z;
        const double z2 = z * z;
        raw2 += wj * z2;
        raw4 += wj * z2 * z2;
        if (j == 0 || j == bins - 1) {
            w_edge += wj;
        }
    }
    m1 /= Z;
    raw2 /= Z;
    raw4 /= Z;

    // Centered moments eliminate catastrophic cancellation at large V.
    double mu2 = 0.0;
    double mu3 = 0.0;
    double mu4 = 0.0;
    for (int j = 0; j < bins; ++j) {
        const double z = -L + (static_cast<double>(j) + 0.5) * dz;
        const double d = z - m1;
        const double d2 = d * d;
        const double wj = w[static_cast<std::size_t>(j)];
        mu2 += wj * d2;
        mu3 += wj * d2 * d;
        mu4 += wj * d2 * d2;
    }
    mu2 /= Z;
    mu3 /= Z;
    mu4 /= Z;

    EqResult res{};
    res.mean = m1;
    res.var = mu2;
    res.chi = V * mu2;
    res.k3 = mu3;
    res.k4 = mu4 - 3.0 * mu2 * mu2;
    res.binder_c = 1.0 - mu4 / (3.0 * mu2 * mu2);
    res.binder_r = 1.0 - raw4 / (3.0 * raw2 * raw2);
    res.norm_tail_est = w_edge / Z;
    return res;
}

// Stable Bernoulli function B(x) = x / (exp(x) - 1) for Chang-Cooper scheme.
inline double bernoulli(double x) {
    if (std::abs(x) < 1e-4) {
        const double x2 = x * x;
        return 1.0 - 0.5 * x + x2 / 12.0 - (x2 * x2) / 720.0;
    }
    if (x > 700.0) {
        return 0.0;
    }
    if (x < -700.0) {
        return -x;
    }
    return x / std::expm1(x);
}

// Solve tridiagonal system A x = rhs using Thomas algorithm (A strictly diagonally dominant).
void solve_tridiag(const std::vector<double>& sub,
                   const std::vector<double>& diag,
                   const std::vector<double>& sup,
                   const std::vector<double>& rhs,
                   std::vector<double>& cprime,
                   std::vector<double>& dprime,
                   std::vector<double>& sol) {
    const std::size_t n = diag.size();
    cprime[0] = sup[0] / diag[0];
    dprime[0] = rhs[0] / diag[0];
    for (std::size_t i = 1; i < n; ++i) {
        const double denom = diag[i] - sub[i] * cprime[i - 1];
        cprime[i] = (i + 1 < n) ? (sup[i] / denom) : 0.0;
        dprime[i] = (rhs[i] - sub[i] * dprime[i - 1]) / denom;
    }
    sol[n - 1] = dprime[n - 1];
    for (std::size_t i = n - 1; i > 0; --i) {
        sol[i - 1] = dprime[i - 1] - cprime[i - 1] * sol[i];
    }
}

struct FpSummary {
    Moments4 mom;
    double T_eff;
    double min_p;
    double mass_err;
    double edge_mass;
    double kl_eq;
};

// Implicit backward-Euler Chang-Cooper solver for
//   dp/dt = d/dz [ U'(z,t) p + (1/V) dp/dz ]
// with zero-flux boundaries at z = +-L.
// Because the flux uses exact Scharfetter-Gummel / Bernoulli weights, the discrete
// stationary distribution equals exp(-V U(z)) at cell centers up to machine precision,
// and the backward-Euler matrix is an M-matrix (exact mass conservation & positivity).
FpSummary solve_fokker_planck(double V, double a, double b, double h, double y, int t_idx,
                              int nz, double L, int substeps, double T_eff_override,
                              double z0, double sigma0, double c = 0.0, double ramp_amp = 0.25) {
    const double dz = (2.0 * L) / static_cast<double>(nz);
    const double D = 1.0 / V;
    std::vector<double> z(static_cast<std::size_t>(nz));
    std::vector<double> p(static_cast<std::size_t>(nz));
    double psum = 0.0;
    if (sigma0 <= 0.0) {
        int best_k = 0;
        double best_d = std::numeric_limits<double>::infinity();
        for (int k = 0; k < nz; ++k) {
            const double zk = -L + (static_cast<double>(k) + 0.5) * dz;
            z[static_cast<std::size_t>(k)] = zk;
            p[static_cast<std::size_t>(k)] = 0.0;
            const double d = std::abs(zk - z0);
            if (d < best_d) {
                best_d = d;
                best_k = k;
            }
        }
        p[static_cast<std::size_t>(best_k)] = 1.0 / dz;
        psum = 1.0;
    } else {
        for (int k = 0; k < nz; ++k) {
            const double zk = -L + (static_cast<double>(k) + 0.5) * dz;
            z[static_cast<std::size_t>(k)] = zk;
            const double arg = -0.5 * ((zk - z0) / sigma0) * ((zk - z0) / sigma0);
            const double pk = (arg > -700.0) ? std::exp(arg) : 0.0;
            p[static_cast<std::size_t>(k)] = pk;
            psum += pk * dz;
        }
        if (psum <= 0.0) {
            throw std::runtime_error("Initial Gaussian fell outside domain");
        }
        for (int k = 0; k < nz; ++k) {
            p[static_cast<std::size_t>(k)] /= psum;
        }
    }

    const std::size_t n = static_cast<std::size_t>(nz);
    std::vector<double> sub(n, 0.0), diag(n, 0.0), sup(n, 0.0);
    std::vector<double> cprime(n, 0.0), dprime(n, 0.0), pnext(n, 0.0);

    const int outer = kArchSteps;
    double T_eff = 0.0;
    double min_p = 1.0;

    // Schedule matching archived solve.cpp when T_eff_override <= 0:
    // fixed ramp duration 256*0.12 = 30.72 (u = j/255.0 for j = 0..255) with
    // critical-slowing-down mobility Gamma_j = 1 / (1 + (1+t)*y/(a_j+0.05)),
    // giving effective relaxation-time step dt_arch = Gamma_j * 0.12.
    // Setting T_eff_override > 0 switches slowing down OFF (Gamma_j = 1 at 30.72).
    const double fixed_dt = (T_eff_override > 0.0)
        ? (T_eff_override / static_cast<double>(outer * substeps))
        : 0.0;

    for (int j = 0; j < outer; ++j) {
        const double u = static_cast<double>(j) / static_cast<double>(outer - 1);
        const double aa = a + 0.6 * (1.0 - u) * (1.0 - u);
        const double hh = h - ramp_amp * (1.0 - u);
        const double dt_arch = 0.12 / (1.0 + static_cast<double>(1 + t_idx) * y / (aa + 0.05));
        const double dt_sub = (T_eff_override > 0.0) ? fixed_dt : (dt_arch / static_cast<double>(substeps));

        for (int s = 0; s < substeps; ++s) {
            T_eff += dt_sub;
            // Reset matrix: p^{n+1}_k + (dt/dz) * (J_{k+1/2} - J_{k-1/2}) = p^n_k
            // where J_{k+1/2} = -(D/dz) [ B(-Pe) p_{k+1} - B(+Pe) p_k ],
            // with Pe = V * (U(z_{k+1}) - U(z_k)) so stationary J=0 gives p_{k+1}/p_k = exp(-Pe).
            std::fill(sub.begin(), sub.end(), 0.0);
            std::fill(diag.begin(), diag.end(), 1.0);
            std::fill(sup.begin(), sup.end(), 0.0);
            const double alpha = (dt_sub * D) / (dz * dz);
            for (int k = 0; k < nz - 1; ++k) {
                const std::size_t idx = static_cast<std::size_t>(k);
                const double U_k = -potential_phi(z[idx], 1.0, aa, b, c, hh);
                const double U_kp1 = -potential_phi(z[idx + 1], 1.0, aa, b, c, hh);
                const double Pe = V * (U_kp1 - U_k);
                const double bm = bernoulli(-Pe); // coeff of p_{k+1}
                const double bp = bernoulli(Pe);  // coeff of p_k
                // Contribution to row k: +(dt/dz) J_{k+1/2} = -alpha*(bm*p_{k+1} - bp*p_k)
                diag[idx] += alpha * bp;
                sup[idx] -= alpha * bm;
                // Contribution to row k+1: -(dt/dz) J_{k+1/2} = +alpha*(bm*p_{k+1} - bp*p_k)
                sub[idx + 1] -= alpha * bp;
                diag[idx + 1] += alpha * bm;
            }
            solve_tridiag(sub, diag, sup, p, cprime, dprime, pnext);
            p.swap(pnext);
            for (double v : p) {
                if (v < min_p) {
                    min_p = v;
                }
            }
        }
    }

    double mass = 0.0;
    double m1 = 0.0;
    for (int k = 0; k < nz; ++k) {
        const std::size_t idx = static_cast<std::size_t>(k);
        const double wk = p[idx] * dz;
        mass += wk;
        m1 += wk * z[idx];
    }
    m1 /= mass;
    double mu2 = 0.0, mu3 = 0.0, mu4 = 0.0;
    for (int k = 0; k < nz; ++k) {
        const std::size_t idx = static_cast<std::size_t>(k);
        const double wk = p[idx] * dz / mass;
        const double d = z[idx] - m1;
        const double d2 = d * d;
        mu2 += wk * d2;
        mu3 += wk * d2 * d;
        mu4 += wk * d2 * d2;
    }
    // Exact discrete relative entropy D_KL(p_FP || p_eq) on the same cell centers
    // (where p_eq is the exact stationary state of the Chang-Cooper operator).
    double max_phi_eq = -std::numeric_limits<double>::infinity();
    for (int k = 0; k < nz; ++k) {
        const double phi_k = potential_phi(z[static_cast<std::size_t>(k)], V, a, b, c, h);
        if (phi_k > max_phi_eq) {
            max_phi_eq = phi_k;
        }
    }
    double Z_eq_sum = 0.0;
    for (int k = 0; k < nz; ++k) {
        Z_eq_sum += std::exp(potential_phi(z[static_cast<std::size_t>(k)], V, a, b, c, h) - max_phi_eq);
    }
    const double logZ_eq = std::log(Z_eq_sum * dz);
    double kl_eq = 0.0;
    for (int k = 0; k < nz; ++k) {
        const std::size_t idx = static_cast<std::size_t>(k);
        const double pk = p[idx] / mass;
        if (pk > 0.0) {
            const double log_peq = (potential_phi(z[idx], V, a, b, c, h) - max_phi_eq) - logZ_eq;
            kl_eq += pk * dz * (std::log(pk) - log_peq);
        }
    }

    FpSummary out{};
    out.mom.m1 = m1;
    out.mom.k2 = mu2;
    out.mom.k3 = mu3;
    out.mom.k4 = mu4 - 3.0 * mu2 * mu2;
    out.T_eff = T_eff;
    out.min_p = min_p;
    out.mass_err = std::abs(mass - 1.0);
    out.edge_mass = (p[0] + p[n - 1]) * dz;
    out.kl_eq = kl_eq;
    return out;
}

// Compute archived solve.cpp row exactly for bit-level replay verification.
void replay_check(int t_idx, const std::string& path) {
    std::ifstream f(path);
    if (!f) {
        throw std::runtime_error("Cannot open archive file: " + path);
    }
    std::string content((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    const std::string key = "\"rows\":[";
    const std::size_t pos = content.find(key);
    if (pos == std::string::npos) {
        throw std::runtime_error("Missing rows array in archive JSON");
    }

    const int id = 15336;
    const double V = static_cast<double>(32 << t_idx);
    std::size_t cursor = pos + key.size();
    double max_eq_diff = 0.0;
    double max_ex_diff = 0.0;
    double max_b_diff = 0.0;
    int checked = 0;

    for (int i = 0; i < kGridN * kGridN; ++i) {
        const std::size_t lb = content.find('[', cursor);
        const std::size_t rb = content.find(']', lb);
        if (lb == std::string::npos || rb == std::string::npos) {
            throw std::runtime_error("Truncated row array at i=" + std::to_string(i));
        }
        std::string row_str = content.substr(lb + 1, rb - lb - 1);
        cursor = rb + 1;
        for (char& ch : row_str) {
            if (ch == ',') {
                ch = ' ';
            }
        }
        std::istringstream iss(row_str);
        double cols[11];
        for (int c = 0; c < 11; ++c) {
            if (!(iss >> cols[c])) {
                throw std::runtime_error("Failed to parse column at i=" + std::to_string(i));
            }
        }

        const double x = (static_cast<double>(i % kGridN) + 0.5) / static_cast<double>(kGridN);
        const double y = (static_cast<double>(i / kGridN) + 0.5) / static_cast<double>(kGridN);
        const double a = 0.02 + 0.3 * std::pow(2.0 * x - 1.0, 2.0);
        const double b = 1.0;
        const double c = 0.0;
        const double h = 0.22 * (x - 0.5);

        // Archived midpoint rule on [-2.5, 2.5] with 2048 bins
        const int bins = 2048;
        double maxl = -1e300;
        double Z = 0.0, M = 0.0, M2 = 0.0, M3 = 0.0, M4 = 0.0;
        for (int j = 0; j < bins; ++j) {
            const double z = 5.0 * (j + 0.5) / bins - 2.5;
            maxl = std::max(maxl, potential_phi(z, V, a, b, c, h));
        }
        for (int j = 0; j < bins; ++j) {
            const double z = 5.0 * (j + 0.5) / bins - 2.5;
            const double w = std::exp(potential_phi(z, V, a, b, c, h) - maxl);
            Z += w;
            M += w * z;
            M2 += w * z * z;
            M3 += w * z * z * z;
            M4 += w * z * z * z * z;
        }
        M /= Z;
        M2 /= Z;
        M3 /= Z;
        M4 /= Z;
        const double var = M2 - M * M;
        const double k4 = M4 - 4.0 * M3 * M + 6.0 * M2 * M * M - 3.0 * std::pow(M, 4.0) - 3.0 * var * var;
        const double binder = 1.0 - M4 / (3.0 * M2 * M2);

        // Archived Langevin replay with exact seed and distribution call order
        std::mt19937_64 g(20000000ULL * static_cast<unsigned long long>(id)
                          + static_cast<unsigned long long>(t_idx) * 1000000ULL
                          + static_cast<unsigned long long>(i));
        std::normal_distribution<double> norm;
        double S[4] = {0.0, 0.0, 0.0, 0.0};
        const int samples = 512;
        for (int q = 0; q < samples; ++q) {
            double z = -0.55;
            for (int j = 0; j < 256; ++j) {
                const double u = j / 255.0;
                const double aa = a + 0.6 * (1.0 - u) * (1.0 - u);
                const double hh = h - 0.25 * (1.0 - u);
                const double dt = 0.12 / (1.0 + static_cast<double>(1 + t_idx) * y / (aa + 0.05));
                z += dt * (hh - aa * z - z * z * z * (b + z * z)) + std::sqrt(2.0 * dt / V) * norm(g);
            }
            double r = z;
            for (int l = 0; l < 4; ++l) {
                S[l] += r / samples;
                r *= z;
            }
        }
        const double w = S[1] - S[0] * S[0];
        const double extra = S[3] - 4.0 * S[2] * S[0] + 6.0 * S[1] * std::pow(S[0], 2.0)
                             - 3.0 * std::pow(S[0], 4.0) - 3.0 * w * w;

        max_eq_diff = std::max(max_eq_diff, std::abs(M - cols[6]));
        max_eq_diff = std::max(max_eq_diff, std::abs(var * V - cols[7]));
        max_eq_diff = std::max(max_eq_diff, std::abs(k4 - cols[8]));
        max_b_diff = std::max(max_b_diff, std::abs(binder - cols[9]));
        max_ex_diff = std::max(max_ex_diff, std::abs(extra - cols[10]));
        ++checked;
    }

    std::cout << std::setprecision(17)
              << "{\"t\":" << t_idx
              << ",\"V\":" << (32 << t_idx)
              << ",\"rows_checked\":" << checked
              << ",\"max_eq_diff\":" << max_eq_diff
              << ",\"max_binder_diff\":" << max_b_diff
              << ",\"max_extra_diff\":" << max_ex_diff
              << "}\n";
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) {
            std::cerr << "Usage: solve_fixed <eq-shard|replay-check|fp-grid|fp-point|mc-point|eq-point> ...\n";
            return 2;
        }
        const std::string cmd = argv[1];

        if (cmd == "eq-shard") {
            if (argc < 4) {
                throw std::invalid_argument("eq-shard <t> <out.json> [L=4.0] [bins=4096]");
            }
            const int t_idx = std::stoi(argv[2]);
            if (t_idx < 0 || t_idx > 3) {
                throw std::invalid_argument("t must be in [0, 3]");
            }
            const std::string out_path = argv[3];
            const double L = (argc >= 5) ? std::stod(argv[4]) : 4.0;
            const int bins = (argc >= 6) ? std::stoi(argv[5]) : 4096;
            const double V = static_cast<double>(32 << t_idx);

            std::ofstream out(out_path);
            if (!out) {
                throw std::runtime_error("Cannot write " + out_path);
            }
            out << std::setprecision(17)
                << "{\"pc\":15336,\"V\":" << (32 << t_idx)
                << ",\"L\":" << L << ",\"bins\":" << bins
                << ",\"columns\":\"x a h mean var chi k3 k4 binder_centered binder_raw tail_est\",\"rows\":[";
            for (int ix = 0; ix < kGridN; ++ix) {
                const double x = (static_cast<double>(ix) + 0.5) / static_cast<double>(kGridN);
                const double a = 0.02 + 0.3 * (2.0 * x - 1.0) * (2.0 * x - 1.0);
                const double h = 0.22 * (x - 0.5);
                const EqResult r = eval_equilibrium(V, a, 1.0, 0.0, h, L, bins);
                out << (ix ? "," : "")
                    << "[" << x << "," << a << "," << h << ","
                    << r.mean << "," << r.var << "," << r.chi << ","
                    << r.k3 << "," << r.k4 << ","
                    << r.binder_c << "," << r.binder_r << "," << r.norm_tail_est << "]";
            }
            out << "]}\n";
            return 0;
        }

        if (cmd == "replay-check") {
            if (argc < 4) {
                throw std::invalid_argument("replay-check <t> <results_t.json>");
            }
            const int t_idx = std::stoi(argv[2]);
            replay_check(t_idx, argv[3]);
            return 0;
        }

        if (cmd == "eq-point") {
            if (argc < 8) {
                throw std::invalid_argument("eq-point <V> <a> <b> <h> <L> <bins>");
            }
            const double V = std::stod(argv[2]);
            const double a = std::stod(argv[3]);
            const double b = std::stod(argv[4]);
            const double h = std::stod(argv[5]);
            const double L = std::stod(argv[6]);
            const int bins = std::stoi(argv[7]);
            const EqResult r = eval_equilibrium(V, a, b, 0.0, h, L, bins);
            std::cout << std::setprecision(17)
                      << "{\"mean\":" << r.mean
                      << ",\"var\":" << r.var
                      << ",\"chi\":" << r.chi
                      << ",\"k3\":" << r.k3
                      << ",\"k4\":" << r.k4
                      << ",\"binder_centered\":" << r.binder_c
                      << ",\"binder_raw\":" << r.binder_r
                      << ",\"tail_est\":" << r.norm_tail_est
                      << "}\n";
            return 0;
        }

        if (cmd == "fp-point") {
            if (argc < 14) {
                throw std::invalid_argument(
                    "fp-point <V> <a> <b> <h> <y> <t> <nz> <L> <substeps> <T_eff_override> <z0> <sigma0> [ramp_amp=0.25]");
            }
            const double ramp_arg = (argc >= 15) ? std::stod(argv[14]) : 0.25;
            const FpSummary s = solve_fokker_planck(
                std::stod(argv[2]), std::stod(argv[3]), std::stod(argv[4]), std::stod(argv[5]),
                std::stod(argv[6]), std::stoi(argv[7]), std::stoi(argv[8]), std::stod(argv[9]),
                std::stoi(argv[10]), std::stod(argv[11]), std::stod(argv[12]), std::stod(argv[13]),
                0.0, ramp_arg);
            std::cout << std::setprecision(17)
                      << "{\"mean\":" << s.mom.m1
                      << ",\"k2\":" << s.mom.k2
                      << ",\"k3\":" << s.mom.k3
                      << ",\"k4\":" << s.mom.k4
                      << ",\"T_eff\":" << s.T_eff
                      << ",\"min_p\":" << s.min_p
                      << ",\"mass_err\":" << s.mass_err
                      << ",\"edge_mass\":" << s.edge_mass
                      << ",\"kl_eq\":" << s.kl_eq
                      << "}\n";
            return 0;
        }

        if (cmd == "fp-grid") {
            if (argc < 10) {
                throw std::invalid_argument(
                    "fp-grid <t> <nx> <ny> <nz> <L> <substeps> <mode:archive|noCSD> <out.json> [T_eff=30.72] [z0=-0.55] [ramp_amp=0.25]");
            }
            const int t_idx = std::stoi(argv[2]);
            const int nx = std::stoi(argv[3]);
            const int ny = std::stoi(argv[4]);
            const int nz = std::stoi(argv[5]);
            const double L = std::stod(argv[6]);
            const int substeps = std::stoi(argv[7]);
            const std::string mode = argv[8];
            if (mode != "archive" && mode != "noCSD") {
                throw std::invalid_argument("mode must be 'archive' or 'noCSD'");
            }
            const std::string out_path = argv[9];
            const double T_eff_arg = (argc >= 11) ? std::stod(argv[10]) : 30.72;
            const double z0_arg = (argc >= 12) ? std::stod(argv[11]) : -0.55;
            const double ramp_arg = (argc >= 13) ? std::stod(argv[12]) : 0.25;
            const double T_eff_ov = (mode == "noCSD") ? T_eff_arg : -1.0;
            const double V = static_cast<double>(32 << t_idx);

            std::ofstream out(out_path);
            if (!out) {
                throw std::runtime_error("Cannot write " + out_path);
            }
            out << std::setprecision(17)
                << "{\"V\":" << (32 << t_idx) << ",\"t\":" << t_idx
                << ",\"mode\":\"" << mode << "\",\"z0\":" << z0_arg
                << ",\"ramp_amp\":" << ramp_arg << ",\"rows\":[";
            bool first = true;
            for (int iy = 0; iy < ny; ++iy) {
                const int qy = (ny == 1) ? 0 : (iy * (kGridN - 1) + (ny - 1) / 2) / (ny - 1);
                const double y = (static_cast<double>(qy) + 0.5) / static_cast<double>(kGridN);
                for (int ix = 0; ix < nx; ++ix) {
                    // Rounded index ensures exact mirror pairs qx(ix) + qx(nx-1-ix) == kGridN - 1 for even nx.
                    const int qx = (nx == 1) ? 0 : (ix * (kGridN - 1) + (nx - 1) / 2) / (nx - 1);
                    const double x = (static_cast<double>(qx) + 0.5) / static_cast<double>(kGridN);
                    const double a = 0.02 + 0.3 * (2.0 * x - 1.0) * (2.0 * x - 1.0);
                    const double h = 0.22 * (x - 0.5);
                    const FpSummary s = solve_fokker_planck(
                        V, a, 1.0, h, y, t_idx, nz, L, substeps, T_eff_ov, z0_arg, 0.015, 0.0, ramp_arg);
                    out << (first ? "" : ",")
                        << "[" << qx << "," << qy << "," << x << "," << y << ","
                        << s.mom.m1 << "," << s.mom.k2 << "," << s.mom.k3 << "," << s.mom.k4 << ","
                        << s.T_eff << "," << s.min_p << "," << s.mass_err << "," << s.edge_mass << ","
                        << s.kl_eq << "]";
                    first = false;
                }
            }
            out << "]}\n";
            return 0;
        }

        if (cmd == "mc-point") {
            if (argc < 12) {
                throw std::invalid_argument(
                    "mc-point <V> <a> <b> <h> <y> <t> <samples> <substeps> <T_eff_override> <seed>");
            }
            const double V = std::stod(argv[2]);
            const double a = std::stod(argv[3]);
            const double b = std::stod(argv[4]);
            const double h = std::stod(argv[5]);
            const double y = std::stod(argv[6]);
            const int t_idx = std::stoi(argv[7]);
            const int samples = std::stoi(argv[8]);
            const int substeps = std::stoi(argv[9]);
            const double T_eff_ov = std::stod(argv[10]);
            const unsigned long long seed = std::stoull(argv[11]);
            if (samples < 4) {
                throw std::invalid_argument("samples must be >= 4 for Fisher k4");
            }
            std::mt19937_64 g(seed);
            std::normal_distribution<double> norm;
            std::vector<double> zs(static_cast<std::size_t>(samples));
            const int total_steps = kArchSteps * substeps;
            const double fixed_dt = (T_eff_ov > 0.0) ? (T_eff_ov / static_cast<double>(total_steps)) : 0.0;
            for (int q = 0; q < samples; ++q) {
                double z = -0.55;
                for (int j = 0; j < kArchSteps; ++j) {
                    const double u = static_cast<double>(j) / static_cast<double>(kArchSteps - 1);
                    const double aa = a + 0.6 * (1.0 - u) * (1.0 - u);
                    const double hh = h - 0.25 * (1.0 - u);
                    const double dt = (T_eff_ov > 0.0)
                        ? fixed_dt
                        : (0.12 / (1.0 + static_cast<double>(1 + t_idx) * y / (aa + 0.05))) / static_cast<double>(substeps);
                    const double noise_s = std::sqrt(2.0 * dt / V);
                    for (int s = 0; s < substeps; ++s) {
                        z += dt * drift_neg_dU(z, aa, b, 0.0, hh) + noise_s * norm(g);
                    }
                }
                zs[static_cast<std::size_t>(q)] = z;
            }
            double mean = 0.0;
            for (double z : zs) {
                mean += z;
            }
            mean /= static_cast<double>(samples);
            double m2 = 0.0, m3 = 0.0, m4 = 0.0;
            for (double z : zs) {
                const double d = z - mean;
                const double d2 = d * d;
                m2 += d2;
                m3 += d2 * d;
                m4 += d2 * d2;
            }
            const double n = static_cast<double>(samples);
            m2 /= n;
            m3 /= n;
            m4 /= n;
            const double k4_plug = m4 - 3.0 * m2 * m2;
            const double k2_unb = m2 * n / (n - 1.0);
            const double k4_fisher = (n * n / ((n - 1.0) * (n - 2.0) * (n - 3.0)))
                                     * ((n + 1.0) * m4 - 3.0 * (n - 1.0) * m2 * m2);
            const double se_gauss = std::sqrt(24.0 * n * (n + 1.0) / ((n - 1.0) * (n - 2.0) * (n - 3.0)))
                                    * k2_unb * k2_unb;
            std::cout << std::setprecision(17)
                      << "{\"mean\":" << mean
                      << ",\"k2_unb\":" << k2_unb
                      << ",\"k3_plug\":" << m3
                      << ",\"k4_plug\":" << k4_plug
                      << ",\"k4_fisher\":" << k4_fisher
                      << ",\"k4_fisher_gauss_se\":" << se_gauss
                      << "}\n";
            return 0;
        }

        throw std::invalid_argument("Unknown subcommand: " + cmd);
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 1;
    }
}
