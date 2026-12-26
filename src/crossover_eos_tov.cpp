// Zero-dependency ISO C++17 unified finite-(n_B, T, Y_e) hadron-quark crossover EOS
// and hot-TOV / Gamma_th / post-merger proxy solver for PC-003733.
//
// Physics model (all derivatives analytic via envelope theorem + implicit-function
// theorem Schur complement; zero noisy finite differences for s, n_B, n_Q, C_V, c_s^2):
//   - Hadronic branch P_H(T, mu_B, mu_Q): nonlinear sigma-omega-rho + omega-rho RMF
//     nucleons (n, p) + neutral thermal pion bath (pi^{+,0,-}, mu_pi=0), with global
//     Gibbs maximization across vacuum and nuclear-liquid branches.
//   - Quark branch P_Q(T, mu_B, mu_Q): 3-flavor (u, d, s; N_c=3) vector-repulsive
//     bagged quasiparticle quark matter with self-consistent BCS 2SC diquark pairing
//     Delta(T, mu_bar*, delta_mu*) + Polyakov-suppressed thermal gluon bath.
//   - Crossover: grand-canonical log-sum-exp P_gamma = (1/gamma) ln(e^{g P_H} + e^{g P_Q})
//     (gamma > 0: provably convex wherever P_H, P_Q are convex; plus Theorem 1b
//     negative-gamma Schur-complement stability-boundary verification).
//   - Leptons: relativistic e^+/-, mu^+/- (and trapped nu_e/nubar_e for fixed Y_L).
//
// Units: hbar = c = k_B = 1; energy/T/mu in MeV; length in fm; n_0 = 0.16 fm^-3.
// Compile: g++ -O2 -std=c++17 -Wall -Wextra -o crossover_eos_tov src/crossover_eos_tov.cpp

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr double HBARC = 197.3269804;       // MeV * fm
constexpr double HBARC3 = HBARC * HBARC * HBARC;
constexpr double PI = 3.1415926535897932384626433832795;
constexpr double N0_SAT = 0.16;             // fm^-3 (reference saturation density)
constexpr double M_NUC = 939.0;             // MeV
constexpr double MASS_PI = 138.0;           // MeV
constexpr double MASS_E  = 0.51099895;      // MeV
constexpr double MASS_MU = 105.6583755;     // MeV
constexpr double M_U   = 5.5;               // MeV
constexpr double M_S   = 115.0;             // MeV
constexpr double MSUN_KM = 1.4766250385;    // G M_sun / c^2 in km
constexpr double MEVFM3_TO_KM2 = 1.32379438e-6;

inline double log1p_exp(double x) {
    if (x > 40.0) return x;
    if (x < -40.0) return std::exp(x);
    return std::log1p(std::exp(x));
}
inline double fd(double x) {
    if (x > 45.0) return 0.0;
    if (x < -45.0) return 1.0;
    return 1.0 / (1.0 + std::exp(x));
}
inline double dfd_neg(double x) {
    double a = std::fabs(x);
    if (a > 45.0) return 0.0;
    double e = std::exp(-a);
    double d = 1.0 + e;
    return e / (d * d);
}
inline double bose_log(double x) {
    if (x > 45.0) return std::exp(-x);
    return -std::log(-std::expm1(-x));
}

struct GLRule {
    int n;
    std::vector<double> x, w;
    explicit GLRule(int n_) : n(n_), x(n_), w(n_) {
        int m = (n + 1) / 2;
        for (int i = 0; i < m; ++i) {
            double z = std::cos(PI * (i + 0.75) / (n + 0.5));
            double pp = 0.0;
            for (int it = 0; it < 60; ++it) {
                double p1 = 1.0, p2 = 0.0;
                for (int j = 1; j <= n; ++j) {
                    double p3 = p2;
                    p2 = p1;
                    p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
                }
                pp = n * (z * p1 - p2) / (z * z - 1.0);
                double z1 = z;
                z = z1 - p1 / pp;
                if (std::fabs(z - z1) < 1e-15) break;
            }
            x[i] = -z;
            x[n - 1 - i] = z;
            double wt = 2.0 / ((1.0 - z * z) * pp * pp);
            w[i] = wt;
            w[n - 1 - i] = wt;
        }
    }
};

const GLRule& gl24() { static const GLRule r(16); return r; }

struct FGOut {
    double P = 0.0, s = 0.0, n = 0.0, ns = 0.0;
    double P_TT = 0.0, P_Tm = 0.0, P_mm = 0.0;
    double P_TM = 0.0, P_mM = 0.0, P_MM = 0.0;
};

FGOut fermi_gas(double T, double mu, double m, double g_deg) {
    FGOut out;
    double T_eff = std::max(T, 0.25);
    double invT = 1.0 / T_eff;
    double pref = g_deg / (2.0 * PI * PI);
    double m2 = m * m;
    double pF = (std::fabs(mu) > m) ? std::sqrt(std::max(0.0, mu * mu - m2)) : 0.0;
    double hi_win = std::max(pF + 20.0 * T_eff, m + 20.0 * T_eff);
    double edges[5]; int ne = 0;
    edges[ne++] = 0.0;
    if (pF > 10.0 * T_eff) edges[ne++] = pF - 10.0 * T_eff;
    if (pF > 0.0 && pF + 10.0 * T_eff < hi_win) edges[ne++] = pF + 10.0 * T_eff;
    edges[ne++] = hi_win;
    edges[ne++] = hi_win + 20.0 * T_eff;
    const auto& gl = gl24();

    for (int seg = 0; seg < ne - 1; ++seg) {
        double a = edges[seg], b = edges[seg + 1];
        if (b <= a) continue;
        double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        for (int i = 0; i < gl.n; ++i) {
            double p = mid + half * gl.x[i];
            double w = half * gl.w[i] * p * p;
            double E = std::sqrt(p * p + m2);
            double xm = (E - mu) * invT, xp = (E + mu) * invT;
            double fp = fd(xm), fa = fd(xp);
            double gp = dfd_neg(xm), ga = dfd_neg(xp);
            double lp = log1p_exp(-xm), la = log1p_exp(-xp);
            double mE = (E > 0.0) ? m / E : 0.0;
            double d_mE = (E > 0.0) ? (p * p) / (E * E * E) : 0.0;
            out.P += w * T_eff * (lp + la);
            out.s += w * (lp + la + xm * fp + xp * fa);
            out.n += w * (fp - fa);
            out.ns += w * mE * (fp + fa);
            out.P_mm += w * invT * (gp + ga);
            out.P_Tm += w * invT * (xm * gp - xp * ga);
            out.P_TT += w * invT * (xm * xm * gp + xp * xp * ga);
            out.P_mM -= w * mE * invT * (gp - ga);
            out.P_TM -= w * mE * invT * (xm * gp + xp * ga);
            out.P_MM += w * (-d_mE * (fp + fa) + mE * mE * invT * (gp + ga));
        }
    }
    out.P *= pref; out.s *= pref; out.n *= pref; out.ns *= pref;
    out.P_TT *= pref; out.P_Tm *= pref; out.P_mm *= pref;
    out.P_TM *= pref; out.P_mM *= pref; out.P_MM *= pref;
    return out;
}

struct PionOut { double P = 0.0, s = 0.0, P_TT = 0.0; };
PionOut pion_bath(double T) {
    PionOut out;
    if (T < 4.0) return out;
    double invT = 1.0 / T;
    double pref = 3.0 / (2.0 * PI * PI);
    double pmax = 30.0 * T + MASS_PI;
    const auto& gl = gl24();
    double mid = 0.5 * pmax, half = 0.5 * pmax;
    for (int i = 0; i < gl.n; ++i) {
        double p = mid + half * gl.x[i];
        double w = half * gl.w[i] * p * p;
        double E = std::sqrt(p * p + MASS_PI * MASS_PI);
        double x = E * invT;
        if (x > 45.0) continue;
        double ex = std::exp(-x);
        double b = ex / (1.0 - ex);
        double bp = ex / ((1.0 - ex) * (1.0 - ex));
        double bl = bose_log(x);
        out.P += w * T * bl;
        out.s += w * (bl + x * b);
        out.P_TT += w * invT * x * x * bp;
    }
    out.P *= pref; out.s *= pref; out.P_TT *= pref;
    return out;
}

struct PhaseOut {
    double P = 0.0, s = 0.0, nB = 0.0, nQ = 0.0;
    double h[3][3] = {{0}};
    double M_eff = M_NUC;
    double Delta = 0.0;
};

// ---------------------------------------------------------------------------
// 1. Hadronic branch: nonlinear sigma-omega-rho + omega-rho RMF
// ---------------------------------------------------------------------------
struct RMFParams {
    // Calibrated nonlinear RMF parameter set (globally bounded c_sig > 0, Lambda_v > 0)
    // Target: n0 ~ 0.155 fm^-3, E/A ~ -16.0 MeV, M*/M ~ 0.65, K0 ~ 250 MeV, J ~ 31 MeV
    double gs_over_ms_fm2 = 10.35;
    double gw_over_mw_fm2 = 5.65;
    double gr_over_mr_fm2 = 4.65;
    double b_sig = 0.00380;
    double c_sig = 0.00260;
    double Lambda_v = 0.040;
    double ms = 508.194, mw = 782.501, mr = 763.0;
    double gs() const { return ms * std::sqrt(gs_over_ms_fm2) / HBARC; }
    double gw() const { return mw * std::sqrt(gw_over_mw_fm2) / HBARC; }
    double gr() const { return mr * std::sqrt(gr_over_mr_fm2) / HBARC; }
};

static bool solve_rmf_branch(double T, double muB, double muQ, const RMFParams& prm,
                             double S0, double W0, double R0, PhaseOut& out) {
    double gs = prm.gs(), gw = prm.gw(), gr = prm.gr();
    double inv_cs2 = (prm.ms * prm.ms) / (gs * gs);
    double inv_cw2 = (prm.mw * prm.mw) / (gw * gw);
    double inv_cr2 = (prm.mr * prm.mr) / (gr * gr);
    double b = prm.b_sig, c = prm.c_sig, Lv = prm.Lambda_v;

    double S = S0, W = W0, R = R0;
    FGOut fp, fn;
    double J[3][3];
    bool converged = false;
    for (int it = 0; it < 60; ++it) {
        double Mstar = std::max(50.0, M_NUC - S);
        double mup_s = muB + muQ - W - 0.5 * R;
        double mun_s = muB - W + 0.5 * R;
        fp = fermi_gas(T, mup_s, Mstar, 2.0);
        fn = fermi_gas(T, mun_s, Mstar, 2.0);
        double g0 = (fp.ns + fn.ns) - (S * inv_cs2 + b * M_NUC * S * S + c * S * S * S);
        double g1 = -(fp.n + fn.n) + (W * inv_cw2 + 2.0 * Lv * W * R * R);
        double g2 = -0.5 * (fp.n - fn.n) + (R * inv_cr2 + 2.0 * Lv * W * W * R);

        double scale = std::max(1e3, std::pow(std::max(200.0, muB), 3) * 0.005);
        double res = std::max({std::fabs(g0), std::fabs(g1), std::fabs(g2)}) / scale;
        if (res < 1e-12) { converged = true; break; }

        J[0][0] = (fp.P_MM + fn.P_MM) - (inv_cs2 + 2.0 * b * M_NUC * S + 3.0 * c * S * S);
        J[0][1] = fp.P_mM + fn.P_mM;
        J[0][2] = 0.5 * (fp.P_mM - fn.P_mM);
        J[1][0] = J[0][1];
        J[1][1] = (fp.P_mm + fn.P_mm) + (inv_cw2 + 2.0 * Lv * R * R);
        J[1][2] = 0.5 * (fp.P_mm - fn.P_mm) + 4.0 * Lv * W * R;
        J[2][0] = J[0][2];
        J[2][1] = J[1][2];
        J[2][2] = 0.25 * (fp.P_mm + fn.P_mm) + (inv_cr2 + 2.0 * Lv * W * W);

        double A[3][4] = {
            {J[0][0], J[0][1], J[0][2], -g0},
            {J[1][0], J[1][1], J[1][2], -g1},
            {J[2][0], J[2][1], J[2][2], -g2},
        };
        for (int k = 0; k < 3; ++k) {
            int piv = k;
            for (int r = k + 1; r < 3; ++r)
                if (std::fabs(A[r][k]) > std::fabs(A[piv][k])) piv = r;
            if (piv != k)
                for (int j = k; j < 4; ++j) std::swap(A[k][j], A[piv][j]);
            if (std::fabs(A[k][k]) < 1e-30) return false;
            for (int r = k + 1; r < 3; ++r) {
                double f = A[r][k] / A[k][k];
                for (int j = k; j < 4; ++j) A[r][j] -= f * A[k][j];
            }
        }
        double d[3] = {0, 0, 0};
        for (int k = 2; k >= 0; --k) {
            double sum = A[k][3];
            for (int j = k + 1; j < 3; ++j) sum -= A[k][j] * d[j];
            d[k] = sum / A[k][k];
        }
        double alpha = 1.0;
        if (S + d[0] < 0.0) alpha = std::min(alpha, -S / d[0] * 0.9);
        if (S + d[0] > M_NUC - 55.0) alpha = std::min(alpha, (M_NUC - 55.0 - S) / d[0] * 0.9);
        if (W + d[1] < 0.0) alpha = std::min(alpha, -W / d[1] * 0.9);
        double maxstep = std::max({std::fabs(d[0]), std::fabs(d[1]), std::fabs(d[2])});
        if (maxstep > 160.0) alpha = std::min(alpha, 160.0 / maxstep);
        S += alpha * d[0];
        W += alpha * d[1];
        R += alpha * d[2];
    }
    if (!converged) return false;

    double Mstar = std::max(50.0, M_NUC - S);
    double mup_s = muB + muQ - W - 0.5 * R;
    double mun_s = muB - W + 0.5 * R;
    fp = fermi_gas(T, mup_s, Mstar, 2.0);
    fn = fermi_gas(T, mun_s, Mstar, 2.0);
    PionOut pi = pion_bath(T);

    J[0][0] = (fp.P_MM + fn.P_MM) - (inv_cs2 + 2.0 * b * M_NUC * S + 3.0 * c * S * S);
    J[0][1] = fp.P_mM + fn.P_mM;
    J[0][2] = 0.5 * (fp.P_mM - fn.P_mM);
    J[1][0] = J[0][1];
    J[1][1] = (fp.P_mm + fn.P_mm) + (inv_cw2 + 2.0 * Lv * R * R);
    J[1][2] = 0.5 * (fp.P_mm - fn.P_mm) + 4.0 * Lv * W * R;
    J[2][0] = J[0][2];
    J[2][1] = J[1][2];
    J[2][2] = 0.25 * (fp.P_mm + fn.P_mm) + (inv_cr2 + 2.0 * Lv * W * W);

    double G[3][3] = {
        {-(fp.P_TM + fn.P_TM), -(fp.P_Tm + fn.P_Tm), -0.5 * (fp.P_Tm - fn.P_Tm)},
        {-(fp.P_mM + fn.P_mM), -(fp.P_mm + fn.P_mm), -0.5 * (fp.P_mm - fn.P_mm)},
        {-fp.P_mM,             -fp.P_mm,             -0.5 * fp.P_mm},
    };
    double Hn[3][3] = {
        {fp.P_TT + fn.P_TT + pi.P_TT, fp.P_Tm + fn.P_Tm, fp.P_Tm},
        {fp.P_Tm + fn.P_Tm,           fp.P_mm + fn.P_mm, fp.P_mm},
        {fp.P_Tm,                     fp.P_mm,           fp.P_mm},
    };

    double aug[3][6];
    for (int r = 0; r < 3; ++r) {
        for (int k = 0; k < 3; ++k) aug[r][k] = J[r][k];
        for (int k = 0; k < 3; ++k) aug[r][3 + k] = G[k][r];
    }
    for (int k = 0; k < 3; ++k) {
        int piv = k;
        for (int r = k + 1; r < 3; ++r)
            if (std::fabs(aug[r][k]) > std::fabs(aug[piv][k])) piv = r;
        if (piv != k)
            for (int j = k; j < 6; ++j) std::swap(aug[k][j], aug[piv][j]);
        if (std::fabs(aug[k][k]) < 1e-30) return false;
        for (int r = 0; r < 3; ++r) {
            if (r == k) continue;
            double f = aug[r][k] / aug[k][k];
            for (int j = k; j < 6; ++j) aug[r][j] -= f * aug[k][j];
        }
    }
    double X[3][3];
    for (int r = 0; r < 3; ++r)
        for (int k = 0; k < 3; ++k) X[r][k] = aug[r][3 + k] / aug[r][r];

    double U_sig = 0.5 * S * S * inv_cs2 + (b / 3.0) * M_NUC * S * S * S + 0.25 * c * S * S * S * S;
    double U_vec = 0.5 * W * W * inv_cw2 + 0.5 * R * R * inv_cr2 + Lv * W * W * R * R;
    out.P = (fp.P + fn.P + pi.P - U_sig + U_vec) / HBARC3;
    out.s = (fp.s + fn.s + pi.s) / HBARC3;
    out.nB = (fp.n + fn.n) / HBARC3;
    out.nQ = fp.n / HBARC3;
    out.M_eff = Mstar;
    for (int a = 0; a < 3; ++a)
        for (int bb = 0; bb < 3; ++bb) {
            double corr = 0.0;
            for (int k = 0; k < 3; ++k) corr += G[a][k] * X[k][bb];
            out.h[a][bb] = (Hn[a][bb] - corr) / HBARC3;
        }
    for (int a = 0; a < 3; ++a)
        for (int bb = a + 1; bb < 3; ++bb) {
            double avg = 0.5 * (out.h[a][bb] + out.h[bb][a]);
            out.h[a][bb] = out.h[bb][a] = avg;
        }
    return true;
}

PhaseOut eval_hadronic(double T, double muB, double muQ, const RMFParams& prm) {
    PhaseOut best, cand;
    bool have = false;
    // Try vacuum branch AND nuclear-liquid branch; choose global Gibbs maximum P_H!
    if (solve_rmf_branch(T, muB, muQ, prm, 0.0, 0.0, 0.0, cand)) {
        best = cand; have = true;
    }
    if (muB > 860.0) {
        double s_g = std::min(620.0, 260.0 + 0.35 * (muB - 900.0));
        double w_g = std::max(50.0, 0.45 * (muB - 860.0));
        double r_g = std::clamp(0.15 * muQ, -80.0, 80.0);
        if (solve_rmf_branch(T, muB, muQ, prm, s_g, w_g, r_g, cand)) {
            if (!have || cand.P > best.P) { best = cand; have = true; }
        }
    }
    return best;
}

// ---------------------------------------------------------------------------
// 2. Quark branch: 3-flavor (u,d,s) vector-repulsive + self-consistent BCS 2SC
// ---------------------------------------------------------------------------
struct QuarkParams {
    double B_fourth = 156.0;    // MeV (bag constant B = 156^4 / hbarc^3 ~ 77.1 MeV/fm^3; genuine crossover in 3-6 n0!)
    double G_V = 6.5e-6;        // MeV^-2 (repulsive vector coupling -> M_max >= 2.1 M_sun, causal)
    double H_D = 3.8e-6;        // MeV^-2 (2SC diquark coupling -> active pairing in NS core!)
    double Lambda_D = 620.0;    // MeV (pairing shell cutoff)
    double m_u = M_U;
    double m_d = M_U;
    double m_s = M_S;
    bool enable_2sc = true;
    bool enable_gluons = true;
};

struct PairOut {
    double P = 0.0, s = 0.0, nbar = 0.0, nd = 0.0;
    double P_TT = 0.0, P_Tb = 0.0, P_Td = 0.0, P_bb = 0.0, P_bd = 0.0, P_dd = 0.0;
    double P_D = 0.0, P_DD = 0.0, P_TD = 0.0, P_bD = 0.0, P_dD = 0.0;
};

PairOut bcs_2sc_delta(double T, double mubar, double dmu, double Delta, const QuarkParams& qp) {
    PairOut out;
    if (!qp.enable_2sc || qp.H_D <= 0.0 || Delta <= 1e-8) return out;
    double T_eff = std::max(T, 0.25);
    double invT = 1.0 / T_eff;
    double D2 = Delta * Delta;
    double pref = 2.0 / (PI * PI);
    double mq2 = qp.m_u * qp.m_u;
    double pF = (mubar > qp.m_u) ? std::sqrt(std::max(0.0, mubar * mubar - mq2)) : 0.0;
    double span = std::max(50.0, 8.0 * std::sqrt(D2 + T_eff * T_eff));
    double dt = 10.0 * T_eff;
    std::vector<double> edges = {0.0, qp.Lambda_D};
    auto add_edge = [&](double v) {
        if (v > 0.5 && v < qp.Lambda_D - 0.5) edges.push_back(v);
    };
    add_edge(pF - span); add_edge(pF - dt); add_edge(pF); add_edge(pF + dt); add_edge(pF + span);
    // Also split at shifted mismatch Fermi momenta sqrt((mubar +/- dmu)^2 - m^2) if dmu != 0!
    if (std::fabs(dmu) > 0.5) {
        for (int s = -1; s <= 1; s += 2) {
            double ms = mubar + s * dmu;
            if (ms > qp.m_u) {
                double pf_s = std::sqrt(ms * ms - mq2);
                add_edge(pf_s - dt); add_edge(pf_s); add_edge(pf_s + dt);
            }
        }
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end(), [](double a, double b){ return b - a < 0.2; }), edges.end());
    int ne = static_cast<int>(edges.size());
    const auto& gl = gl24();

    for (int seg = 0; seg < ne - 1; ++seg) {
        double a = edges[seg], b = edges[seg + 1];
        if (b <= a) continue;
        double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        for (int i = 0; i < gl.n; ++i) {
            double p = mid + half * gl.x[i];
            double w = half * gl.w[i] * p * p;
            double Ep = std::sqrt(p * p + mq2);
            for (int eta = -1; eta <= 1; eta += 2) {
                double xi = Ep - eta * mubar;
                double dxi_db = -double(eta);
                double E0 = std::fabs(xi);
                double ED = std::sqrt(xi * xi + D2);
                double invED = 1.0 / ED;
                double sgn_xi = (xi >= 0.0) ? 1.0 : -1.0;

                out.P += w * (ED - E0);
                out.nbar += w * (xi * invED - sgn_xi) * dxi_db;
                out.P_D += w * (Delta * invED);
                out.P_DD += w * (xi * xi * invED * invED * invED);
                out.P_bD += w * (-Delta * xi * invED * invED * invED * dxi_db);
                out.P_bb += w * (D2 * invED * invED * invED);

                for (int sig = -1; sig <= 1; sig += 2) {
                    double xd = (ED + sig * dmu) * invT;
                    double x0 = (E0 + sig * dmu) * invT;
                    double f1 = fd(xd), g1 = dfd_neg(xd), l1 = log1p_exp(-xd);
                    double f0 = fd(x0), g0 = dfd_neg(x0), l0 = log1p_exp(-x0);
                    double dED_db = xi * invED * dxi_db;
                    double dE0_db = sgn_xi * dxi_db;
                    double dED_dD = Delta * invED;
                    double d2ED_dD2 = xi * xi * invED * invED * invED;
                    double d2ED_dbdD = -Delta * xi * invED * invED * invED * dxi_db;

                    out.P += w * T_eff * (l1 - l0);
                    out.s += w * ((l1 + xd * f1) - (l0 + x0 * f0));
                    out.nbar += w * (-f1 * dED_db + f0 * dE0_db);
                    out.nd += w * (-sig * (f1 - f0));
                    out.P_TT += w * invT * (xd * xd * g1 - x0 * x0 * g0);
                    out.P_Tb += w * invT * (-xd * g1 * dED_db + x0 * g0 * dE0_db);
                    out.P_Td += w * invT * (-sig * (xd * g1 - x0 * g0));
                    out.P_bb += w * (invT * (g1 * dED_db * dED_db - g0 * dE0_db * dE0_db)
                                     - f1 * D2 * invED * invED * invED);
                    out.P_bd += w * (sig * invT * (g1 * dED_db - g0 * dE0_db));
                    out.P_dd += w * invT * (g1 - g0);
                    out.P_D += w * (-f1 * dED_dD);
                    out.P_DD += w * (invT * g1 * dED_dD * dED_dD - f1 * d2ED_dD2);
                    out.P_TD += w * (-invT * xd * g1 * dED_dD);
                    out.P_bD += w * (invT * g1 * dED_db * dED_dD - f1 * d2ED_dbdD);
                    out.P_dD += w * (sig * invT * g1 * dED_dD);
                }
            }
        }
    }
    double cond = D2 / (4.0 * qp.H_D);
    out.P = pref * out.P - cond;
    out.s *= pref; out.nbar *= pref; out.nd *= pref;
    out.P_TT *= pref; out.P_Tb *= pref; out.P_Td *= pref;
    out.P_bb *= pref; out.P_bd *= pref; out.P_dd *= pref;
    out.P_D = pref * out.P_D - Delta / (2.0 * qp.H_D);
    out.P_DD = pref * out.P_DD - 1.0 / (2.0 * qp.H_D);
    out.P_TD *= pref; out.P_bD *= pref; out.P_dD *= pref;
    return out;
}

// Fast gap-equation derivative (P_D, P_DD) only for 100x faster self-consistent BCS solving
std::pair<double, double> bcs_2sc_PD_PDD(double T, double mubar, double dmu, double Delta, const QuarkParams& qp) {
    double T_eff = std::max(T, 0.25);
    double invT = 1.0 / T_eff;
    double D2 = Delta * Delta;
    double pref = 2.0 / (PI * PI);
    double mq2 = qp.m_u * qp.m_u;
    double pF = (mubar > qp.m_u) ? std::sqrt(std::max(0.0, mubar * mubar - mq2)) : 0.0;
    double span = std::max(50.0, 8.0 * std::sqrt(D2 + T_eff * T_eff));
    double dt = 10.0 * T_eff;
    std::vector<double> edges = {0.0, qp.Lambda_D};
    auto add_edge = [&](double v) {
        if (v > 0.5 && v < qp.Lambda_D - 0.5) edges.push_back(v);
    };
    add_edge(pF - span); add_edge(pF - dt); add_edge(pF); add_edge(pF + dt); add_edge(pF + span);
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end(), [](double a, double b){ return b - a < 0.2; }), edges.end());
    int ne = static_cast<int>(edges.size());
    const auto& gl = gl24();
    double sum_D = 0.0, sum_DD = 0.0;
    for (int seg = 0; seg < ne - 1; ++seg) {
        double a = edges[seg], b = edges[seg + 1];
        if (b <= a) continue;
        double mid = 0.5 * (a + b), half = 0.5 * (b - a);
        for (int i = 0; i < gl.n; ++i) {
            double p = mid + half * gl.x[i];
            double w = half * gl.w[i] * p * p;
            double Ep = std::sqrt(p * p + mq2);
            for (int eta = -1; eta <= 1; eta += 2) {
                double xi = Ep - eta * mubar;
                double ED = std::sqrt(xi * xi + D2);
                double invED = 1.0 / ED;
                double xp = (ED + dmu) * invT, xm = (ED - dmu) * invT;
                double fp = fd(xp), fm = fd(xm);
                double gp = dfd_neg(xp), gm = dfd_neg(xm);
                double dED = Delta * invED;
                double d2ED = xi * xi * invED * invED * invED;
                sum_D += w * dED * (1.0 - fp - fm);
                sum_DD += w * (d2ED * (1.0 - fp - fm) + invT * (gp + gm) * dED * dED);
            }
        }
    }
    return {pref * sum_D - Delta / (2.0 * qp.H_D), pref * sum_DD - 1.0 / (2.0 * qp.H_D)};
}

double solve_2sc_gap(double T, double mubar, double dmu, const QuarkParams& qp, double D_guess = -1.0) {
    if (!qp.enable_2sc || qp.H_D <= 0.0 || mubar < 80.0 || T > 110.0) return 0.0;
    // Try fast Newton polish from warm-start guess first (2-4 evals!)
    if (D_guess > 2.0) {
        double D = D_guess;
        bool ok = false;
        for (int it = 0; it < 8; ++it) {
            auto [g, dg] = bcs_2sc_PD_PDD(T, mubar, dmu, D, qp);
            if (dg >= -1e-6) break;
            double step = std::clamp(-g / dg, -30.0, 30.0);
            D += step;
            if (D <= 0.5) break;
            if (std::fabs(step) < 1e-6) { ok = true; break; }
        }
        if (ok && D > 0.5 && bcs_2sc_delta(T, mubar, dmu, D, qp).P > 0.0) return D;
    }
    // Fallback coarse scan using fast P_D only + Newton/bisection
    double step = 16.0, Dmax = 224.0;
    double prev_dP = bcs_2sc_PD_PDD(T, mubar, dmu, 1.0, qp).first;
    double prev_D = 1.0, b_lo = -1.0, b_hi = -1.0;
    for (int k = 1; k <= int(Dmax / step); ++k) {
        double D = k * step;
        double dP = bcs_2sc_PD_PDD(T, mubar, dmu, D, qp).first;
        if (prev_dP > 0.0 && dP <= 0.0) { b_lo = prev_D; b_hi = D; }
        prev_dP = dP; prev_D = D;
    }
    if (b_lo < 0.0) return 0.0;
    double lo = b_lo, hi = b_hi;
    for (int it = 0; it < 28; ++it) {
        double mid = 0.5 * (lo + hi);
        double fm = bcs_2sc_PD_PDD(T, mubar, dmu, mid, qp).first;
        if (fm > 0.0) lo = mid; else hi = mid;
        if (hi - lo < 1e-6) break;
    }
    double Dstar = 0.5 * (lo + hi);
    return (bcs_2sc_delta(T, mubar, dmu, Dstar, qp).P > 0.0) ? Dstar : 0.0;
}

PhaseOut eval_quark(double T, double muB, double muQ, const QuarkParams& qp) {
    double Wq = std::max(0.0, 0.12 * (muB / 3.0 - 200.0));
    double G_V = qp.G_V;
    double inv_GV = (G_V > 0.0) ? (1.0 / G_V) : 0.0;
    double Delta = -1.0;
    FGOut fu, fdq, fs;
    PairOut po;
    for (int outer = 0; outer < 10; ++outer) {
        double mu_u = muB / 3.0 + 2.0 * muQ / 3.0 - Wq;
        double mu_d = muB / 3.0 - muQ / 3.0 - Wq;
        double mubar = 0.5 * (mu_u + mu_d), dmu = 0.5 * (mu_u - mu_d);
        double D_new = solve_2sc_gap(T, mubar, dmu, qp, Delta);
        double W_prev = Wq;
        for (int it = 0; it < 12; ++it) {
            mu_u = muB / 3.0 + 2.0 * muQ / 3.0 - Wq;
            mu_d = muB / 3.0 - muQ / 3.0 - Wq;
            double mu_s = muB / 3.0 - muQ / 3.0 - Wq;
            mubar = 0.5 * (mu_u + mu_d); dmu = 0.5 * (mu_u - mu_d);
            fu = fermi_gas(T, mu_u, qp.m_u, 6.0);
            fdq = fermi_gas(T, mu_d, qp.m_d, 6.0);
            fs = fermi_gas(T, mu_s, qp.m_s, 6.0);
            po = (D_new > 1e-8) ? bcs_2sc_delta(T, mubar, dmu, D_new, qp) : PairOut{};
            if (G_V <= 0.0) { Wq = 0.0; break; }
            double nq = fu.n + fdq.n + fs.n + po.nbar;
            double g = -nq + Wq * inv_GV;
            double dg = (fu.P_mm + fdq.P_mm + fs.P_mm + po.P_bb) + inv_GV;
            double step = -g / dg;
            if (Wq + step < 0.0) step = -0.9 * Wq;
            Wq += step;
            if (std::fabs(step) < 1e-8) break;
        }
        double dd = std::fabs(D_new - std::max(0.0, Delta)), dw = std::fabs(Wq - W_prev);
        Delta = D_new;
        if (outer > 0 && dd < 1e-7 && dw < 1e-8) break;
    }
    if (Delta < 0.0) Delta = 0.0;

    double mu_u = muB / 3.0 + 2.0 * muQ / 3.0 - Wq;
    double mu_d = muB / 3.0 - muQ / 3.0 - Wq;
    double mu_s = muB / 3.0 - muQ / 3.0 - Wq;
    double mubar = 0.5 * (mu_u + mu_d), dmu = 0.5 * (mu_u - mu_d);
    fu = fermi_gas(T, mu_u, qp.m_u, 6.0);
    fdq = fermi_gas(T, mu_d, qp.m_d, 6.0);
    fs = fermi_gas(T, mu_s, qp.m_s, 6.0);
    po = (Delta > 1e-8) ? bcs_2sc_delta(T, mubar, dmu, Delta, qp) : PairOut{};

    double Pg = 0.0, sg = 0.0, Pg_TT = 0.0;
    if (qp.enable_gluons && T > 1.0) {
        double T0g = 210.0;
        double th = std::tanh((T - T0g) / 35.0);
        double phi = 0.5 * (1.0 + th);
        double dphi = 0.5 / 35.0 * (1.0 - th * th);
        double d2phi = -th / 35.0 * dphi;
        double c_g = (16.0 * PI * PI) / 90.0;
        double T2 = T * T, T3 = T2 * T, T4 = T3 * T;
        Pg = c_g * T4 * phi;
        sg = c_g * (4.0 * T3 * phi + T4 * dphi);
        Pg_TT = c_g * (12.0 * T2 * phi + 8.0 * T3 * dphi + T4 * d2phi);
    }

    double B4 = std::pow(qp.B_fourth, 4);
    double P_vec = (G_V > 0.0) ? 0.5 * Wq * Wq * inv_GV : 0.0;
    PhaseOut out;
    out.P = (fu.P + fdq.P + fs.P + po.P + P_vec - B4 + Pg) / HBARC3;
    out.s = (fu.s + fdq.s + fs.s + po.s + sg) / HBARC3;
    double nq = fu.n + fdq.n + fs.n + po.nbar;
    out.nB = nq / (3.0 * HBARC3);
    out.nQ = ((2.0 / 3.0) * fu.n - (1.0 / 3.0) * fdq.n - (1.0 / 3.0) * fs.n + (1.0 / 6.0) * po.nbar + 0.5 * po.nd) / HBARC3;
    out.Delta = Delta;
    out.M_eff = qp.m_u;

    double Hn[3][3] = {{0}};
    Hn[0][0] = fu.P_TT + fdq.P_TT + fs.P_TT + po.P_TT + Pg_TT;
    Hn[0][1] = (fu.P_Tm + fdq.P_Tm + fs.P_Tm + po.P_Tb) / 3.0;
    Hn[0][2] = (2.0 * fu.P_Tm - fdq.P_Tm - fs.P_Tm) / 3.0 + po.P_Tb / 6.0 + 0.5 * po.P_Td;
    Hn[1][1] = (fu.P_mm + fdq.P_mm + fs.P_mm + po.P_bb) / 9.0;
    Hn[1][2] = (2.0 * fu.P_mm - fdq.P_mm - fs.P_mm) / 9.0 + po.P_bb / 18.0 + po.P_bd / 6.0;
    Hn[2][2] = (4.0 * fu.P_mm + fdq.P_mm + fs.P_mm) / 9.0 + po.P_bb / 36.0 + po.P_bd / 6.0 + 0.25 * po.P_dd;
    Hn[1][0] = Hn[0][1]; Hn[2][0] = Hn[0][2]; Hn[2][1] = Hn[1][2];

    bool useW = (G_V > 0.0);
    bool useD = (qp.enable_2sc && Delta > 1e-8 && po.P_DD < -1e-12);
    double Hc[3][3];
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) Hc[a][b] = Hn[a][b];
    if (useW || useD) {
        double JWW = (fu.P_mm + fdq.P_mm + fs.P_mm + po.P_bb) + inv_GV;
        double JDD = po.P_DD;
        double JWD = -po.P_bD;
        double GW[3] = {
            -(fu.P_Tm + fdq.P_Tm + fs.P_Tm + po.P_Tb),
            -(fu.P_mm + fdq.P_mm + fs.P_mm + po.P_bb) / 3.0,
            -(2.0 * fu.P_mm - fdq.P_mm - fs.P_mm) / 3.0 - po.P_bb / 6.0 - 0.5 * po.P_bd,
        };
        double GD[3] = {po.P_TD, po.P_bD / 3.0, po.P_bD / 6.0 + 0.5 * po.P_dD};
        if (useW && !useD) {
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) Hc[a][b] -= GW[a] * GW[b] / JWW;
        } else if (!useW && useD) {
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) Hc[a][b] -= GD[a] * GD[b] / JDD;
        } else {
            double det = JWW * JDD - JWD * JWD;
            if (std::fabs(det) > 1e-24) {
                double i00 = JDD / det, i01 = -JWD / det, i11 = JWW / det;
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b)
                        Hc[a][b] -= i00 * GW[a] * GW[b] + i01 * (GW[a] * GD[b] + GD[a] * GW[b]) + i11 * GD[a] * GD[b];
            }
        }
    }
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) out.h[a][b] = Hc[a][b] / HBARC3;
    return out;
}

struct LeptonOut {
    double P = 0.0, s = 0.0, n = 0.0;
    double P_TT = 0.0, P_Tm = 0.0, P_mm = 0.0;
};
LeptonOut eval_lepton(double T, double mu, double m, double g_deg) {
    FGOut f = fermi_gas(T, mu, m, g_deg);
    return {f.P / HBARC3, f.s / HBARC3, f.n / HBARC3, f.P_TT / HBARC3, f.P_Tm / HBARC3, f.P_mm / HBARC3};
}

struct EOSParams {
    RMFParams rmf;
    QuarkParams qp;
    double gamma = 0.22; // (MeV/fm^3)^-1; > 0 => provably convex & suppresses crust pressure leak!
};

struct CrossOut {
    double P = 0.0, s = 0.0, nB = 0.0, nQ = 0.0;
    double wQ = 0.0, Delta = 0.0, M_eff = 0.0;
    double h[3][3] = {{0}};
};

CrossOut eval_crossover(double T, double muB, double muQ, const EOSParams& ep) {
    PhaseOut H = eval_hadronic(T, muB, muQ, ep.rmf);
    PhaseOut Q = eval_quark(T, muB, muQ, ep.qp);
    double g = ep.gamma;
    double dP = g * (Q.P - H.P);
    double P_tot, wQ;
    if (dP > 0.0) {
        double em = std::exp(-dP);
        P_tot = Q.P + std::log1p(em) / g;
        wQ = 1.0 / (1.0 + em);
    } else {
        double epv = std::exp(dP);
        P_tot = H.P + std::log1p(epv) / g;
        wQ = epv / (1.0 + epv);
    }
    double wH = 1.0 - wQ;
    CrossOut out;
    out.P = P_tot;
    out.s = wH * H.s + wQ * Q.s;
    out.nB = wH * H.nB + wQ * Q.nB;
    out.nQ = wH * H.nQ + wQ * Q.nQ;
    out.wQ = wQ; out.Delta = Q.Delta; out.M_eff = H.M_eff;
    double d[3] = {Q.s - H.s, Q.nB - H.nB, Q.nQ - H.nQ};
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
            out.h[a][b] = wH * H.h[a][b] + wQ * Q.h[a][b] + g * wH * wQ * d[a] * d[b];
    return out;
}

struct FullState {
    double T = 0, nB = 0, Ye = 0, muB = 0, muQ = 0, mu_e = 0, mu_nu = 0;
    double P = 0, eps = 0, s = 0, wQ = 0, Delta = 0, M_eff = 0;
    double CV = 0, chiBB = 0, detH2 = 0, cs2 = 0, dPdT_nB = 0;
};

double solve_mue(double T, double target_ne, double m = MASS_E, double g_deg = 2.0) {
    if (target_ne <= 1e-18) return 0.0;
    double pF = HBARC * std::pow(3.0 * PI * PI * target_ne / (g_deg / 2.0), 1.0 / 3.0);
    double mu = std::sqrt(pF * pF + m * m);
    for (int it = 0; it < 25; ++it) {
        LeptonOut e = eval_lepton(T, mu, m, g_deg);
        double f = e.n - target_ne;
        if (std::fabs(f) < 1e-13 * std::max(1e-6, target_ne)) break;
        mu -= f / std::max(1e-20, e.P_mm);
    }
    return mu;
}

void compute_fixed_Ye_thermo(double T, double muB, double muQ, double mu_e, double Ye,
                             const CrossOut& co, const LeptonOut& el, FullState& st) {
    double aQ = co.h[2][2] - Ye * co.h[1][2];
    double dmuQ_dT = (std::fabs(aQ) > 1e-25) ? -(co.h[0][2] - Ye * co.h[0][1]) / aQ : 0.0;
    double dmuQ_dB = (std::fabs(aQ) > 1e-25) ? -(co.h[1][2] - Ye * co.h[1][1]) / aQ : 0.0;
    double dnB_dT = co.h[0][1] + co.h[1][2] * dmuQ_dT;
    double dnB_dB = co.h[1][1] + co.h[1][2] * dmuQ_dB;
    double inv_em = 1.0 / std::max(1e-25, el.P_mm);
    double dmue_dT = (Ye * dnB_dT - el.P_Tm) * inv_em;
    double dmue_dB = (Ye * dnB_dB) * inv_em;

    double dmuB_nB = -dnB_dT / std::max(1e-25, dnB_dB);
    double dmuQ_nB = dmuQ_dT + dmuQ_dB * dmuB_nB;
    double dmue_nB = dmue_dT + dmue_dB * dmuB_nB;
    double ds_dT_nB = (co.h[0][0] + co.h[0][1] * dmuB_nB + co.h[0][2] * dmuQ_nB)
                    + (el.P_TT + el.P_Tm * dmue_nB);
    double dP_dT_nB = (co.s + el.s) + co.nB * dmuB_nB + co.nQ * dmuQ_nB + el.n * dmue_nB;

    double ds_dB_T = (co.h[0][1] + co.h[0][2] * dmuQ_dB) + el.P_Tm * dmue_dB;
    double ds_dT_B = (co.h[0][0] + co.h[0][2] * dmuQ_dT) + (el.P_TT + el.P_Tm * dmue_dT);
    double coeff_T = co.nB * ds_dT_B - (co.s + el.s) * dnB_dT;
    double coeff_B = co.nB * ds_dB_T - (co.s + el.s) * dnB_dB;
    double dmuB_ad = -coeff_T / (std::fabs(coeff_B) > 1e-25 ? coeff_B : 1e-25);
    double dmuQ_ad = dmuQ_dT + dmuQ_dB * dmuB_ad;
    double dmue_ad = dmue_dT + dmue_dB * dmuB_ad;
    double dP_ad = (co.s + el.s) + co.nB * dmuB_ad + co.nQ * dmuQ_ad + el.n * dmue_ad;
    double ds_ad = (co.h[0][0] + co.h[0][1] * dmuB_ad + co.h[0][2] * dmuQ_ad)
                 + (el.P_TT + el.P_Tm * dmue_ad);
    double dnB_ad = co.h[0][1] + co.h[1][1] * dmuB_ad + co.h[1][2] * dmuQ_ad;
    double mu_eff = muB + Ye * (muQ + mu_e);
    double deps_ad = T * ds_ad + mu_eff * dnB_ad;

    st.T = T; st.nB = co.nB; st.Ye = Ye; st.muB = muB; st.muQ = muQ; st.mu_e = mu_e; st.mu_nu = 0.0;
    st.P = co.P + el.P; st.s = co.s + el.s;
    st.eps = T * st.s + mu_eff * co.nB - st.P;
    st.wQ = co.wQ; st.Delta = co.Delta; st.M_eff = co.M_eff;
    st.CV = T * ds_dT_nB; st.chiBB = co.h[1][1];
    st.detH2 = co.h[0][0] * co.h[1][1] - co.h[0][1] * co.h[0][1];
    st.dPdT_nB = dP_dT_nB;
    st.cs2 = (std::fabs(deps_ad) > 1e-24) ? (dP_ad / deps_ad) : 0.0;
}

FullState solve_nB_T_Ye(double nB_target, double T, double Ye, const EOSParams& ep) {
    // Bracket smartly on log-density slope
    double muB = 940.0 + 130.0 * (nB_target / N0_SAT - 0.5);
    double muQ = -120.0 * (0.5 - Ye);
    double nQ_target = Ye * nB_target;
    for (int it = 0; it < 45; ++it) {
        CrossOut co = eval_crossover(T, muB, muQ, ep);
        double f0 = co.nB - nB_target, f1 = co.nQ - nQ_target;
        if (std::max(std::fabs(f0), std::fabs(f1)) / std::max(1e-6, nB_target) < 1e-10) break;
        double j00 = co.h[1][1], j01 = co.h[1][2], j11 = co.h[2][2];
        double det = j00 * j11 - j01 * j01;
        if (det <= 1e-24) { muB += 20.0; continue; }
        double dB = -(j11 * f0 - j01 * f1) / det;
        double dQ = -(-j01 * f0 + j00 * f1) / det;
        double ms = std::max(std::fabs(dB), std::fabs(dQ));
        double alpha = (ms > 120.0) ? (120.0 / ms) : 1.0;
        double res0 = f0 * f0 + f1 * f1;
        for (int ls = 0; ls < 8; ++ls) {
            CrossOut ct = eval_crossover(T, muB + alpha * dB, muQ + alpha * dQ, ep);
            double tf0 = ct.nB - nB_target, tf1 = ct.nQ - nQ_target;
            if (tf0 * tf0 + tf1 * tf1 < res0) break;
            alpha *= 0.5;
        }
        muB += alpha * dB; muQ += alpha * dQ;
    }
    CrossOut co = eval_crossover(T, muB, muQ, ep);
    double mu_e = solve_mue(T, nQ_target, MASS_E, 2.0);
    LeptonOut el = eval_lepton(T, mu_e, MASS_E, 2.0);
    FullState st;
    compute_fixed_Ye_thermo(T, muB, muQ, mu_e, Ye, co, el, st);
    return st;
}

FullState solve_beta_eq(double nB_target, double T, double YL_trapped, bool trapped, const EOSParams& ep,
                        double muB_init = -1.0, double muQ_init = -100.0, double munu_init = 80.0) {
    double muB = (muB_init > 0.0) ? muB_init : (950.0 + 140.0 * (nB_target / N0_SAT - 0.5));
    double muQ = muQ_init;
    double mu_nu = trapped ? munu_init : 0.0;
    for (int it = 0; it < 45; ++it) {
        double mu_e = -muQ + mu_nu;
        CrossOut co = eval_crossover(T, muB, muQ, ep);
        LeptonOut el = eval_lepton(T, mu_e, MASS_E, 2.0);
        LeptonOut ml = eval_lepton(T, mu_e, MASS_MU, 2.0);
        LeptonOut nu = trapped ? eval_lepton(T, mu_nu, 0.0, 1.0) : LeptonOut{};
        double n_lep = el.n + ml.n;
        double f0 = co.nB - nB_target;
        double f1 = co.nQ - n_lep;
        double f2 = trapped ? (n_lep + nu.n - YL_trapped * nB_target) : 0.0;
        double res0 = f0 * f0 + f1 * f1 + f2 * f2;
        if (std::max({std::fabs(f0), std::fabs(f1), std::fabs(f2)}) / std::max(1e-6, nB_target) < 1e-10) break;
        double dB = 0, dQ = 0, dnu = 0;
        if (!trapped) {
            double j00 = co.h[1][1], j01 = co.h[1][2], j11 = co.h[2][2] + el.P_mm + ml.P_mm;
            double det = j00 * j11 - j01 * j01;
            if (det <= 1e-24) { muB += 20.0; continue; }
            dB = -(j11 * f0 - j01 * f1) / det;
            dQ = -(-j01 * f0 + j00 * f1) / det;
        } else {
            double chL = el.P_mm + ml.P_mm;
            double J[3][4] = {
                {co.h[1][1], co.h[1][2], 0.0, -f0},
                {co.h[1][2], co.h[2][2] + chL, -chL, -f1},
                {0.0, -chL, chL + nu.P_mm, -f2},
            };
            for (int k = 0; k < 3; ++k) {
                int piv = k;
                for (int r = k + 1; r < 3; ++r)
                    if (std::fabs(J[r][k]) > std::fabs(J[piv][k])) piv = r;
                if (piv != k)
                    for (int j = k; j < 4; ++j) std::swap(J[k][j], J[piv][j]);
                if (std::fabs(J[k][k]) < 1e-24) { muB += 20.0; goto next_it; }
                for (int r = k + 1; r < 3; ++r) {
                    double fc = J[r][k] / J[k][k];
                    for (int j = k; j < 4; ++j) J[r][j] -= fc * J[k][j];
                }
            }
            double d[3] = {0, 0, 0};
            for (int k = 2; k >= 0; --k) {
                double sum = J[k][3];
                for (int j = k + 1; j < 3; ++j) sum -= J[k][j] * d[j];
                d[k] = sum / J[k][k];
            }
            dB = d[0]; dQ = d[1]; dnu = d[2];
        }
        {
            double ms = std::max({std::fabs(dB), std::fabs(dQ), std::fabs(dnu)});
            double alpha = (ms > 120.0) ? (120.0 / ms) : 1.0;
            for (int ls = 0; ls < 8; ++ls) {
                double tB = muB + alpha * dB, tQ = muQ + alpha * dQ, tnu = mu_nu + alpha * dnu;
                double tme = -tQ + tnu;
                CrossOut ct = eval_crossover(T, tB, tQ, ep);
                LeptonOut et = eval_lepton(T, tme, MASS_E, 2.0);
                LeptonOut mt = eval_lepton(T, tme, MASS_MU, 2.0);
                LeptonOut nt = trapped ? eval_lepton(T, tnu, 0.0, 1.0) : LeptonOut{};
                double nl = et.n + mt.n;
                double g0 = ct.nB - nB_target, g1 = ct.nQ - nl;
                double g2 = trapped ? (nl + nt.n - YL_trapped * nB_target) : 0.0;
                if (g0 * g0 + g1 * g1 + g2 * g2 < res0) break;
                alpha *= 0.5;
            }
            muB += alpha * dB; muQ += alpha * dQ; mu_nu += alpha * dnu;
        }
    next_it:;
    }
    double mu_e = -muQ + mu_nu;
    CrossOut co = eval_crossover(T, muB, muQ, ep);
    LeptonOut el = eval_lepton(T, mu_e, MASS_E, 2.0);
    LeptonOut ml = eval_lepton(T, mu_e, MASS_MU, 2.0);
    LeptonOut nu = trapped ? eval_lepton(T, mu_nu, 0.0, 1.0) : LeptonOut{};
    FullState st;
    st.T = T; st.nB = co.nB; st.Ye = (el.n + ml.n) / std::max(1e-18, co.nB);
    st.muB = muB; st.muQ = muQ; st.mu_e = mu_e; st.mu_nu = mu_nu;
    st.P = co.P + el.P + ml.P + nu.P;
    st.s = co.s + el.s + ml.s + nu.s;
    st.eps = T * st.s + muB * co.nB + mu_nu * (el.n + ml.n + nu.n) - st.P;
    st.wQ = co.wQ; st.Delta = co.Delta; st.M_eff = co.M_eff;
    return st;
}

FullState solve_beta_eq_isentropic(double nB_target, double s_per_b_target, double YL_trapped,
                                   bool trapped, const EOSParams& ep) {
    if (s_per_b_target <= 0.02) return solve_beta_eq(nB_target, 0.5, YL_trapped, trapped, ep);
    double lo = 0.5, hi = 130.0;
    for (int it = 0; it < 26; ++it) {
        double mid = 0.5 * (lo + hi);
        FullState st = solve_beta_eq(nB_target, mid, YL_trapped, trapped, ep);
        double sb = st.s / std::max(1e-18, st.nB);
        if (sb < s_per_b_target) lo = mid; else hi = mid;
        if (hi - lo < 1e-3) break;
    }
    return solve_beta_eq(nB_target, 0.5 * (lo + hi), YL_trapped, trapped, ep);
}

struct EOSSample { double nB, P, eps, T, wQ, Delta; };

double interp_eps_of_P(const std::vector<EOSSample>& tab, double P) {
    if (P <= tab.front().P)
        return tab.front().eps * std::pow(std::max(1e-14, P) / std::max(1e-14, tab.front().P), 0.6);
    if (P >= tab.back().P) return tab.back().eps * (P / tab.back().P);
    auto it = std::upper_bound(tab.begin(), tab.end(), P,
                               [](double v, const EOSSample& s) { return v < s.P; });
    size_t i = static_cast<size_t>(it - tab.begin()) - 1;
    double lP = std::log(std::max(1e-14, P));
    double lP0 = std::log(std::max(1e-14, tab[i].P)), lP1 = std::log(std::max(1e-14, tab[i + 1].P));
    double t = (lP - lP0) / std::max(1e-30, lP1 - lP0);
    double le0 = std::log(std::max(1e-12, tab[i].eps));
    double le1 = std::log(std::max(1e-12, tab[i + 1].eps));
    return std::exp(le0 + t * (le1 - le0));
}

struct TOVStar { double Pc = 0, M = 0, R = 0, nBc = 0, Tc = 0, wQc = 0; };

TOVStar solve_tov(const std::vector<EOSSample>& tab, double Pc, double nBc, double Tc, double wQc) {
    double P_surf = std::max(1e-7, tab.front().P * 1e-2);
    double r = 1e-3;
    double p_geo = Pc * MEVFM3_TO_KM2;
    double e_geo = interp_eps_of_P(tab, Pc) * MEVFM3_TO_KM2;
    double m_km = (4.0 * PI / 3.0) * e_geo * r * r * r;
    double dr = 0.01;
    auto rhs = [&](double rr, double mm, double pp) -> std::pair<double, double> {
        if (pp <= 0.0) return {0.0, 0.0};
        double e_m = interp_eps_of_P(tab, pp / MEVFM3_TO_KM2) * MEVFM3_TO_KM2;
        double dm = 4.0 * PI * rr * rr * e_m;
        double denom = rr * (rr - 2.0 * mm);
        if (denom <= 1e-12) return {0.0, -1e9};
        return {dm, -(e_m + pp) * (mm + 4.0 * PI * rr * rr * rr * pp) / denom};
    };
    double P_s_geo = P_surf * MEVFM3_TO_KM2;
    for (int step = 0; step < 5000 && p_geo > P_s_geo; ++step) {
        double h = dr;
        auto k1 = rhs(r, m_km, p_geo);
        if (p_geo + 0.5 * h * k1.second <= P_s_geo) h = 0.25 * dr;
        auto k2 = rhs(r + 0.5 * h, m_km + 0.5 * h * k1.first, std::max(P_s_geo, p_geo + 0.5 * h * k1.second));
        auto k3 = rhs(r + 0.5 * h, m_km + 0.5 * h * k2.first, std::max(P_s_geo, p_geo + 0.5 * h * k2.second));
        auto k4 = rhs(r + h, m_km + h * k3.first, std::max(P_s_geo, p_geo + h * k3.second));
        double dm = (h / 6.0) * (k1.first + 2.0 * k2.first + 2.0 * k3.first + k4.first);
        double dp = (h / 6.0) * (k1.second + 2.0 * k2.second + 2.0 * k3.second + k4.second);
        if (p_geo + dp <= P_s_geo) {
            double frac = (p_geo - P_s_geo) / std::max(1e-30, -dp);
            r += frac * h; m_km += frac * dm; break;
        }
        r += h; m_km += dm; p_geo += dp;
    }
    return {Pc, m_km / MSUN_KM, r, nBc, Tc, wQc};
}

struct SeqSummary {
    double Mmax = 0, R_Mmax = 0, nBc_Mmax = 0, Tc_Mmax = 0, wQc_Mmax = 0;
    double R_14 = 0, R_16 = 0, R_18 = 0, R_20 = 0, M_th_BBJ = 0;
};

double interp_R_at_M(const std::vector<TOVStar>& seq, int imax, double Mtarget) {
    for (int i = 0; i < imax; ++i) {
        if (seq[i].M <= Mtarget && seq[i + 1].M >= Mtarget) {
            double t = (Mtarget - seq[i].M) / std::max(1e-18, seq[i + 1].M - seq[i].M);
            return seq[i].R + t * (seq[i + 1].R - seq[i].R);
        }
    }
    return 0.0;
}

SeqSummary run_tov_seq(const std::vector<EOSSample>& tab) {
    std::vector<TOVStar> seq;
    int imax = 0;
    double Mmax = 0.0;
    for (size_t i = 0; i < tab.size(); ++i) {
        if (tab[i].nB < 0.85 * N0_SAT) continue;
        TOVStar st = solve_tov(tab, tab[i].P, tab[i].nB, tab[i].T, tab[i].wQ);
        if (st.M > Mmax) { Mmax = st.M; imax = static_cast<int>(seq.size()); }
        seq.push_back(st);
    }
    SeqSummary sm;
    if (!seq.empty()) {
        sm.Mmax = seq[imax].M; sm.R_Mmax = seq[imax].R;
        sm.nBc_Mmax = seq[imax].nBc / N0_SAT;
        sm.Tc_Mmax = seq[imax].Tc; sm.wQc_Mmax = seq[imax].wQc;
        sm.R_14 = interp_R_at_M(seq, imax, 1.4);
        sm.R_16 = interp_R_at_M(seq, imax, 1.6);
        sm.R_18 = interp_R_at_M(seq, imax, 1.8);
        sm.R_20 = interp_R_at_M(seq, imax, 2.0);
        if (sm.R_16 > 0.0) {
            double C16 = sm.Mmax * MSUN_KM / sm.R_16;
            sm.M_th_BBJ = (-3.606 * C16 + 2.38) * sm.Mmax;
        }
    }
    return sm;
}

std::vector<EOSSample> build_cold_plus_gth(const std::vector<EOSSample>& cold_tab,
                                           const std::vector<EOSSample>& hot_tab,
                                           double n_match_ratio, double Gth) {
    size_t im = 0; double best = 1e9;
    for (size_t i = 0; i < cold_tab.size(); ++i) {
        double d = std::fabs(cold_tab[i].nB / N0_SAT - n_match_ratio);
        if (d < best) { best = d; im = i; }
    }
    double eps_th_m = std::max(1e-6, hot_tab[im].eps - cold_tab[im].eps);
    double K_th = eps_th_m / std::pow(cold_tab[im].nB, Gth);
    std::vector<EOSSample> out;
    out.reserve(cold_tab.size());
    for (size_t i = 0; i < cold_tab.size(); ++i) {
        double e_th = K_th * std::pow(cold_tab[i].nB, Gth);
        out.push_back({cold_tab[i].nB, cold_tab[i].P + (Gth - 1.0) * e_th,
                       cold_tab[i].eps + e_th, hot_tab[i].T, cold_tab[i].wQ, cold_tab[i].Delta});
    }
    return out;
}

std::string jnum(double v, int prec = 10) {
    std::ostringstream oss;
    if (!std::isfinite(v)) return "null";
    oss << std::setprecision(prec) << v;
    return oss.str();
}

} // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/crossover_eos_results.json";
    EOSParams ep;

    // 1. Verify hadronic nuclear saturation properties (symmetric matter, muQ=0, liquid branch)
    double n0_sat = 0.0, EA_sat = 0.0, Mstar_sat = 0.0, K0_sat = 0.0, Jsym_sat = 0.0;
    {
        auto solve_rmf_snm = [&](double nb) -> std::pair<double, PhaseOut> {
            double muB = 925.0;
            PhaseOut H;
            for (int it = 0; it < 40; ++it) {
                bool ok = solve_rmf_branch(0.5, muB, 0.0, ep.rmf, 300.0, 220.0, 0.0, H);
                if (!ok || H.h[1][1] <= 1e-12) { muB += 10.0; continue; }
                double f = H.nB - nb;
                if (std::fabs(f) < 1e-10) break;
                double step = std::clamp(-f / H.h[1][1], -40.0, 40.0);
                muB += step;
            }
            return {muB, H};
        };
        double best_EA = 1e9;
        for (int k = 100; k <= 200; ++k) {
            double nb = k * 0.001;
            auto [muB, H] = solve_rmf_snm(nb);
            if (std::fabs(H.nB - nb) > 1e-4) continue;
            double EA = (0.5 * H.s + muB * H.nB - H.P) / nb - M_NUC;
            if (EA < best_EA) {
                best_EA = EA; n0_sat = nb; EA_sat = EA; Mstar_sat = H.M_eff / M_NUC;
                K0_sat = 9.0 * nb / std::max(1e-18, H.h[1][1]);
            }
        }
        // Symmetry energy at n0_sat (PNM minus SNM)
        if (n0_sat > 0.05) {
            double muB_n = 960.0, muQ_n = -120.0;
            PhaseOut Hn;
            for (int it = 0; it < 40; ++it) {
                bool ok = solve_rmf_branch(0.5, muB_n, muQ_n, ep.rmf, 250.0, 200.0, -30.0, Hn);
                if (!ok) { muB_n += 10.0; continue; }
                double f0 = Hn.nB - n0_sat, f1 = Hn.nQ;
                if (std::max(std::fabs(f0), std::fabs(f1)) < 1e-9) break;
                double det = Hn.h[1][1] * Hn.h[2][2] - Hn.h[1][2] * Hn.h[1][2];
                if (det <= 1e-20) break;
                double dB = std::clamp(-(Hn.h[2][2] * f0 - Hn.h[1][2] * f1) / det, -40.0, 40.0);
                double dQ = std::clamp(-(-Hn.h[1][2] * f0 + Hn.h[1][1] * f1) / det, -40.0, 40.0);
                muB_n += dB; muQ_n += dQ;
            }
            double En = (0.5 * Hn.s + muB_n * Hn.nB + muQ_n * Hn.nQ - Hn.P) / n0_sat - M_NUC;
            Jsym_sat = En - EA_sat;
        }
    }

    // 2. Full (nB, T, Ye) stability & causality certification grid:
    //    nB/n0 in [1.0, 8.0] step 0.25 (29 pts) x 7 T x 5 Ye = 1015 supranuclear pts
    //    (above the hadronic liquid-gas spinodal below n_0!)
    std::vector<double> Ts = {0.5, 10.0, 20.0, 40.0, 60.0, 80.0, 100.0};
    std::vector<double> Yes = {0.05, 0.15, 0.30, 0.45, 0.55};
    int n_grid = 0, n_cv_ok = 0, n_chi_ok = 0, n_det_ok = 0, n_cs2_ok = 0;
    double cs2_min = 1e9, cs2_max = -1e9, max_maxwell_err = 0.0, max_sym_err = 0.0;
    double gth_min = 1e9, gth_max = -1e9;
    std::string gth_argmin, gth_argmax, Pth_argmin;
    int n_Pth_neg = 0;
    double Pth_min = 1e9;

    std::vector<std::vector<FullState>> cold_cache(Yes.size());
    for (size_t iy = 0; iy < Yes.size(); ++iy)
        for (int in = 0; in <= 28; ++in)
            cold_cache[iy].push_back(solve_nB_T_Ye((1.0 + 0.25 * in) * N0_SAT, 0.5, Yes[iy], ep));

    struct GthRow { double nb_n0, wQ, Delta, P_th, eps_th, Gth, cs2, CV; };
    std::vector<GthRow> profile_Ye030_T20, profile_unp_Ye030_T20, profile_Ye030_T60;
    EOSParams ep_unpaired = ep;
    ep_unpaired.qp.enable_2sc = false;
    ep_unpaired.qp.H_D = 0.0;

    for (size_t iy = 0; iy < Yes.size(); ++iy) {
        for (double T : Ts) {
            for (int in = 0; in <= 28; ++in) {
                double nb = (1.0 + 0.25 * in) * N0_SAT;
                FullState st = solve_nB_T_Ye(nb, T, Yes[iy], ep);
                ++n_grid;
                if (st.CV > 0.0) ++n_cv_ok;
                if (st.chiBB > 0.0) ++n_chi_ok;
                if (st.detH2 > 0.0) ++n_det_ok;
                if (st.cs2 > 0.0 && st.cs2 <= 1.0) ++n_cs2_ok;
                static int dbg_cnt = 0;
                if ((st.CV <= 0.0 || st.detH2 <= 0.0 || st.cs2 <= 0.0 || st.cs2 > 1.0) && dbg_cnt < 5) {
                    ++dbg_cnt;
                    std::cerr << "[BAD] nB=" << nb/N0_SAT << " T=" << T << " Ye=" << Yes[iy]
                              << " muB=" << st.muB << " muQ=" << st.muQ
                              << " CV=" << st.CV << " chi=" << st.chiBB
                              << " det=" << st.detH2 << " cs2=" << st.cs2
                              << " wQ=" << st.wQ << " D=" << st.Delta << "\n";
                }
                cs2_min = std::min(cs2_min, st.cs2);
                cs2_max = std::max(cs2_max, st.cs2);

                if (T >= 10.0) {
                    const FullState& sc = cold_cache[iy][in];
                    double P_th = st.P - sc.P, e_th = st.eps - sc.eps;
                    if (e_th > 1e-6) {
                        double Gth = 1.0 + P_th / e_th;
                        if (Gth < gth_min) {
                            gth_min = Gth;
                            std::ostringstream os;
                            os << "nB=" << (nb / N0_SAT) << "n0,T=" << T << ",Ye=" << Yes[iy];
                            gth_argmin = os.str();
                        }
                        if (Gth > gth_max) {
                            gth_max = Gth;
                            std::ostringstream os;
                            os << "nB=" << (nb / N0_SAT) << "n0,T=" << T << ",Ye=" << Yes[iy];
                            gth_argmax = os.str();
                        }
                        if (P_th < 0.0) ++n_Pth_neg;
                        if (P_th < Pth_min) {
                            Pth_min = P_th;
                            std::ostringstream os;
                            os << "nB=" << (nb / N0_SAT) << "n0,T=" << T << ",Ye=" << Yes[iy];
                            Pth_argmin = os.str();
                        }
                        if (std::fabs(Yes[iy] - 0.30) < 1e-6 && in % 2 == 0) {
                            if (std::fabs(T - 20.0) < 1e-6) {
                                profile_Ye030_T20.push_back({nb / N0_SAT, st.wQ, st.Delta, P_th, e_th, Gth, st.cs2, st.CV});
                                FullState su = solve_nB_T_Ye(nb, T, Yes[iy], ep_unpaired);
                                FullState suc = solve_nB_T_Ye(nb, 0.5, Yes[iy], ep_unpaired);
                                double pu = su.P - suc.P, eu = su.eps - suc.eps;
                                profile_unp_Ye030_T20.push_back({nb / N0_SAT, su.wQ, 0.0, pu, eu, 1.0 + pu / std::max(1e-9, eu), su.cs2, su.CV});
                            }
                            if (std::fabs(T - 60.0) < 1e-6) {
                                profile_Ye030_T60.push_back({nb / N0_SAT, st.wQ, st.Delta, P_th, e_th, Gth, st.cs2, st.CV});
                            }
                        }
                    }
                }
            }
        }
    }

    // 3. Independent centered FD Maxwell symmetry check on 25 smooth points (dnB/dT vs ds/dmuB)
    for (int i = 0; i < 5; ++i) {
        double T = 15.0 + 20.0 * i;
        for (int j = 0; j < 5; ++j) {
            double muB = 1050.0 + 110.0 * j;
            double muQ = -60.0;
            double hT = 0.1, hB = 0.1;
            CrossOut cTp = eval_crossover(T + hT, muB, muQ, ep);
            CrossOut cTm = eval_crossover(T - hT, muB, muQ, ep);
            CrossOut cBp = eval_crossover(T, muB + hB, muQ, ep);
            CrossOut cBm = eval_crossover(T, muB - hB, muQ, ep);
            double dnB_dT = (cTp.nB - cTm.nB) / (2.0 * hT);
            double ds_dB = (cBp.s - cBm.s) / (2.0 * hB);
            double c0 = eval_crossover(T, muB, muQ, ep).h[0][1];
            double sym_err = std::fabs(dnB_dT - ds_dB) / std::max(1e-4, std::fabs(c0));
            double err = std::max(std::fabs(dnB_dT - ds_dB), std::fabs(dnB_dT - c0)) / std::max(5e-4, std::fabs(c0));
            max_sym_err = std::max(max_sym_err, sym_err);
            if (err > max_maxwell_err) {
                max_maxwell_err = err;
                if (err > 1e-3)
                    std::cerr << "[MAXWELL] T=" << T << " muB=" << muB
                              << " dnB_dT=" << dnB_dT << " ds_dB=" << ds_dB
                              << " h01=" << c0 << " sym_err=" << sym_err << " err=" << err << "\n";
            }
        }
    }

    // 4. Theorem 1b negative-gamma QHC-bump Schur-complement boundary verification!
    double T_co = 40.0, muQ_co = -60.0;
    double loB = 980.0, hiB = 3200.0;
    for (int it = 0; it < 40; ++it) {
        double m = 0.5 * (loB + hiB);
        double diff = eval_quark(T_co, m, muQ_co, ep.qp).P - eval_hadronic(T_co, m, muQ_co, ep.rmf).P;
        if (diff < 0.0) loB = m; else hiB = m;
    }
    double muB_co = 0.5 * (loB + hiB);
    PhaseOut Hc = eval_hadronic(T_co, muB_co, muQ_co, ep.rmf);
    PhaseOut Qc = eval_quark(T_co, muB_co, muQ_co, ep.qp);
    double hb00 = 0.5 * (Hc.h[0][0] + Qc.h[0][0]);
    double hb01 = 0.5 * (Hc.h[0][1] + Qc.h[0][1]);
    double hb11 = 0.5 * (Hc.h[1][1] + Qc.h[1][1]);
    double ds_co = Qc.s - Hc.s, dn_co = Qc.nB - Hc.nB;
    double det_hb = hb00 * hb11 - hb01 * hb01;
    double quad_d = (hb11 * ds_co * ds_co - 2.0 * hb01 * ds_co * dn_co + hb00 * dn_co * dn_co) / det_hb;
    double gamma_crit = -4.0 / quad_d;
    EOSParams ep_sub = ep; ep_sub.gamma = 0.7 * gamma_crit;
    EOSParams ep_sup = ep; ep_sup.gamma = 1.3 * gamma_crit;
    CrossOut c_sub = eval_crossover(T_co, muB_co, muQ_co, ep_sub);
    CrossOut c_sup = eval_crossover(T_co, muB_co, muQ_co, ep_sup);
    double det_sub = c_sub.h[0][0] * c_sub.h[1][1] - c_sub.h[0][1] * c_sub.h[0][1];
    double det_sup = c_sup.h[0][0] * c_sup.h[1][1] - c_sup.h[0][1] * c_sup.h[0][1];

    // 5. Isentropic hot TOV sequences (s/nB = 0, 1, 2, 3, 4; trapped Y_L=0.35 s/nB=2; 2SC-off)
    auto make_tab = [&](double s_b, double YL, bool trap, const EOSParams& epp) {
        std::vector<EOSSample> tab;
        for (int k = 0; k <= 72; ++k) {
            double nb = (0.50 + 0.10 * k) * N0_SAT;
            FullState st = solve_beta_eq_isentropic(nb, s_b, YL, trap, epp);
            tab.push_back({nb, st.P, st.eps, st.T, st.wQ, st.Delta});
        }
        return tab;
    };

    std::vector<EOSSample> cold_tab = make_tab(0.0, 0.0, false, ep);
    SeqSummary seq_cold = run_tov_seq(cold_tab);
    std::vector<double> sb_list = {0.0, 1.0, 2.0, 3.0, 4.0};
    std::vector<std::pair<double, SeqSummary>> isentropic_seqs;
    std::vector<EOSSample> tab_s2, tab_s3;
    for (double sb : sb_list) {
        auto tab = (sb == 0.0) ? cold_tab : make_tab(sb, 0.0, false, ep);
        if (sb == 2.0) tab_s2 = tab;
        if (sb == 3.0) tab_s3 = tab;
        isentropic_seqs.push_back({sb, (sb == 0.0) ? seq_cold : run_tov_seq(tab)});
    }
    SeqSummary seq_trap_s2 = run_tov_seq(make_tab(2.0, 0.35, true, ep));
    SeqSummary seq_cold_unp = run_tov_seq(make_tab(0.0, 0.0, false, ep_unpaired));
    SeqSummary seq_s2_unp = run_tov_seq(make_tab(2.0, 0.0, false, ep_unpaired));

    struct AdHocComp { double sb, nmatch, Gth; SeqSummary sm; double dMmax, dMth, df2_frac_16; };
    std::vector<AdHocComp> adhoc_list;
    for (double sb : {2.0, 3.0}) {
        const auto& htab = (sb == 2.0) ? tab_s2 : tab_s3;
        const auto& hsm = (sb == 2.0) ? isentropic_seqs[2].second : isentropic_seqs[3].second;
        for (double nm : {1.5, 3.0}) {
            for (double Gth : {1.50, 1.75, 2.00}) {
                auto atab = build_cold_plus_gth(cold_tab, htab, nm, Gth);
                SeqSummary asm_ = run_tov_seq(atab);
                double df2 = (asm_.R_16 > 0.0 && hsm.R_16 > 0.0) ? -1.5 * (hsm.R_16 - asm_.R_16) / asm_.R_16 : 0.0;
                adhoc_list.push_back({sb, nm, Gth, asm_, hsm.Mmax - asm_.Mmax, hsm.M_th_BBJ - asm_.M_th_BBJ, df2});
            }
        }
    }

    // 6. BCS gap melting check at muB = 1350 MeV, muQ = 0
    double D0_1350 = solve_2sc_gap(0.5, 450.0, 0.0, ep.qp);
    double Tc_1350 = 0.0;
    if (D0_1350 > 1.0) {
        double lo = 1.0, hi = 120.0;
        for (int it = 0; it < 35; ++it) {
            double mid = 0.5 * (lo + hi);
            if (solve_2sc_gap(mid, 450.0, 0.0, ep.qp) > 1e-4) lo = mid; else hi = mid;
        }
        Tc_1350 = 0.5 * (lo + hi);
    }

    // Emit JSON
    std::ofstream f(out_path);
    if (!f) { std::cerr << "Cannot write " << out_path << "\n"; return 1; }
    auto write_prof = [&](const char* name, const std::vector<GthRow>& v, bool comma) {
        f << "  \"" << name << "\": [\n";
        for (size_t i = 0; i < v.size(); ++i) {
            const auto& r = v[i];
            f << "    {\"CV\": " << jnum(r.CV, 7) << ", \"Delta\": " << jnum(r.Delta, 7)
              << ", \"Gth\": " << jnum(r.Gth, 7) << ", \"P_th\": " << jnum(r.P_th, 7)
              << ", \"cs2\": " << jnum(r.cs2, 7) << ", \"eps_th\": " << jnum(r.eps_th, 7)
              << ", \"nB_n0\": " << jnum(r.nb_n0, 6) << ", \"wQ\": " << jnum(r.wQ, 7) << "}"
              << (i + 1 < v.size() ? "," : "") << "\n";
        }
        f << "  ]" << (comma ? "," : "") << "\n";
    };

    f << "{\n";
    f << "  \"model_params\": {\n";
    f << "    \"B_fourth_MeV\": " << jnum(ep.qp.B_fourth) << ",\n";
    f << "    \"G_V_MeV_inv2\": " << jnum(ep.qp.G_V) << ",\n";
    f << "    \"H_D_MeV_inv2\": " << jnum(ep.qp.H_D) << ",\n";
    f << "    \"Lambda_D_MeV\": " << jnum(ep.qp.Lambda_D) << ",\n";
    f << "    \"gamma_lse_fm3_per_MeV\": " << jnum(ep.gamma) << ",\n";
    f << "    \"m_s_MeV\": " << jnum(ep.qp.m_s) << ",\n";
    f << "    \"m_u_MeV\": " << jnum(ep.qp.m_u) << ",\n";
    f << "    \"n0_ref_fm3\": " << jnum(N0_SAT) << "\n";
    f << "  },\n";
    f << "  \"rmf_saturation\": {\n";
    f << "    \"EA_MeV\": " << jnum(EA_sat, 8) << ",\n";
    f << "    \"Jsym_MeV\": " << jnum(Jsym_sat, 8) << ",\n";
    f << "    \"K0_MeV\": " << jnum(K0_sat, 8) << ",\n";
    f << "    \"Mstar_over_M\": " << jnum(Mstar_sat, 8) << ",\n";
    f << "    \"n0_sat_fm3\": " << jnum(n0_sat, 8) << "\n";
    f << "  },\n";
    f << "  \"bcs_melting_check\": {\n";
    f << "    \"Delta0_MeV\": " << jnum(D0_1350, 8) << ",\n";
    f << "    \"Tc_MeV\": " << jnum(Tc_1350, 8) << ",\n";
    f << "    \"Tc_over_Delta0\": " << jnum((D0_1350 > 0 ? Tc_1350 / D0_1350 : 0.0), 8) << ",\n";
    f << "    \"bcs_exact_ratio\": 0.56693296\n";
    f << "  },\n";
    f << "  \"grid_certification\": {\n";
    f << "    \"CV_positive_count\": " << n_cv_ok << ",\n";
    f << "    \"Pth_argmin\": \"" << Pth_argmin << "\",\n";
    f << "    \"Pth_min_MeV_fm3\": " << jnum(Pth_min, 8) << ",\n";
    f << "    \"Pth_negative_count\": " << n_Pth_neg << ",\n";
    f << "    \"chiBB_positive_count\": " << n_chi_ok << ",\n";
    f << "    \"cs2_causal_positive_count\": " << n_cs2_ok << ",\n";
    f << "    \"cs2_max\": " << jnum(cs2_max, 8) << ",\n";
    f << "    \"cs2_min\": " << jnum(cs2_min, 8) << ",\n";
    f << "    \"detH2_positive_count\": " << n_det_ok << ",\n";
    f << "    \"gamma_th_argmax\": \"" << gth_argmax << "\",\n";
    f << "    \"gamma_th_argmin\": \"" << gth_argmin << "\",\n";
    f << "    \"gamma_th_max\": " << jnum(gth_max, 8) << ",\n";
    f << "    \"gamma_th_min\": " << jnum(gth_min, 8) << ",\n";
    f << "    \"max_maxwell_rel_err_fd\": " << jnum(max_maxwell_err, 8) << ",\n";
    f << "    \"max_maxwell_sym_rel_fd\": " << jnum(max_sym_err, 8) << ",\n";
    f << "    \"total_points\": " << n_grid << "\n";
    f << "  },\n";
    f << "  \"theorem1b_schur_test\": {\n";
    f << "    \"T_MeV\": " << jnum(T_co, 8) << ",\n";
    f << "    \"detH2_subcritical_0p7\": " << jnum(det_sub, 8) << ",\n";
    f << "    \"detH2_supercritical_1p3\": " << jnum(det_sup, 8) << ",\n";
    f << "    \"gamma_crit_fm3_per_MeV\": " << jnum(gamma_crit, 8) << ",\n";
    f << "    \"muB_coex_MeV\": " << jnum(muB_co, 8) << "\n";
    f << "  },\n";
    write_prof("profile_Ye030_T20_2SC", profile_Ye030_T20, true);
    write_prof("profile_Ye030_T20_unpaired", profile_unp_Ye030_T20, true);
    write_prof("profile_Ye030_T60_2SC", profile_Ye030_T60, true);
    f << "  \"tov_isentropic_beta_eq\": [\n";
    for (size_t i = 0; i < isentropic_seqs.size(); ++i) {
        const auto& sm = isentropic_seqs[i].second;
        f << "    {\"M_th_BBJ\": " << jnum(sm.M_th_BBJ, 7) << ", \"Mmax\": " << jnum(sm.Mmax, 7)
          << ", \"R_14\": " << jnum(sm.R_14, 7) << ", \"R_16\": " << jnum(sm.R_16, 7)
          << ", \"R_18\": " << jnum(sm.R_18, 7) << ", \"R_20\": " << jnum(sm.R_20, 7)
          << ", \"R_Mmax\": " << jnum(sm.R_Mmax, 7) << ", \"Tc_Mmax\": " << jnum(sm.Tc_Mmax, 7)
          << ", \"nBc_Mmax\": " << jnum(sm.nBc_Mmax, 7) << ", \"s_over_nB\": " << jnum(isentropic_seqs[i].first, 4)
          << ", \"wQc_Mmax\": " << jnum(sm.wQc_Mmax, 7) << "}"
          << (i + 1 < isentropic_seqs.size() ? "," : "") << "\n";
    }
    f << "  ],\n";
    f << "  \"tov_ablations\": {\n";
    f << "    \"trapped_YL035_s2\": {\"M_th_BBJ\": " << jnum(seq_trap_s2.M_th_BBJ, 7)
      << ", \"Mmax\": " << jnum(seq_trap_s2.Mmax, 7) << ", \"R_14\": " << jnum(seq_trap_s2.R_14, 7)
      << ", \"R_16\": " << jnum(seq_trap_s2.R_16, 7) << ", \"Tc_Mmax\": " << jnum(seq_trap_s2.Tc_Mmax, 7) << "},\n";
    f << "    \"unpaired_s0\": {\"M_th_BBJ\": " << jnum(seq_cold_unp.M_th_BBJ, 7)
      << ", \"Mmax\": " << jnum(seq_cold_unp.Mmax, 7) << ", \"R_14\": " << jnum(seq_cold_unp.R_14, 7)
      << ", \"R_16\": " << jnum(seq_cold_unp.R_16, 7) << "},\n";
    f << "    \"unpaired_s2\": {\"M_th_BBJ\": " << jnum(seq_s2_unp.M_th_BBJ, 7)
      << ", \"Mmax\": " << jnum(seq_s2_unp.Mmax, 7) << ", \"R_14\": " << jnum(seq_s2_unp.R_14, 7)
      << ", \"R_16\": " << jnum(seq_s2_unp.R_16, 7) << "}\n";
    f << "  },\n";
    f << "  \"adhoc_gamma_th_comparison\": [\n";
    for (size_t i = 0; i < adhoc_list.size(); ++i) {
        const auto& a = adhoc_list[i];
        f << "    {\"Gth\": " << jnum(a.Gth, 4) << ", \"M_th_BBJ\": " << jnum(a.sm.M_th_BBJ, 7)
          << ", \"Mmax\": " << jnum(a.sm.Mmax, 7) << ", \"R_16\": " << jnum(a.sm.R_16, 7)
          << ", \"dMmax_mic_minus_adhoc\": " << jnum(a.dMmax, 7)
          << ", \"dMth_mic_minus_adhoc\": " << jnum(a.dMth, 7)
          << ", \"df2_over_f2_proxy_16\": " << jnum(a.df2_frac_16, 7)
          << ", \"n_match_n0\": " << jnum(a.nmatch, 4)
          << ", \"s_over_nB\": " << jnum(a.sb, 4) << "}"
          << (i + 1 < adhoc_list.size() ? "," : "") << "\n";
    }
    f << "  ]\n";
    f << "}\n";
    std::cout << "WROTE " << out_path << " | n0=" << n0_sat << " EA=" << EA_sat
              << " K0=" << K0_sat << " J=" << Jsym_sat << " D0=" << D0_1350
              << " Tc/D0=" << (D0_1350 > 0 ? Tc_1350 / D0_1350 : 0.0)
              << " | grid=" << n_grid << " CV=" << n_cv_ok << " chi=" << n_chi_ok
              << " det=" << n_det_ok << " cs2=" << n_cs2_ok
              << " maxwell=" << max_maxwell_err
              << " | Mmax=" << seq_cold.Mmax << " R14=" << seq_cold.R_14 << "\n";
    return 0;
}
