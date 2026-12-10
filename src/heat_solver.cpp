#include "heat_solver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#if defined(_WIN32)
#include <windows.h>
#include <psapi.h>
#endif

namespace heat {

inline constexpr double PI = 3.14159265358979323846264338327950288;


// ---------------------------------------------------------------------------
// process memory (Windows)
// ---------------------------------------------------------------------------
static double rssMiB(bool peak) {
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS_EX pmc{};
    if (GetProcessMemoryInfo(GetCurrentProcess(),
                             reinterpret_cast<PROCESS_MEMORY_COUNTERS*>(&pmc),
                             sizeof(pmc))) {
        SIZE_T v = peak ? pmc.PeakWorkingSetSize : pmc.WorkingSetSize;
        return static_cast<double>(v) / (1024.0 * 1024.0);
    }
#endif
    (void)peak;
    return 0.0;
}
double currentRssMiB() { return rssMiB(false); }
double peakRssMiB() { return rssMiB(true); }

// ---------------------------------------------------------------------------
// tiny key=value config parser (lines "key = value", '#' comments)
// ---------------------------------------------------------------------------
static std::string trim(const std::string& s) {
    size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

CaseConfig loadConfig(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open config: " + path);
    std::map<std::string, std::string> kv;
    std::string line;
    while (std::getline(in, line)) {
        size_t hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        line = trim(line);
        if (line.empty()) continue;
        size_t eq = line.find('=');
        if (eq == std::string::npos) throw std::runtime_error("bad config line: " + line);
        kv[trim(line.substr(0, eq))] = trim(line.substr(eq + 1));
    }
    CaseConfig c;
    auto getS = [&](const char* k, std::string& v) { auto it = kv.find(k); if (it != kv.end()) v = it->second; };
    auto getD = [&](const char* k, double& v) { auto it = kv.find(k); if (it != kv.end()) v = std::stod(it->second); };
    auto getI = [&](const char* k, int& v) { auto it = kv.find(k); if (it != kv.end()) v = std::stoi(it->second); };
    auto getL = [&](const char* k, long long& v) { auto it = kv.find(k); if (it != kv.end()) v = std::stoll(it->second); };
    getS("id", c.id); getS("mode", c.mode);
    getD("L1", c.L1); getD("L2", c.L2);
    getD("k1", c.k1); getD("rho1", c.rho1); getD("cp1", c.cp1);
    getD("k2", c.k2); getD("rho2", c.rho2); getD("cp2", c.cp2);
    getD("Rc", c.Rc);
    getD("T0", c.T0); getD("TbL", c.TbL); getD("TbR", c.TbR);
    getI("src1_on", c.src1_on); getD("src1_x", c.src1_x); getD("src1_w", c.src1_w); getD("src1_Q", c.src1_Q);
    getI("src2_on", c.src2_on); getD("src2_x", c.src2_x); getD("src2_w", c.src2_w); getD("src2_Q", c.src2_Q);
    getI("n1", c.n1); getI("n2", c.n2);
    getD("t_end", c.t_end); getD("cfl", c.cfl); getD("dt", c.dt);
    getL("max_steps", c.max_steps);
    getS("out_json", c.out_json); getS("out_profile", c.out_profile);
    return c;
}

// ---------------------------------------------------------------------------
// Lagrange interpolation weights: f(q) ~ sum_j w[j] f(xs[j])
// ---------------------------------------------------------------------------
static std::vector<double> lagrangeInterpWeights(const std::vector<double>& xs, double q) {
    const int n = static_cast<int>(xs.size());
    std::vector<double> w(n, 0.0);
    for (int j = 0; j < n; ++j) {
        double num = 1.0, den = 1.0;
        for (int m = 0; m < n; ++m) {
            if (m == j) continue;
            num *= (q - xs[m]);
            den *= (xs[j] - xs[m]);
        }
        w[j] = num / den;
    }
    return w;
}

// ---------------------------------------------------------------------------
// mesh + face stencils
// ---------------------------------------------------------------------------
enum class FaceKind : unsigned char { Wide4, TwoPoint, Interface };

struct Face {
    FaceKind kind = FaceKind::TwoPoint;
    int i0 = -1, i1 = -1;                 // left / right cell (Wide4, TwoPoint, Interface)
    double k = 0.0;                       // conductivity at the face
};

struct Model {
    CaseConfig cfg;
    int N = 0, N1 = 0, N2 = 0;
    double dx1 = 0.0, dx2 = 0.0;
    bool hasInterface = false;
    bool interfaceSpecial = false;
    double gint = 0.0;                    // interface conductance [W/(m^2 K)]
    std::vector<double> xc;               // cell centers [m]
    std::vector<double> k;                // per-cell conductivity
    std::vector<double> rc;               // per-cell volumetric heat capacity
    std::vector<int> mat;                 // 1 or 2
    std::vector<double> qsrc;             // volumetric source [W/m^3]
    std::vector<Face> faces;              // N+1 compact faces
    std::vector<double> flux;             // scratch face fluxes
    std::vector<double> rhs;              // scratch dT/dt
    // 4th-order Dirichlet ghost extrapolation weights (5 Lagrange weights each).
    // Left ghosts at x=-h/2 (cell -1) and x=-3h/2 (cell -2); right ghosts at
    // L+h/2 (cell N) and L+3h/2 (cell N+1). Weight slot 0 is the boundary value.
    std::vector<double> gWL1, gWL2, gWR1, gWR2;
};

static Model buildModel(const CaseConfig& c) {
    Model m;
    m.cfg = c;
    m.N1 = c.n1; m.N2 = c.n2; m.N = c.n1 + c.n2;
    if (m.N1 < 5 || (m.N2 > 0 && m.N2 < 5))
        throw std::runtime_error("each material needs at least 5 cells");
    m.dx1 = c.L1 / m.N1;
    m.dx2 = (m.N2 > 0) ? c.L2 / m.N2 : 0.0;
    m.hasInterface = (m.N2 > 0);
    m.interfaceSpecial = m.hasInterface &&
        (c.Rc > 0.0 || c.k1 != c.k2 || c.rho1 * c.cp1 != c.rho2 * c.cp2 || m.dx1 != m.dx2);

    const int N = m.N;
    m.xc.resize(N); m.k.resize(N); m.rc.resize(N); m.mat.resize(N);
    for (int i = 0; i < N; ++i) {
        if (i < m.N1) {
            m.xc[i] = (i + 0.5) * m.dx1;
            m.k[i] = c.k1; m.rc[i] = c.rho1 * c.cp1; m.mat[i] = 1;
        } else {
            int j = i - m.N1;
            m.xc[i] = c.L1 + (j + 0.5) * m.dx2;
            m.k[i] = c.k2; m.rc[i] = c.rho2 * c.cp2; m.mat[i] = 2;
        }
    }
    if (m.interfaceSpecial)
        m.gint = 1.0 / (m.dx1 / (2.0 * c.k1) + c.Rc + m.dx2 / (2.0 * c.k2));
    else
        std::fill(m.mat.begin(), m.mat.end(), 1);  // homogeneous slab: no interface stencil

    // narrow volumetric sources, cos^2 bump normalized so integral q''' dx = Q
    m.qsrc.assign(N, 0.0);
    auto bump = [&](double cx, double w, double Q) {
        for (int i = 0; i < N; ++i) {
            double d = m.xc[i] - cx;
            if (std::fabs(d) <= w) {
                double t = PI * d / w;
                m.qsrc[i] += Q / (2.0 * w) * std::cos(t) * std::cos(t);
            }
        }
    };
    if (c.src1_on) bump(c.src1_x, c.src1_w, c.src1_Q);
    if (c.src2_on) bump(c.src2_x, c.src2_w, c.src2_Q);

    m.faces.resize(N + 1);
    // 4th-order Dirichlet ghost extrapolation weights (Lagrange through the
    // boundary value and the four nearest cell centers of the edge material).
    {
        std::vector<double> uL = {0.0, m.xc[0], m.xc[1], m.xc[2], m.xc[3]};
        m.gWL1 = lagrangeInterpWeights(uL, -0.5 * m.dx1);
        m.gWL2 = lagrangeInterpWeights(uL, -1.5 * m.dx1);
        double Ltot = c.L1 + ((m.N2 > 0) ? c.L2 : 0.0);
        double hR = (m.N2 > 0) ? m.dx2 : m.dx1;
        std::vector<double> uR = {m.xc[N - 4], m.xc[N - 3], m.xc[N - 2], m.xc[N - 1], Ltot};
        m.gWR1 = lagrangeInterpWeights(uR, Ltot + 0.5 * hR);
        m.gWR2 = lagrangeInterpWeights(uR, Ltot + 1.5 * hR);
    }
    // Face kinds: contact-resistance interface at f=N1 when the interface is
    // "special"; every other face uses the conservative 4th-order flux except
    // the two faces adjacent to a material interface (2-point fallback).
    for (int f = 0; f <= N; ++f) {
        if (m.interfaceSpecial && f == m.N1) {
            m.faces[f].kind = FaceKind::Interface;
            m.faces[f].i0 = m.N1 - 1; m.faces[f].i1 = m.N1;
            continue;
        }
        bool twoPoint = m.interfaceSpecial && (f == m.N1 - 1 || f == m.N1 + 1);
        m.faces[f].kind = twoPoint ? FaceKind::TwoPoint : FaceKind::Wide4;
        m.faces[f].i0 = f - 1; m.faces[f].i1 = f;
        int il = (f == 0) ? 0 : ((f == N) ? (N - 1) : (f - 1));
        m.faces[f].k = m.k[il];
    }

    m.flux.assign(N + 1, 0.0);
    m.rhs.assign(N, 0.0);
    return m;
}

// spatial operator: fills m.rhs (dT/dt); returns the shared interface flux
static double rhs(Model& m, const std::vector<double>& T) {
    const int N = m.N;
    const CaseConfig& c = m.cfg;

    // 4th-order Dirichlet ghost values (boundary + four edge cells, quartic)
    double Tm2 = m.gWL2[0] * c.TbL, Tm1 = m.gWL1[0] * c.TbL;
    for (int j = 0; j < 4; ++j) {
        Tm1 += m.gWL1[j + 1] * T[j];
        Tm2 += m.gWL2[j + 1] * T[j];
    }
    double Tp1 = m.gWR1[4] * c.TbR, Tp2 = m.gWR2[4] * c.TbR;
    for (int j = 0; j < 4; ++j) {
        Tp1 += m.gWR1[j] * T[N - 4 + j];
        Tp2 += m.gWR2[j] * T[N - 4 + j];
    }
    auto at = [&](int i) -> double {
        if (i < 0) return (i == -1) ? Tm1 : Tm2;
        if (i >= N) return (i == N) ? Tp1 : Tp2;
        return T[i];
    };

    for (int f = 0; f <= N; ++f) {
        const Face& F = m.faces[f];
        double q = 0.0;
        switch (F.kind) {
        case FaceKind::Wide4: {
            int i = f - 1;  // face between extended cells i and i+1 (f=0 -> i=-1 ghost)
            double h = (f == 0) ? m.dx1
                                : ((f == N) ? ((m.N2 > 0) ? m.dx2 : m.dx1)
                                            : (m.xc[f] - m.xc[f - 1]));
            double G = ((5.0 / 4.0) * (at(i + 1) - at(i)) -
                        (1.0 / 12.0) * (at(i + 2) - at(i - 1))) / h;
            q = -F.k * G;
            break;
        }
        case FaceKind::TwoPoint: {
            double h = m.xc[F.i1] - m.xc[F.i0];
            q = -F.k * (T[F.i1] - T[F.i0]) / h;
            break;
        }
        case FaceKind::Interface:
            q = m.gint * (T[F.i0] - T[F.i1]);  // one shared flux, both sides
            break;
        }
        m.flux[f] = q;
    }
    for (int i = 0; i < N; ++i) {
        double dx = (i < m.N1) ? m.dx1 : m.dx2;
        m.rhs[i] = (m.flux[i] - m.flux[i + 1]) / (m.rc[i] * dx) + m.qsrc[i] / m.rc[i];
    }
    return m.flux[m.N1];
}

static double cellWidth(const Model& m, int i) {
    return (i < m.N1) ? m.dx1 : m.dx2;
}

// ---------------------------------------------------------------------------
// steady solve: conservative 2nd-order network + Thomas algorithm
// ---------------------------------------------------------------------------
static void solveSteady(Model& m, std::vector<double>& T) {
    const int N = m.N;
    const CaseConfig& c = m.cfg;
    std::vector<double> g(N + 1, 0.0);
    for (int f = 1; f <= N - 1; ++f) {
        if (m.interfaceSpecial && f == m.N1) {
            g[f] = m.gint;
        } else {
            double kl = m.k[f - 1], kr = m.k[f];
            double dl = cellWidth(m, f - 1);
            double dr = cellWidth(m, f);
            g[f] = 1.0 / (dl / (2.0 * kl) + dr / (2.0 * kr));
        }
    }
    double gbcL = 1.0 / (m.dx1 / (2.0 * c.k1));
    double gbcR = 1.0 / (((m.N2 > 0) ? m.dx2 : m.dx1) /
                         (2.0 * ((m.N2 > 0) ? c.k2 : c.k1)));

    std::vector<double> a(N), b(N), cc(N), d(N);
    for (int i = 0; i < N; ++i) {
        double Al = (i > 0) ? g[i] : gbcL;
        double Ar = (i < N - 1) ? g[i + 1] : gbcR;
        a[i] = -Al; cc[i] = -Ar; b[i] = Al + Ar;
        d[i] = m.qsrc[i] * cellWidth(m, i);
        if (i == 0) d[i] += gbcL * c.TbL;
        if (i == N - 1) d[i] += gbcR * c.TbR;
    }
    std::vector<double> cp(N), dp(N);
    cp[0] = cc[0] / b[0]; dp[0] = d[0] / b[0];
    for (int i = 1; i < N; ++i) {
        double den = b[i] - a[i] * cp[i - 1];
        cp[i] = (i < N - 1) ? cc[i] / den : 0.0;
        dp[i] = (d[i] - a[i] * dp[i - 1]) / den;
    }
    T.assign(N, 0.0);
    T[N - 1] = dp[N - 1];
    for (int i = N - 2; i >= 0; --i) T[i] = dp[i] - cp[i] * T[i + 1];
}

// ---------------------------------------------------------------------------
// peaks with sub-cell parabolic interpolation inside one material
// ---------------------------------------------------------------------------
static PeakInfo findPeak(const Model& m, const std::vector<double>& T,
                         const std::string& tag, double x0, double x1) {
    PeakInfo p; p.tag = tag;
    int best = -1;
    for (int i = 0; i < m.N; ++i) {
        if (m.xc[i] < x0 || m.xc[i] > x1) continue;
        if (best < 0 || T[i] > T[best]) best = i;
    }
    if (best < 0) return p;
    p.cell = best; p.T = T[best]; p.x = m.xc[best];
    if (best > 0 && best < m.N - 1 &&
        m.mat[best - 1] == m.mat[best] && m.mat[best + 1] == m.mat[best]) {
        double xa = m.xc[best - 1], xb = m.xc[best], xc = m.xc[best + 1];
        double ya = T[best - 1], yb = T[best], yc = T[best + 1];
        double den = (xa - xb) * (xa - xc) * (xb - xc);
        double A = (xc * (yb - ya) + xb * (ya - yc) + xa * (yc - yb)) / den;
        double B = (xc * xc * (ya - yb) + xb * xb * (yc - ya) + xa * xa * (yb - yc)) / den;
        if (A < 0.0) {
            double xv = -B / (2.0 * A);
            if (xv > xa && xv < xc) {
                p.x = xv;
                p.T = A * xv * xv + B * xv + (yb - A * xb * xb - B * xb);
            }
        }
    }
    return p;
}

static double totalEnergy(const Model& m, const std::vector<double>& T) {
    double e = 0.0;
    for (int i = 0; i < m.N; ++i) e += m.rc[i] * T[i] * cellWidth(m, i);
    return e;
}

static double subEnergy(const Model& m, const std::vector<double>& T, int lo, int hi) {
    double e = 0.0;
    for (int i = lo; i < hi; ++i) e += m.rc[i] * T[i] * cellWidth(m, i);
    return e;
}

// ---------------------------------------------------------------------------
// public: run one case
// ---------------------------------------------------------------------------
RunResult runCase(const CaseConfig& cfg, bool keep_profile) {
    auto t0 = std::chrono::steady_clock::now();
    Model m = buildModel(cfg);
    const int N = m.N;
    RunResult r;
    r.cfg = cfg;
    r.N = N; r.N1 = m.N1; r.N2 = m.N2;
    r.dx1 = m.dx1; r.dx2 = m.dx2;

    std::vector<double> T(N, cfg.T0);
    r.energy0 = totalEnergy(m, T);
    r.energy0_1 = subEnergy(m, T, 0, m.N1);
    r.energy0_2 = subEnergy(m, T, m.N1, N);
    double Qsrc_rate = 0.0, Qsrc1_rate = 0.0, Qsrc2_rate = 0.0;
    for (int i = 0; i < N; ++i) {
        double v = m.qsrc[i] * cellWidth(m, i);
        Qsrc_rate += v;
        if (i < m.N1) Qsrc1_rate += v; else Qsrc2_rate += v;
    }

    if (cfg.mode == "steady") {
        solveSteady(m, T);
        r.steps = 1; r.dt = 0.0; r.t_end = 0.0;
        double qint;
        if (m.interfaceSpecial) {
            qint = m.gint * (T[m.N1 - 1] - T[m.N1]);
        } else {
            int f = m.N1;
            qint = -m.k[f - 1] * (T[f] - T[f - 1]) / (m.xc[f] - m.xc[f - 1]);
        }
        r.q_interface = qint;
        r.q_left_out = qint;
        r.q_right_in = qint;
        r.T_int_left = T[m.N1 - 1] - qint * m.dx1 / (2.0 * cfg.k1);
        r.T_int_right = T[m.N1] + qint * m.dx2 / (2.0 * cfg.k2);
        r.jump_K = r.T_int_left - r.T_int_right;
        r.jump_qRc_K = qint * cfg.Rc;
        if (Qsrc_rate == 0.0) {
            r.analytic_valid = true;
            r.Rtot_an = cfg.L1 / cfg.k1 + cfg.Rc + cfg.L2 / cfg.k2;
            r.q_an = (cfg.TbL - cfg.TbR) / r.Rtot_an;
            r.TiL_an = cfg.TbL - r.q_an * cfg.L1 / cfg.k1;
            r.TiR_an = cfg.TbR + r.q_an * cfg.L2 / cfg.k2;
            r.jump_an = r.q_an * cfg.Rc;
        }
        r.energy1 = totalEnergy(m, T);
        r.Q_source_cum = 0.0;
        r.Q_bnd_in_cum = 0.0;
        r.energy_balance_rel = 0.0;
        r.peaks.push_back(findPeak(m, T, "global", 0.0, cfg.L1 + cfg.L2));
    } else {
        double amax = 0.0;
        for (int i = 0; i < N; ++i) amax = std::max(amax, m.k[i] / m.rc[i]);
        double dxmin = (m.N2 > 0) ? std::min(m.dx1, m.dx2) : m.dx1;
        double dt = (cfg.dt > 0.0) ? cfg.dt : cfg.cfl * dxmin * dxmin / amax;
        long long steps = (cfg.max_steps > 0)
            ? cfg.max_steps
            : static_cast<long long>(std::llround(cfg.t_end / dt));
        r.dt = dt;
        r.steps = steps;
        r.t_end = static_cast<double>(steps) * dt;

        std::vector<double> k1(N), k2(N), k3(N), k4(N), Tst(N);
        double Qint_cum = 0.0, QbndL_cum = 0.0, QbndR_cum = 0.0;
        for (long long s = 0; s < steps; ++s) {
            double qA = rhs(m, T);
            double fL_A = m.flux[0], fR_A = m.flux[N];
            for (int i = 0; i < N; ++i) { k1[i] = m.rhs[i]; Tst[i] = T[i] + 0.5 * dt * k1[i]; }
            double qB = rhs(m, Tst);
            double fL_B = m.flux[0], fR_B = m.flux[N];
            for (int i = 0; i < N; ++i) { k2[i] = m.rhs[i]; Tst[i] = T[i] + 0.5 * dt * k2[i]; }
            double qC = rhs(m, Tst);
            double fL_C = m.flux[0], fR_C = m.flux[N];
            for (int i = 0; i < N; ++i) { k3[i] = m.rhs[i]; Tst[i] = T[i] + dt * k3[i]; }
            double qD = rhs(m, Tst);
            double fL_D = m.flux[0], fR_D = m.flux[N];
            for (int i = 0; i < N; ++i) {
                k4[i] = m.rhs[i];
                T[i] += dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
            // RK4-weighted cumulative interface heat (4th-order time consistent)
            Qint_cum += dt / 6.0 * (qA + 2.0 * qB + 2.0 * qC + qD);
            // Net boundary heat INTO the domain. Face fluxes are +x directed:
            // at x=0 a positive flux enters the domain; at x=L a positive flux
            // leaves it, hence boundary-in = flux[0] - flux[N]. This telescopes
            // exactly with the conservative cell update dE/dt = flux[0]-flux[N]+Qsrc.
            double wL = (fL_A + 2.0 * fL_B + 2.0 * fL_C + fL_D) / 6.0;
            double wR = (fR_A + 2.0 * fR_B + 2.0 * fR_C + fR_D) / 6.0;
            // Left boundary: +x flux at x=0 enters material 1. Right boundary:
            // +x flux at x=L leaves material 2, so inflow is -wR.
            QbndL_cum += dt * wL;
            QbndR_cum += dt * (-wR);
        }
        r.Q_interface_cum = Qint_cum;
        r.Q_bndL_in_cum = QbndL_cum;
        r.Q_bndR_in_cum = QbndR_cum;
        r.Q_bnd_in_cum = QbndL_cum + QbndR_cum;
        r.Q_source_cum = Qsrc_rate * r.t_end;
        r.Q_source1_cum = Qsrc1_rate * r.t_end;
        r.Q_source2_cum = Qsrc2_rate * r.t_end;
        r.energy1 = totalEnergy(m, T);
        r.energy1_1 = subEnergy(m, T, 0, m.N1);
        r.energy1_2 = subEnergy(m, T, m.N1, N);
        double dE = r.energy1 - r.energy0;
        double lhs = dE;
        double rhsEnergy = r.Q_source_cum + r.Q_bnd_in_cum;
        double scale = std::max({std::fabs(lhs), std::fabs(rhsEnergy), 1.0});
        r.energy_balance_rel = std::fabs(lhs - rhsEnergy) / scale;

        // final interface diagnostics from the last state
        double qint = rhs(m, T);
        r.q_interface = qint;
        r.q_left_out = qint;
        r.q_right_in = qint;
        r.T_int_left = T[m.N1 - 1] - qint * m.dx1 / (2.0 * cfg.k1);
        r.T_int_right = T[m.N1] + qint * m.dx2 / (2.0 * cfg.k2);
        r.jump_K = r.T_int_left - r.T_int_right;
        r.jump_qRc_K = qint * cfg.Rc;

        double Ltot = cfg.L1 + cfg.L2;
        r.peaks.push_back(findPeak(m, T, "global", 0.0, Ltot));
        r.peaks.push_back(findPeak(m, T, "side1", 0.0, cfg.L1));
        if (m.N2 > 0)
            r.peaks.push_back(findPeak(m, T, "side2", cfg.L1, Ltot));
    }

    r.wall_seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - t0).count();
    r.rss_peak_mib = peakRssMiB();
    r.rss_now_mib = currentRssMiB();
    if (keep_profile) { r.xc = m.xc; r.T = T; r.material = m.mat; }
    return r;
}

// ---------------------------------------------------------------------------
// JSON / CSV output
// ---------------------------------------------------------------------------
static std::string num(double v, int prec = 12) {
    std::ostringstream os;
    os << std::fixed << std::setprecision(prec) << v;
    return os.str();
}

static void ensureParentDir(const std::string& path) {
    std::filesystem::path p(path);
    if (p.has_parent_path())
        std::filesystem::create_directories(p.parent_path());
}

void writeMetricsJson(const RunResult& r, const std::string& path) {
    ensureParentDir(path);
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot write " + path);
    const CaseConfig& c = r.cfg;
    out << "{\n";
    out << "  \"id\": \"" << c.id << "\",\n";
    out << "  \"mode\": \"" << c.mode << "\",\n";
    out << "  \"scheme\": \"ho4_rk4\",\n";
    out << "  \"N\": " << r.N << ", \"N1\": " << r.N1 << ", \"N2\": " << r.N2 << ",\n";
    out << "  \"dx1_m\": " << num(r.dx1, 15) << ", \"dx2_m\": " << num(r.dx2, 15) << ",\n";
    out << "  \"dt_s\": " << num(r.dt, 15) << ", \"steps\": " << r.steps << ", \"t_end_s\": " << num(r.t_end, 12) << ",\n";
    out << "  \"wall_seconds\": " << num(r.wall_seconds, 6) << ",\n";
    out << "  \"rss_peak_mib\": " << num(r.rss_peak_mib, 3) << ", \"rss_now_mib\": " << num(r.rss_now_mib, 3) << ",\n";
    out << "  \"params\": {\n";
    out << "    \"L1\": " << num(c.L1) << ", \"L2\": " << num(c.L2) << ",\n";
    out << "    \"k1\": " << num(c.k1) << ", \"rho1\": " << num(c.rho1) << ", \"cp1\": " << num(c.cp1) << ",\n";
    out << "    \"k2\": " << num(c.k2) << ", \"rho2\": " << num(c.rho2) << ", \"cp2\": " << num(c.cp2) << ",\n";
    out << "    \"Rc\": " << num(c.Rc, 16) << ", \"T0\": " << num(c.T0) << ", \"TbL\": " << num(c.TbL) << ", \"TbR\": " << num(c.TbR) << ",\n";
    out << "    \"src1_on\": " << c.src1_on << ", \"src1_x\": " << num(c.src1_x) << ", \"src1_w\": " << num(c.src1_w) << ", \"src1_Q\": " << num(c.src1_Q) << ",\n";
    out << "    \"src2_on\": " << c.src2_on << ", \"src2_x\": " << num(c.src2_x) << ", \"src2_w\": " << num(c.src2_w) << ", \"src2_Q\": " << num(c.src2_Q) << ",\n";
    out << "    \"cfl\": " << num(c.cfl) << "\n";
    out << "  },\n";
    out << "  \"interface\": {\n";
    out << "    \"T_int_left_K\": " << num(r.T_int_left) << ",\n";
    out << "    \"T_int_right_K\": " << num(r.T_int_right) << ",\n";
    out << "    \"jump_K\": " << num(r.jump_K) << ",\n";
    out << "    \"jump_qRc_K\": " << num(r.jump_qRc_K) << ",\n";
    out << "    \"q_interface_Wm2\": " << num(r.q_interface) << ",\n";
    out << "    \"q_left_out_Wm2\": " << num(r.q_left_out) << ",\n";
    out << "    \"q_right_in_Wm2\": " << num(r.q_right_in) << ",\n";
    out << "    \"Q_interface_cum_Jm2\": " << num(r.Q_interface_cum) << "\n";
    out << "  },\n";
    out << "  \"energy\": {\n";
    out << "    \"E0\": " << num(r.energy0) << ", \"E1\": " << num(r.energy1) << ",\n";
    out << "    \"E0_mat1\": " << num(r.energy0_1) << ", \"E1_mat1\": " << num(r.energy1_1) << ",\n";
    out << "    \"E0_mat2\": " << num(r.energy0_2) << ", \"E1_mat2\": " << num(r.energy1_2) << ",\n";
    out << "    \"Q_source_cum\": " << num(r.Q_source_cum) << ",\n";
    out << "    \"Q_source1_cum\": " << num(r.Q_source1_cum) << ",\n";
    out << "    \"Q_source2_cum\": " << num(r.Q_source2_cum) << ",\n";
    out << "    \"Q_boundary_in_cum\": " << num(r.Q_bnd_in_cum) << ",\n";
    out << "    \"Q_bndL_in_cum\": " << num(r.Q_bndL_in_cum) << ",\n";
    out << "    \"Q_bndR_in_cum\": " << num(r.Q_bndR_in_cum) << ",\n";
    out << "    \"balance_rel\": " << num(r.energy_balance_rel, 6) << "\n";
    out << "  },\n";
    out << "  \"peaks\": [\n";
    for (size_t i = 0; i < r.peaks.size(); ++i) {
        const PeakInfo& p = r.peaks[i];
        out << "    {\"tag\": \"" << p.tag << "\", \"T_K\": " << num(p.T)
            << ", \"x_m\": " << num(p.x, 15) << ", \"cell\": " << p.cell << "}"
            << (i + 1 < r.peaks.size() ? "," : "") << "\n";
    }
    out << "  ],\n";
    out << "  \"analytic_steady\": {\n";
    out << "    \"valid\": " << (r.analytic_valid ? "true" : "false") << ",\n";
    out << "    \"Rtot\": " << num(r.Rtot_an, 15) << ",\n";
    out << "    \"q_an_Wm2\": " << num(r.q_an) << ",\n";
    out << "    \"TiL_an_K\": " << num(r.TiL_an) << ",\n";
    out << "    \"TiR_an_K\": " << num(r.TiR_an) << ",\n";
    out << "    \"jump_an_K\": " << num(r.jump_an) << "\n";
    out << "  }\n";
    out << "}\n";
}

void writeProfileCsv(const RunResult& r, const std::string& path) {
    ensureParentDir(path);
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot write " + path);
    out << std::setprecision(15);
    out << "# id=" << r.cfg.id << " mode=" << r.cfg.mode
        << " t_s=" << r.t_end << " N=" << r.N << "\n";
    out << "x_m,T_K,material\n";
    for (int i = 0; i < r.N; ++i)
        out << r.xc[i] << "," << r.T[i] << "," << r.material[i] << "\n";
}

// ---------------------------------------------------------------------------
// homogeneous plate analytical convergence self-test
// ---------------------------------------------------------------------------
static ConvRow convRun(int N, bool dirichlet) {
    // Homogeneous material with alpha = 1 (k = rho*cp = 1), domain [0,1].
    CaseConfig c;
    c.id = dirichlet ? "conv_dir" : "conv_per";
    c.mode = "transient";
    c.L1 = 1.0; c.L2 = 0.0; c.n1 = N; c.n2 = 0;
    c.k1 = 1.0; c.rho1 = 1.0; c.cp1 = 1.0;
    c.Rc = 0.0; c.T0 = 0.0; c.TbL = 0.0; c.TbR = 0.0;
    c.src1_on = 0; c.src2_on = 0;
    c.cfl = 0.4; c.dt = 0.0;
    Model m = buildModel(c);
    std::vector<double> T(N);
    for (int i = 0; i < N; ++i) T[i] = std::sin(PI * m.xc[i]);

    double dt = c.cfl * m.dx1 * m.dx1;
    double tEnd = 0.05;
    long long steps = std::llround(tEnd / dt);
    std::vector<double> k1(N), k2(N), k3(N), k4(N), Tst(N);

    if (!dirichlet) {
        // periodic: periodic rolled 4th-order Laplacian (interior Wide4 family)
        auto perRhs = [&](const std::vector<double>& u, std::vector<double>& d) {
            double h = m.dx1;
            for (int i = 0; i < N; ++i) {
                auto at = [&](int j) { return u[(j % N + N) % N]; };
                d[i] = (-at(i - 2) + 16.0 * at(i - 1) - 30.0 * at(i) +
                        16.0 * at(i + 1) - at(i + 2)) / (12.0 * h * h);
            }
        };
        for (int i = 0; i < N; ++i) T[i] = std::sin(2.0 * PI * m.xc[i]);
        for (long long s = 0; s < steps; ++s) {
            perRhs(T, k1);
            for (int i = 0; i < N; ++i) Tst[i] = T[i] + 0.5 * dt * k1[i];
            perRhs(Tst, k2);
            for (int i = 0; i < N; ++i) Tst[i] = T[i] + 0.5 * dt * k2[i];
            perRhs(Tst, k3);
            for (int i = 0; i < N; ++i) Tst[i] = T[i] + dt * k3[i];
            perRhs(Tst, k4);
            for (int i = 0; i < N; ++i)
                T[i] += dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        }
        double err = 0.0;
        for (int i = 0; i < N; ++i) {
            double exact = std::sin(2.0 * PI * m.xc[i]) *
                           std::exp(-(2.0 * PI) * (2.0 * PI) * tEnd);
            err = std::max(err, std::fabs(T[i] - exact));
        }
        return {N, err, 0.0};
    }

    // Dirichlet eigenmode: T(x,0)=sin(PI x), T(0)=T(1)=0
    for (long long s = 0; s < steps; ++s) {
        rhs(m, T);
        for (int i = 0; i < N; ++i) { k1[i] = m.rhs[i]; Tst[i] = T[i] + 0.5 * dt * k1[i]; }
        rhs(m, Tst);
        for (int i = 0; i < N; ++i) { k2[i] = m.rhs[i]; Tst[i] = T[i] + 0.5 * dt * k2[i]; }
        rhs(m, Tst);
        for (int i = 0; i < N; ++i) { k3[i] = m.rhs[i]; Tst[i] = T[i] + dt * k3[i]; }
        rhs(m, Tst);
        for (int i = 0; i < N; ++i) {
            k4[i] = m.rhs[i];
            T[i] += dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        }
    }
    double err = 0.0;
    for (int i = 0; i < N; ++i) {
        double exact = std::sin(PI * m.xc[i]) * std::exp(-PI * PI * tEnd);
        err = std::max(err, std::fabs(T[i] - exact));
    }
    return {N, err, 0.0};
}

ConvReport runConvergence() {
    ConvReport rep;
    const int Ns[] = {40, 80, 160, 320, 640};
    for (int N : Ns) {
        ConvRow rp = convRun(N, false);
        ConvRow rd = convRun(N, true);
        if (!rep.periodic.empty()) {
            rp.order = std::log(rep.periodic.back().err / rp.err) / std::log(2.0);
            rd.order = std::log(rep.dirichlet.back().err / rd.err) / std::log(2.0);
        }
        rep.periodic.push_back(rp);
        rep.dirichlet.push_back(rd);
    }
    return rep;
}

void writeConvergenceJson(const ConvReport& rep, const std::string& path) {
    ensureParentDir(path);
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot write " + path);
    out << "{\n  \"test\": \"homogeneous_plate_analytical_convergence\",\n";
    auto emit = [&](const char* name, const std::vector<ConvRow>& rows) {
        out << "  \"" << name << "\": [\n";
        for (size_t i = 0; i < rows.size(); ++i) {
            out << "    {\"N\": " << rows[i].N << ", \"Linf_err\": " << num(rows[i].err, 12)
                << ", \"order\": " << num(rows[i].order, 4) << "}"
                << (i + 1 < rows.size() ? "," : "") << "\n";
        }
        out << "  ]";
    };
    emit("periodic_4th", rep.periodic);
    out << ",\n";
    emit("dirichlet_global", rep.dirichlet);
    out << "\n}\n";
}

} // namespace heat
