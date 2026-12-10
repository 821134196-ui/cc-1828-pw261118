#pragma once
// 1D transient dual-material heat conduction solver.
// High-order (interior 4th-order conservative finite-volume, RK4 in time)
// with an explicit contact-resistance interface that is strictly conservative:
// one shared face flux is used on both sides, so heat leaving one material
// equals heat entering the other, and the temperature jump q*Rc is retained.
#include <string>
#include <vector>
#include <cstdint>

namespace heat {

struct CaseConfig {
    std::string id = "case";
    std::string mode = "transient";   // "transient" | "steady"

    double L1 = 0.02;                 // thickness of material 1 [m]
    double L2 = 0.02;                 // thickness of material 2 [m]
    double k1 = 40.0;                 // conductivity material 1 [W/(m K)]
    double rho1 = 7800.0;             // density material 1 [kg/m^3]
    double cp1 = 450.0;               // specific heat material 1 [J/(kg K)]
    double k2 = 15.0;
    double rho2 = 2700.0;
    double cp2 = 900.0;
    double Rc = 2.0e-4;               // area-specific contact resistance [m^2 K/W]

    double T0 = 300.0;                // uniform initial temperature [K]
    double TbL = 300.0;               // Dirichlet boundary temperatures [K]
    double TbR = 300.0;

    int src1_on = 1;
    double src1_x = 0.008;            // narrow source 1 center [m]
    double src1_w = 0.002;            // half-width [m]
    double src1_Q = 300.0;            // integrated strength per unit area [W/m^2]
    int src2_on = 1;
    double src2_x = 0.032;
    double src2_w = 0.002;
    double src2_Q = 300.0;

    int n1 = 160;                     // cells per material
    int n2 = 160;
    double t_end = 120.0;             // [s]
    double cfl = 0.4;                 // dt = cfl * min(dx)^2 / max(alpha)
    double dt = 0.0;                  // 0 => automatic
    long long max_steps = 0;          // 0 => run to t_end (used by the RSS probe)

    std::string out_json;
    std::string out_profile;
};

struct PeakInfo {
    std::string tag;                  // "global", "src1", "src2"
    double T = 0.0;                   // parabolic vertex temperature [K]
    double x = 0.0;                   // parabolic vertex position [m]
    int cell = -1;
};

struct RunResult {
    CaseConfig cfg;
    int N = 0, N1 = 0, N2 = 0;
    double dx1 = 0.0, dx2 = 0.0;
    double dt = 0.0;
    long long steps = 0;
    double t_end = 0.0;
    double wall_seconds = 0.0;

    double rss_peak_mib = 0.0;
    double rss_now_mib = 0.0;

    std::vector<PeakInfo> peaks;
    double T_int_left = 0.0;          // reconstructed interface-plane temperatures [K]
    double T_int_right = 0.0;
    double jump_K = 0.0;
    double jump_qRc_K = 0.0;
    double q_interface = 0.0;         // shared interface flux [W/m^2]
    double Q_interface_cum = 0.0;     // cumulative interface heat per unit area [J/m^2]
    double q_left_out = 0.0;          // final-time shared flux, reported from each side
    double q_right_in = 0.0;

    double energy0 = 0.0, energy1 = 0.0;
    double energy0_1 = 0.0, energy1_1 = 0.0;   // material-1 subdomain energy
    double energy0_2 = 0.0, energy1_2 = 0.0;   // material-2 subdomain energy
    double Q_source_cum = 0.0;
    double Q_source1_cum = 0.0, Q_source2_cum = 0.0;
    double Q_bnd_in_cum = 0.0;
    double Q_bndL_in_cum = 0.0, Q_bndR_in_cum = 0.0;   // split boundary inflow
    double energy_balance_rel = 0.0;

    // analytic 1D steady series solution (filled in steady mode)
    bool analytic_valid = false;
    double Rtot_an = 0.0, q_an = 0.0;
    double TiL_an = 0.0, TiR_an = 0.0, jump_an = 0.0;

    std::vector<double> xc;           // final profile (only kept when requested)
    std::vector<double> T;
    std::vector<int> material;
};

CaseConfig loadConfig(const std::string& path);
RunResult runCase(const CaseConfig& cfg, bool keep_profile);
void writeMetricsJson(const RunResult& r, const std::string& path);
void writeProfileCsv(const RunResult& r, const std::string& path);

struct ConvRow {
    int N = 0;
    double err = 0.0;
    double order = 0.0;     // observed order vs previous row
};
struct ConvReport {
    std::vector<ConvRow> periodic;    // homogeneous periodic plate, 4th order interior
    std::vector<ConvRow> dirichlet;   // homogeneous Dirichlet plate, global order >= 3
};
ConvReport runConvergence();
void writeConvergenceJson(const ConvReport& rep, const std::string& path);

double currentRssMiB();
double peakRssMiB();

} // namespace heat
