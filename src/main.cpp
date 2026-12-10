#include "heat_solver.hpp"

#include <cstdio>
#include <exception>
#include <string>

using namespace heat;

static void usage() {
    std::printf(
        "heat_solver - 1D dual-material transient heat conduction (high-order FV + RK4)\n"
        "usage:\n"
        "  heat_solver run <case.cfg> [--out-json path] [--out-profile path] [--max-steps N]\n"
        "      run one case; mesh and heat sources are generated from the cfg parameters\n"
        "  heat_solver convergence [--out path]\n"
        "      homogeneous-plate analytical convergence self-test (periodic + Dirichlet)\n"
        "  heat_solver version\n");
}

int main(int argc, char** argv) {
    if (argc < 2) { usage(); return 1; }
    std::string cmd = argv[1];
    try {
        if (cmd == "run") {
            if (argc < 3) { usage(); return 1; }
            CaseConfig cfg = loadConfig(argv[2]);
            std::string outJson = cfg.out_json;
            std::string outProf = cfg.out_profile;
            for (int i = 3; i < argc; ++i) {
                std::string a = argv[i];
                if (a == "--out-json" && i + 1 < argc) outJson = argv[++i];
                else if (a == "--out-profile" && i + 1 < argc) outProf = argv[++i];
                else if (a == "--max-steps" && i + 1 < argc) cfg.max_steps = std::stoll(argv[++i]);
                else { std::fprintf(stderr, "unknown option: %s\n", a.c_str()); return 1; }
            }
            RunResult r = runCase(cfg, !outProf.empty());
            if (!outJson.empty()) writeMetricsJson(r, outJson);
            if (!outProf.empty()) writeProfileCsv(r, outProf);
            std::printf("[%s] N=%d steps=%lld dt=%.3e peak_rss=%.1f MiB wall=%.2fs\n",
                        cfg.id.c_str(), r.N, r.steps, r.dt, r.rss_peak_mib, r.wall_seconds);
            if (cfg.mode == "steady") {
                std::printf("  q_int=%.6f W/m^2  jump=%.6f K (q*Rc=%.6f K)\n",
                            r.q_interface, r.jump_K, r.jump_qRc_K);
                if (r.analytic_valid)
                    std::printf("  analytic: q=%.6f W/m^2 jump=%.6f K\n", r.q_an, r.jump_an);
            } else {
                std::printf("  q_int=%.6f W/m^2  Q_int_cum=%.6f J/m^2  Ebal_rel=%.3e\n",
                            r.q_interface, r.Q_interface_cum, r.energy_balance_rel);
                for (const auto& p : r.peaks)
                    std::printf("  peak[%s] T=%.6f K x=%.6f m (cell %d)\n",
                                p.tag.c_str(), p.T, p.x, p.cell);
            }
            return 0;
        }
        if (cmd == "convergence") {
            std::string out;
            for (int i = 2; i < argc; ++i) {
                std::string a = argv[i];
                if (a == "--out" && i + 1 < argc) out = argv[++i];
                else { std::fprintf(stderr, "unknown option: %s\n", a.c_str()); return 1; }
            }
            ConvReport rep = runConvergence();
            std::printf("homogeneous plate analytical convergence (Linf at t=0.05)\n");
            std::printf("%8s %14s %8s | %14s %8s\n", "N", "periodic_err", "order",
                        "dirichlet_err", "order");
            for (size_t i = 0; i < rep.periodic.size(); ++i) {
                std::printf("%8d %14.6e %8.3f | %14.6e %8.3f\n",
                            rep.periodic[i].N, rep.periodic[i].err, rep.periodic[i].order,
                            rep.dirichlet[i].err, rep.dirichlet[i].order);
            }
            if (!out.empty()) writeConvergenceJson(rep, out);
            return 0;
        }
        if (cmd == "version") {
            std::printf("heat_solver 1.0 (ho4 conservative FV, RK4, contact-resistance interface)\n");
            return 0;
        }
        usage();
        return 1;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 2;
    }
}
