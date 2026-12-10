#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
run_acceptance.py - full reproducible acceptance harness.

It (re)generates the parameter files, runs the local C++ high-order solver and
the independent Python fine-grid reference with the SAME parameters, and checks
every acceptance criterion stated for the task:

  A. homogeneous-plate analytical spatial convergence, at least 3rd order
  B. 1D steady dual-material series resistance:
       finite Rc -> temperature jump retained and equal to q*Rc; interface
       flux equals the analytic series solution; flux out of material 1 equals
       flux into material 2; zero-Rc limit -> no jump
  C. transient dual-source (plus single-source and homogeneous) vs independent
       fine grid: peak T difference < 0.2 K, peak position < 2 fine cells,
       cumulative interface heat difference < 0.5 %
  D. 800 000-cell peak RSS <= 176 MiB

No pre-computed temperature field is read; mesh and sources are built from
parameters in cases/manifest.json, and the fine grid is a fresh independent run.

Exit code 0 only if every hard check passes.
"""
import json
import math
import os
import subprocess
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXE = os.path.join(ROOT, "build", "heat_solver.exe")
RES = os.path.join(ROOT, "results")
CASES = os.path.join(ROOT, "cases")

# hard acceptance thresholds from the task
TOL_ORDER = 3.0            # spatial order
TOL_PEAK_T = 0.2           # K
TOL_PEAK_X_CELLS = 2.0     # fine-grid cells
TOL_QIF_REL = 0.005        # 0.5 %
TOL_RSS_MIB = 176.0
TOL_STEADY_REL = 1.0e-6    # steady flux vs analytic
TOL_STEADY_JUMP = 1.0e-6   # K
TOL_BALANCE_REL = 1.0e-5   # subdomain/global energy balance
TRANSIENT_IDS = ["c1_homogeneous_norc", "c4_single_source", "c5_dual_source"]
ALL_CASE_IDS = ["c1_homogeneous_norc", "c2_steady_finite_rc",
                "c3_steady_zero_rc", "c4_single_source", "c5_dual_source"]

checks = []


def record(name, ok, detail):
    checks.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")


def run(cmd):
    print("  $ " + " ".join(cmd))
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if p.returncode != 0:
        sys.stderr.write(p.stdout + p.stderr)
        raise RuntimeError("command failed: " + " ".join(cmd))
    return p


def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def read_profile(path):
    x, T, m = [], [], []
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip() or line.startswith("x_m"):
                continue
            a, b, c = line.strip().split(",")
            x.append(float(a)); T.append(float(b)); m.append(int(c))
    return np.array(x), np.array(T), np.array(m)


def source_peak(x, T, m, cx, half_win):
    """Robust sub-cell peak location for one narrow source.

    Finds the window maximum, grows a contiguous same-material 'peak cap' down
    to the mid level between window min and max, and returns the temperature-
    excess weighted centroid of that cap together with the peak temperature.
    This is well-conditioned for both sharp and broad/flat-topped peaks, unlike
    a single argmax (which is ill-conditioned on a symmetric flat top).
    """
    sel = (x >= cx - half_win) & (x <= cx + half_win)
    xs, Ts, ms = x[sel], T[sel], m[sel]
    ib = int(np.argmax(Ts))
    tmax = float(Ts[ib])
    thr = float(Ts.min()) + 0.5 * (tmax - float(Ts.min()))
    L = R = ib
    while L - 1 >= 0 and ms[L - 1] == ms[ib] and Ts[L - 1] >= thr:
        L -= 1
    while R + 1 < len(Ts) and ms[R + 1] == ms[ib] and Ts[R + 1] >= thr:
        R += 1
    seg_x = xs[L:R + 1]
    w = np.clip(Ts[L:R + 1] - thr, 0.0, None)
    if w.sum() <= 0:
        return float(xs[ib]), tmax
    return float((w * seg_x).sum() / w.sum()), tmax


def main():
    os.makedirs(RES, exist_ok=True)
    if not os.path.exists(EXE):
        print("heat_solver.exe not found; run build.bat first", file=sys.stderr)
        return 2

    # 0. regenerate parameter-driven cases (no stored temperature fields)
    run([sys.executable, os.path.join(ROOT, "tools", "gen_cases.py")])

    # ---- A. analytical spatial convergence on a homogeneous plate ----
    run([EXE, "convergence", "--out", os.path.join(RES, "convergence.json")])
    conv = load(os.path.join(RES, "convergence.json"))
    for key, label in (("periodic_4th", "periodic"), ("dirichlet_global", "Dirichlet")):
        rows = conv[key]
        last_orders = [r["order"] for r in rows if r["order"] > 0]
        errs = [r["Linf_err"] for r in rows]
        ok = (min(last_orders) >= TOL_ORDER and
              all(errs[i + 1] < errs[i] for i in range(len(errs) - 1)))
        record(f"A.convergence_{label}", ok,
               f"orders={[round(o,3) for o in last_orders]} (need >={TOL_ORDER})")

    # ---- B/C. run every local case ----
    for cid in ALL_CASE_IDS:
        cfg = os.path.join(CASES, cid + ".cfg")
        prof = os.path.join(RES, cid + "_profile.csv") if cid in TRANSIENT_IDS else ""
        cmd = [EXE, "run", cfg, "--out-json", os.path.join(RES, cid + "_metrics.json")]
        if prof:
            cmd += ["--out-profile", prof]
        run(cmd)
    run([EXE, "run", os.path.join(CASES, "mem800k.cfg"),
         "--out-json", os.path.join(RES, "mem800k.json")])

    # independent fine-grid reference for the transient cases, fresh run
    run([sys.executable, os.path.join(ROOT, "tools", "ref_fine.py")] + TRANSIENT_IDS)

    # ---- B. steady analytic checks ----
    c2 = load(os.path.join(RES, "c2_steady_finite_rc_metrics.json"))
    an = c2["analytic_steady"]; iface = c2["interface"]
    relq = abs(iface["q_interface_Wm2"] - an["q_an_Wm2"]) / abs(an["q_an_Wm2"])
    record("B2.flux_vs_analytic", relq < TOL_STEADY_REL,
           f"q={iface['q_interface_Wm2']:.6f} analytic={an['q_an_Wm2']:.6f} rel={relq:.2e}")
    jerr = abs(iface["jump_K"] - an["jump_an_K"])
    record("B2.jump_vs_analytic", jerr < TOL_STEADY_JUMP,
           f"jump={iface['jump_K']:.6e} K analytic={an['jump_an_K']:.6e} K diff={jerr:.2e}")
    jqerr = abs(iface["jump_K"] - iface["jump_qRc_K"])
    record("B2.jump_equals_qRc", jqerr < 1e-12 and abs(iface["jump_K"]) > 1e-9,
           f"jump={iface['jump_K']:.6e} q*Rc={iface['jump_qRc_K']:.6e} (jump retained, not erased)")
    cons = abs(iface["q_left_out_Wm2"] - iface["q_right_in_Wm2"])
    record("B2.interface_flux_conserved", cons < 1e-12,
           f"|q_left_out - q_right_in|={cons:.2e} W/m2 (one shared interface flux)")

    c3 = load(os.path.join(RES, "c3_steady_zero_rc_metrics.json"))
    an3 = c3["analytic_steady"]; if3 = c3["interface"]
    relq3 = abs(if3["q_interface_Wm2"] - an3["q_an_Wm2"]) / abs(an3["q_an_Wm2"])
    record("B3.zeroRc_flux_vs_analytic", relq3 < TOL_STEADY_REL,
           f"q={if3['q_interface_Wm2']:.6f} analytic={an3['q_an_Wm2']:.6f} rel={relq3:.2e}")
    record("B3.zeroRc_no_jump", abs(if3["jump_K"]) < 1e-9,
           f"jump={if3['jump_K']:.3e} K with Rc=0")

    # ---- transient subdomain conservation (interface out == other side in) ----
    c5m = load(os.path.join(RES, "c5_dual_source_metrics.json"))
    e = c5m["energy"]; if5 = c5m["interface"]
    dE1 = e["E1_mat1"] - e["E0_mat1"]
    dE2 = e["E1_mat2"] - e["E0_mat2"]
    qif_from_left = e["Q_bndL_in_cum"] + e["Q_source1_cum"] - dE1
    qif_from_right = dE2 - e["Q_bndR_in_cum"] - e["Q_source2_cum"]
    scale_q = max(abs(if5["Q_interface_cum_Jm2"]), 1.0)
    bal1 = abs(qif_from_left - if5["Q_interface_cum_Jm2"]) / scale_q
    bal2 = abs(qif_from_right - if5["Q_interface_cum_Jm2"]) / scale_q
    bal_inout = abs(qif_from_left - qif_from_right) / scale_q
    record("B5.interface_out_equals_in",
           bal1 < TOL_BALANCE_REL and bal2 < TOL_BALANCE_REL and bal_inout < TOL_BALANCE_REL,
           f"Qif reported={if5['Q_interface_cum_Jm2']:.4f}; from mat1={qif_from_left:.4f}, "
           f"from mat2={qif_from_right:.4f} J/m2; rel residuals {bal1:.1e},{bal2:.1e}")
    record("B5.global_energy_balance", c5m["energy"]["balance_rel"] < TOL_BALANCE_REL,
           f"balance_rel={c5m['energy']['balance_rel']:.2e}")

    # ---- C. transient vs independent fine grid ----
    manifest = load(os.path.join(CASES, "manifest.json"))
    mparams = {c["id"]: c for c in manifest["cases"]}
    PEAK_WIN = 0.005  # m, per-source comparison window (excludes interface/boundary)
    for cid in TRANSIENT_IDS:
        coarse = load(os.path.join(RES, cid + "_metrics.json"))
        fine = load(os.path.join(RES, f"ref_{cid}.json"))
        p = mparams[cid]
        xc, Tc, mc = read_profile(os.path.join(RES, cid + "_profile.csv"))
        xf, Tf, mf = read_profile(os.path.join(RES, f"ref_{cid}_profile.csv"))
        dx_fine = fine["dx_m"]
        qC = coarse["interface"]["Q_interface_cum_Jm2"]
        qF = fine["interface"]["Q_interface_cum_Jm2"]
        dQ = abs(qC - qF) / max(abs(qF), 1.0)
        record(f"C.{cid}.interface_heat", dQ < TOL_QIF_REL,
               f"Qif coarse={qC:.4f} fine={qF:.4f} J/m2 rel dQ={dQ:.3e} (limit {TOL_QIF_REL})")
        # whole-field L_inf at coarse cell centers (additional evidence)
        linfty = float(np.max(np.abs(Tc - np.interp(xc, xf, Tf))))
        record(f"C.{cid}.field_Linf", linfty < TOL_PEAK_T,
               f"L_inf={linfty:.3e} K over the whole profile")
        # per-active-source peak comparison with one shared robust estimator
        sources = []
        if p.get("src1_on", 0):
            sources.append(("src1", p["src1_x"]))
        if p.get("src2_on", 0):
            sources.append(("src2", p["src2_x"]))
        for tag, cx in sources:
            x_pc, T_pc = source_peak(xc, Tc, mc, cx, PEAK_WIN)
            x_pf, T_pf = source_peak(xf, Tf, mf, cx, PEAK_WIN)
            dT = abs(T_pc - T_pf)
            dX = abs(x_pc - x_pf) / dx_fine
            record(f"C.{cid}.{tag}.peak_T", dT < TOL_PEAK_T,
                   f"{tag}: dT={dT:.3e} K (limit {TOL_PEAK_T})")
            record(f"C.{cid}.{tag}.peak_position", dX < TOL_PEAK_X_CELLS,
                   f"{tag}: dX={dX:.3f} fine cells (limit {TOL_PEAK_X_CELLS}); "
                   f"x coarse={x_pc:.7f} fine={x_pf:.7f}")

    # ---- D. memory ----
    mem = load(os.path.join(RES, "mem800k.json"))
    record("D.rss_800k", mem["rss_peak_mib"] <= TOL_RSS_MIB,
           f"N={mem['N']} peak RSS={mem['rss_peak_mib']:.1f} MiB (limit {TOL_RSS_MIB})")

    # ---- report ----
    n_fail = sum(1 for _, ok, _ in checks if not ok)
    status = {"passed": n_fail == 0, "n_checks": len(checks), "n_failed": n_fail,
              "checks": [{"name": n, "pass": ok, "detail": d} for n, ok, d in checks]}
    with open(os.path.join(RES, "acceptance_status.json"), "w", newline="\n",
              encoding="utf-8") as f:
        json.dump(status, f, indent=2, ensure_ascii=False)
    with open(os.path.join(RES, "acceptance_report.md"), "w", newline="\n",
              encoding="utf-8") as f:
        f.write("# Acceptance report\n\n")
        f.write(f"Overall: **{'PASS' if n_fail == 0 else 'FAIL'}** "
                f"({len(checks) - n_fail}/{len(checks)} checks)\n\n")
        f.write("| check | result | detail |\n|---|---|---|\n")
        for n, ok, d in checks:
            f.write(f"| {n} | {'PASS' if ok else 'FAIL'} | {d} |\n")
    print(f"\n{len(checks) - n_fail}/{len(checks)} checks passed -> "
          f"{'ALL PASS' if n_fail == 0 else str(n_fail) + ' FAILED'}")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
