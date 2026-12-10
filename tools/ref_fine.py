#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ref_fine.py - INDEPENDENT fine-grid reference solution.

A from-scratch Python implementation deliberately different from the C++
production solver:

  * cell-centered second-order conservative finite volume (not the C++ 4th-order
    face-flux scheme),
  * backward-Euler time integration with a hand-written Thomas (TDMA) solver
    (not the C++ explicit RK4),
  * the same physical contact-resistance interface, built from the series of
    the two half-cell conduction resistances and Rc. One interface conductance
    is shared by the two adjacent cells, so the flux leaving one material is
    exactly the flux entering the other.

Mesh and narrow heat sources are regenerated from the same parameters in
cases/manifest.json (no temperature field is read). It writes
results/ref_<id>.json and results/ref_<id>_profile.csv.

Usage:
  python tools\\ref_fine.py c4_single_source [c5_dual_source ...]
"""
import json
import math
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def build_model(p, n_each):
    N1 = N2 = n_each
    N = N1 + N2
    dx1 = p["L1"] / N1
    dx2 = p["L2"] / N2
    xc, k, rc, w, mat = [], [], [], [], []
    for i in range(N):
        if i < N1:
            xc.append((i + 0.5) * dx1)
            k.append(p["k1"]); rc.append(p["rho1"] * p["cp1"]); w.append(dx1); mat.append(1)
        else:
            j = i - N1
            xc.append(p["L1"] + (j + 0.5) * dx2)
            k.append(p["k2"]); rc.append(p["rho2"] * p["cp2"]); w.append(dx2); mat.append(2)
    qsrc = [0.0] * N

    def bump(cx, half, Q):
        for i in range(N):
            d = xc[i] - cx
            if abs(d) <= half:
                u = math.pi * d / half
                qsrc[i] += Q / (2.0 * half) * math.cos(u) * math.cos(u)

    if p.get("src1_on", 0):
        bump(p["src1_x"], p["src1_w"], p["src1_Q"])
    if p.get("src2_on", 0):
        bump(p["src2_x"], p["src2_w"], p["src2_Q"])

    # face conductances g[f] for f=1..N-1 (face between cell f-1 and f)
    g = [0.0] * (N + 1)
    for f in range(1, N):
        if f == N1:
            g[f] = 1.0 / (dx1 / (2.0 * p["k1"]) + p["Rc"] + dx2 / (2.0 * p["k2"]))
        else:
            g[f] = 1.0 / (w[f - 1] / (2.0 * k[f - 1]) + w[f] / (2.0 * k[f]))
    gbcL = 1.0 / (dx1 / (2.0 * p["k1"]))
    gbcR = 1.0 / (dx2 / (2.0 * p["k2"]))
    return dict(N=N, N1=N1, N2=N2, dx1=dx1, dx2=dx2, xc=xc, k=k, rc=rc, w=w,
                mat=mat, qsrc=qsrc, g=g, gbcL=gbcL, gbcR=gbcR)


def solve(p, n_each, dt):
    m = build_model(p, n_each)
    N, N1 = m["N"], m["N1"]
    rc, w, g = m["rc"], m["w"], m["g"]
    gbcL, gbcR = m["gbcL"], m["gbcR"]
    qsrc = m["qsrc"]
    T = [p["T0"]] * N

    # Constant implicit-Euler matrix in energy (per-unit-area) form:
    #   w_i rc_i (Tnew-Told)/dt = G_L(T_{i-1}-T_i)+G_R(T_{i+1}-T_i)+q_i w_i
    a = [0.0] * N   # sub-diagonal coefficient
    b = [0.0] * N   # diagonal
    c = [0.0] * N   # super-diagonal coefficient
    for i in range(N):
        GL = g[i] if i > 0 else gbcL
        GR = g[i + 1] if i < N - 1 else gbcR
        s = dt / (w[i] * rc[i])
        a[i] = -s * GL if i > 0 else 0.0
        c[i] = -s * GR if i < N - 1 else 0.0
        b[i] = 1.0 + s * (GL + GR)

    # Thomas forward elimination coefficients (matrix is time-independent)
    cp = [0.0] * N
    den = [0.0] * N
    cp[0] = c[0] / b[0]
    for i in range(1, N):
        den[i] = b[i] - a[i] * (cp[i - 1] if i > 0 else 0.0)
        cp[i] = (c[i] / den[i]) if i < N - 1 else 0.0

    steps = int(round(p["t_end"] / dt))
    dp = [0.0] * N
    Qint_cum = 0.0
    Qbnd_cum = 0.0
    TbL, TbR = p["TbL"], p["TbR"]
    for _ in range(steps):
        # right-hand side (energy form, per unit area)
        dp[0] = (T[0] + dt * qsrc[0] / rc[0] + dt * gbcL * TbL / (w[0] * rc[0])) / b[0]
        for i in range(1, N):
            d = T[i] + dt * qsrc[i] / rc[i]
            if i == N - 1:
                d += dt * gbcR * TbR / (w[i] * rc[i])
            dp[i] = (d - a[i] * dp[i - 1]) / den[i]
        Tn = [0.0] * N
        Tn[N - 1] = dp[N - 1]
        for i in range(N - 2, -1, -1):
            Tn[i] = dp[i] - cp[i] * Tn[i + 1]
        # interface and boundary fluxes at the new state (+x directed)
        qint = g[N1] * (Tn[N1 - 1] - Tn[N1])
        fL = -gbcL * (Tn[0] - TbL)
        fR = -gbcR * (TbR - Tn[N - 1])
        Qint_cum += dt * qint
        Qbnd_cum += dt * (fL - fR)   # net boundary heat into the domain
        T = Tn

    # diagnostics
    qint = g[N1] * (T[N1 - 1] - T[N1])
    TiL = T[N1 - 1] - qint * m["dx1"] / (2.0 * p["k1"])
    TiR = T[N1] + qint * m["dx2"] / (2.0 * p["k2"])
    E0 = sum(rc[i] * p["T0"] * w[i] for i in range(N))
    E1 = sum(rc[i] * T[i] * w[i] for i in range(N))
    Qsrc = sum(qsrc[i] * w[i] for i in range(N)) * (steps * dt)
    scale = max(abs(E1 - E0), abs(Qsrc + Qbnd_cum), 1.0)
    balance_rel = abs((E1 - E0) - (Qsrc + Qbnd_cum)) / scale

    # global peak with sub-cell parabolic interpolation
    best = max(range(N), key=lambda i: T[i])
    Tp, xp, cell = T[best], m["xc"][best], best
    if 0 < best < N - 1 and m["mat"][best - 1] == m["mat"][best] == m["mat"][best + 1]:
        xa, xb, xc0 = m["xc"][best - 1], m["xc"][best], m["xc"][best + 1]
        ya, yb, yc = T[best - 1], T[best], T[best + 1]
        dd = (xa - xb) * (xa - xc0) * (xb - xc0)
        A = (xc0 * (yb - ya) + xb * (ya - yc) + xa * (yc - yb)) / dd
        B = (xc0 * xc0 * (ya - yb) + xb * xb * (yc - ya) + xa * xa * (yb - yc)) / dd
        if A < 0.0:
            xv = -B / (2.0 * A)
            if xa < xv < xc0:
                xp = xv
                Tp = A * xv * xv + B * xv + (yb - A * xb * xb - B * xb)
    return dict(m=m, T=T, dt=dt, steps=steps, qint=qint, Qint_cum=Qint_cum,
                TiL=TiL, TiR=TiR, jump=TiL - TiR, jump_qRc=qint * p["Rc"],
                balance_rel=balance_rel, peak_T=Tp, peak_x=xp, peak_cell=cell)


def main(ids):
    with open(os.path.join(ROOT, "cases", "manifest.json"), encoding="utf-8") as f:
        manifest = json.load(f)
    fine = manifest["fine_reference"]
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    params = {c["id"]: c for c in manifest["cases"]}
    for cid in ids:
        p = params[cid]
        t0 = time.time()
        r = solve(p, fine["n_each"], fine["dt"])
        out = {
            "id": cid,
            "reference": "python_fv2_backward_euler_tdma",
            "N": r["m"]["N"], "N1": r["m"]["N1"], "N2": r["m"]["N2"],
            "dx_m": r["m"]["dx1"],
            "dt_s": r["dt"], "steps": r["steps"],
            "t_end_s": r["steps"] * r["dt"],
            "wall_seconds": round(time.time() - t0, 4),
            "peak_global": {"T_K": r["peak_T"], "x_m": r["peak_x"], "cell": r["peak_cell"]},
            "interface": {
                "q_interface_Wm2": r["qint"],
                "Q_interface_cum_Jm2": r["Qint_cum"],
                "T_int_left_K": r["TiL"], "T_int_right_K": r["TiR"],
                "jump_K": r["jump"], "jump_qRc_K": r["jump_qRc"],
            },
            "energy": {"balance_rel": r["balance_rel"]},
        }
        jpath = os.path.join(ROOT, "results", f"ref_{cid}.json")
        with open(jpath, "w", newline="\n", encoding="utf-8") as f:
            json.dump(out, f, indent=2)
        cpath = os.path.join(ROOT, "results", f"ref_{cid}_profile.csv")
        with open(cpath, "w", newline="\n", encoding="utf-8") as f:
            f.write(f"# id={cid} reference N={r['m']['N']} dt={r['dt']}\n")
            f.write("x_m,T_K,material\n")
            for i in range(r["m"]["N"]):
                f.write(f"{r['m']['xc'][i]:.15g},{r['T'][i]:.15g},{r['m']['mat'][i]}\n")
        print(f"[ref {cid}] N={r['m']['N']} steps={r['steps']} "
              f"peak T={r['peak_T']:.6f} K x={r['peak_x']:.7f} m "
              f"Qint={r['Qint_cum']:.4f} J/m2 wall={out['wall_seconds']}s")


if __name__ == "__main__":
    targets = sys.argv[1:] or ["c4_single_source", "c5_dual_source", "c1_homogeneous_norc"]
    main(targets)
