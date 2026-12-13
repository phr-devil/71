#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""T-S2 study: shared-history two-world collision LP over C_in and C_out.

Setting
-------
World A is the nominal constant world  u ≡ 10  (s ≡ 0, y ≡ 10, q_unload = 0).
World B shares the initial value u_0 = 10 and is free within the physical box
    0 <= u_n <= F_max ,   |u_{n+1} - u_n| <= L*dt ,
with its history taken over a window of length N_h.

The two worlds are forced to *collide observationally* on n in {0,1,2,3}:
    y_{B,n} = y_{A,n} = 10 ,   y_n = g E_inf u_n + s_{1,n} + s_{2,n}
and we maximise the hidden unloading separation
    q = q_unload(u_B) - q_unload(u_A) = u_{B,0} - u_{B,3}   (u_{B,0} = 10)
whose half is the Le Cam two-point risk lower bound  R = |q| / 2.

State at the window end is split as
    s_{k,0} = c_k^win(u_{-N_h:0}) + r_k^tail
with c^win the window-computed part (starting from s_{k,-N_h} = 0).

  * C_in  (reachable inner set)       : r^tail ≡ 0
  * C_out (certified outer set)       : r^tail in the exact linear envelope
        -alpha_k^{N_h} g E_k (F_max - u_{-N_h}) <= r_k^tail <= alpha_k^{N_h} g E_k u_{-N_h}

The envelope is not a loose over-approximation: with z_{k,n} = s_{k,n} - g E_k u_n
one has z_{k,n+1} = alpha_k z_{k,n} - (1-alpha_k) g E_k u_n, so
[-g E_k F_max, 0] is an invariant and minimal interval for z whenever
u in [0, F_max]; hence r_k^tail = alpha_k^{N_h} s_{k,-N_h} fills exactly that
envelope. `check_envelope()` verifies the invariant directly.

Everything is exact: `Fraction` throughout, exact two-phase simplex.

Output: runs/02_t_s2_multimode/gap_curve.csv (+ lp_detail.json)
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exact_lp import solve_max  # noqa: E402

# ---------------------------------------------------------------------------
# model card
# ---------------------------------------------------------------------------
M = 2
G = Q(1)
E_INF = Q(1)
E = (Q(1), Q(1))
ALPHA = (Q(1, 2), Q(3, 4))
F_MAX = Q(20)
L_DT = Q(8)
U0 = Q(10)
OBS_NODES = (0, 1, 2, 3)
NH_LIST = (2, 4, 8, 16)

RISK_WITNESS = Q(41, 576)
Q_WITNESS = Q(41, 288)
U_B = {(-2): Q(7), (-1): Q(15), 0: Q(10), 1: Q(119, 12), 2: Q(79, 8), 3: Q(2839, 288)}


# ---------------------------------------------------------------------------
# linear forms: dict {var_name: coef}, key None holds the constant
# ---------------------------------------------------------------------------
def lin(const=0, **kw):
    d = {k: Q(v) for k, v in kw.items() if Q(v) != 0}
    if Q(const) != 0:
        d[None] = Q(const)
    return d


def ladd(a, b):
    z = dict(a)
    for k, v in b.items():
        z[k] = z.get(k, Q(0)) + v
    return {k: v for k, v in z.items() if v != 0}


def lscale(a, s):
    s = Q(s)
    if s == 0:
        return {}
    return {k: v * s for k, v in a.items()}


def lsub(a, b):
    return ladd(a, lscale(b, -1))


# ---------------------------------------------------------------------------
# LP construction
# ---------------------------------------------------------------------------
def build_lp(nh, outer):
    """Return (prob_kwargs, meta) for the two-world collision LP."""
    names = [f"u_{-m}" for m in range(nh, 0, -1)]      # u_{-nh} ... u_{-1}
    names += ["u_1", "u_2", "u_3"]
    if outer:
        names += ["r_1", "r_2"]
    index = {nm: i for i, nm in enumerate(names)}
    nv = len(names)

    # ---- s_{k,0} = c_k^win + r_k^tail
    s0 = []
    for k in range(M):
        a = ALPHA[k]
        win = {None: U0}                              # the +u_0 term contributes U0
        for m in range(1, nh + 1):
            c = (a ** m - a ** (m - 1)) if m < nh else -(a ** (nh - 1))
            if c:
                win[f"u_{-m}"] = c
        if outer:
            win = ladd(win, {f"r_{k+1}": Q(1)})
        s0.append(win)

    def uf(nm):
        """linear form of node nm; nm == 0 means the fixed value U0."""
        return {None: U0} if nm == 0 else {f"u_{nm}": Q(1)}

    # ---- forward state chain and observations y_0..y_3
    s = list(s0)
    y = {0: ladd(ladd({None: U0}, s[0]), s[1])}
    for n in (1, 2, 3):
        dn = lsub(uf(n), uf(n - 1))
        s = [ladd(lscale(s[k], ALPHA[k]), lscale(dn, G * E[k])) for k in range(M)]
        y[n] = ladd(ladd(uf(n), s[0]), s[1])

    # ---- collision rows  y_n - U0 = 0
    A_eq, b_eq = [], []
    for n in OBS_NODES:
        form = lsub(y[n], {None: U0})
        A_eq.append([form.get(nm, Q(0)) for nm in names])
        b_eq.append(-form.get(None, Q(0)))

    # ---- inequality rows
    A_ub, b_ub = [], []

    def add_le(coefs, rhs):
        row = [Q(0)] * nv
        for nm, c in coefs.items():
            if nm is not None:
                row[index[nm]] = Q(c)
        A_ub.append(row)
        b_ub.append(Q(rhs) - Q(coefs.get(None, Q(0))))

    def add_ge(coefs, rhs):
        neg = {k: -v for k, v in coefs.items()}
        add_le(neg, -Q(rhs))

    # consecutive-step bounds along -nh ... -1, 0, 1, 2, 3
    chain = list(range(-nh, 4))
    for n1, n2 in zip(chain, chain[1:]):
        d = lsub(uf(n1), uf(n2))
        add_le(d, L_DT)
        add_ge(d, -L_DT)

    # tail envelope (exact reachable range of the propagated residual)
    if outer:
        an = {k: ALPHA[k] ** nh for k in range(M)}
        tail_var = f"u_{-nh}"
        for k in range(M):
            # r_k <= an_k * u_{-nh}          ->  r_k - an_k u_{-nh} <= 0
            add_le({f"r_{k+1}": Q(1), tail_var: -an[k]}, Q(0))
            # r_k >= -an_k (F_max - u_{-nh})  ->  -r_k + an_k u_{-nh} <= an_k F_max
            add_le({f"r_{k+1}": Q(-1), tail_var: an[k]}, an[k] * F_MAX)

    lo = [Q(0)] * nv
    hi = [F_MAX] * nv
    if outer:
        for nm in ("r_1", "r_2"):
            lo[index[nm]] = None
            hi[index[nm]] = None

    c = [Q(0)] * nv
    c[index["u_3"]] = Q(-1)                            # maximise U0 - u_3

    prob = dict(c=c, A_eq=A_eq, b_eq=b_eq, A_ub=A_ub, b_ub=b_ub, lo=lo, hi=hi)
    return prob, dict(names=names, index=index, s0=s0, y=y, nh=nh, outer=outer)


# ---------------------------------------------------------------------------
# independent re-simulation of an LP vertex
# ---------------------------------------------------------------------------
def resim(nh, x, meta):
    """Rebuild u from the LP vertex and forward-simulate the true model."""
    idx = meta["index"]
    u = {}
    for m in range(nh, 0, -1):
        u[-m] = x[idx[f"u_{-m}"]]
    u[0] = U0
    for n in (1, 2, 3):
        u[n] = x[idx[f"u_{n}"]]
    s = [Q(0), Q(0)]
    err = []
    for n in range(-nh, 4):
        if n >= 0:
            err.append(G * E_INF * u[n] + s[0] + s[1] - U0)
        if n + 1 in u:
            s = [ALPHA[k] * s[k] + G * E[k] * (u[n + 1] - u[n]) for k in range(M)]
    steps = [abs(u[n + 1] - u[n]) for n in range(-nh, 3)]
    box = max(max(Q(0) - v, v - F_MAX) for v in u.values())
    return u, err, max(steps), box


def resim_outer(nh, x, meta):
    """Certify the C_out vertex: the residual must be *realisable* by an actual
    bounded pre-history, and the resulting state must still collide exactly.

    r_k = alpha_k^{nh} * s_{k,-nh}   =>   s_{k,-nh} = r_k / alpha_k^{nh}
    must lie in the invariant range  [-gE_k(F_max - u_{-nh}), gE_k u_{-nh}].
    This is what upgrades "LP optimum" into "physically attainable witness".
    """
    idx = meta["index"]
    u = {-m: x[idx[f"u_{-m}"]] for m in range(nh, 0, -1)}
    u[0] = U0
    for n in (1, 2, 3):
        u[n] = x[idx[f"u_{n}"]]
    s = [Q(0), Q(0)]
    for n in range(-nh, 0):
        s = [ALPHA[k] * s[k] + G * E[k] * (u[n + 1] - u[n]) for k in range(M)]
    s0 = [s[k] + x[idx[f"r_{k+1}"]] for k in range(M)]

    # realisability of the implied pre-window state
    pre = [x[idx[f"r_{k+1}"]] / (ALPHA[k] ** nh) for k in range(M)]
    realisable = all(
        -G * E[k] * (F_MAX - u[-nh]) <= pre[k] <= G * E[k] * u[-nh]
        for k in range(M)
    )

    # forward collision from the residual-corrected state
    err = [G * E_INF * u[0] + s0[0] + s0[1] - U0]
    st = list(s0)
    for n in (1, 2, 3):
        st = [ALPHA[k] * st[k] + G * E[k] * (u[n] - u[n - 1]) for k in range(M)]
        err.append(G * E_INF * u[n] + st[0] + st[1] - U0)
    return u, err, realisable, pre


def check_envelope(trials=400, seed=20261212):
    """Verify the invariant  z_{k,n} = s_{k,n} - g E_k u_n ∈ [-g E_k F_max, 0].

    This is what makes the C_out envelope exact rather than merely outer.
    """
    rng = random.Random(seed)
    viol = 0
    tight_lo = {0: Q(0), 1: Q(0)}   # how close we ever got to the lower end
    tight_hi = {0: Q(0), 1: Q(0)}
    for _ in range(trials):
        u = Q(rng.randrange(0, 21))
        s = [Q(0), Q(0)]
        for _step in range(80):
            step = Q(rng.randrange(-8, 9))
            nu = min(max(u + step, Q(0)), F_MAX)
            step = nu - u
            u = nu
            s = [ALPHA[k] * s[k] + G * E[k] * step for k in range(M)]
            for k in range(M):
                z = s[k] - G * E[k] * u
                lo, hi = -G * E[k] * F_MAX, Q(0)
                if not (lo <= z <= hi):
                    viol += 1
                tight_lo[k] = min(tight_lo[k], z - lo)
                tight_hi[k] = max(tight_hi[k], z - hi)
    return {"trials": trials, "violations": viol,
            "min_slack_lo": {str(k): str(v) for k, v in tight_lo.items()},
            "max_slack_hi": {str(k): str(v) for k, v in tight_hi.items()}}


# ---------------------------------------------------------------------------
# main sweep
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="runs/02_t_s2_multimode")
    args = ap.parse_args(argv)

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    env = check_envelope()
    print("=== 包络不变集自检: z_{k,n} = s_{k,n} - gE_k u_n ∈ [-gE_k F_max, 0] ===")
    print(f"  trials={env['trials']}  violations={env['violations']}  "
          f"min_slack_lo={env['min_slack_lo']}  max_slack_hi={env['max_slack_hi']}")

    rows = []
    detail = {"model": {"F_max": str(F_MAX), "L_dt": str(L_DT), "u_0": str(U0),
                        "alpha": [str(a) for a in ALPHA], "g": str(G),
                        "E": [str(e) for e in E], "E_inf": str(E_INF)},
              "envelope_invariant": env, "sweep": []}

    print("\n=== 双世界碰撞 LP: C_in vs C_out ===")
    print(f"{'N_h':>4} | {'OPT_in(q)':>16} {'R_in':>14} | {'OPT_out(q)':>16} "
          f"{'R_out':>14} | {'gap(R)':>14} {'gap/a2^Nh':>14}")
    print("-" * 118)

    for nh in NH_LIST:
        rec = {"N_h": nh}
        for tag, outer in (("in", False), ("out", True)):
            prob, meta = build_lp(nh, outer)
            r = solve_max(**prob)
            if r["status"] != "optimal":
                raise SystemExit(f"LP({tag}, N_h={nh}) status={r['status']}"
                                 f" detail={r['detail']}")
            x = r["x"]
            idx = meta["index"]
            q = U0 - x[idx["u_3"]]
            rec[f"q_{tag}"] = q
            rec[f"R_{tag}"] = abs(q) / 2
            rec[f"u_{tag}"] = {nm: x[idx[nm]] for nm in meta["names"]}
            if outer:
                u_sim, err, realisable, pre = resim_outer(nh, x, meta)
                rec["resim_out"] = {"err": max(abs(v) for v in err),
                                    "realisable": realisable,
                                    "pre": pre, "u": u_sim}
            else:
                u_sim, err, maxstep, boxviol = resim(nh, x, meta)
                rec["resim_in"] = {"err": max(abs(v) for v in err),
                                   "maxstep": maxstep, "boxviol": boxviol,
                                   "u": u_sim}

        gap = rec["R_out"] - rec["R_in"]
        rec["gap_R"] = gap
        rec["gap_q"] = rec["q_out"] - rec["q_in"]
        rec["gap_over_a2"] = gap / (ALPHA[1] ** nh)
        rows.append(rec)

        print(f"{nh:>4} | {str(rec['q_in']):>16} {str(rec['R_in']):>14} | "
              f"{str(rec['q_out']):>16} {str(rec['R_out']):>14} | "
              f"{str(gap):>14} {str(rec['gap_over_a2']):>14}")

        detail["sweep"].append({
            "N_h": nh,
            "OPT_in_q": str(rec["q_in"]), "OPT_in_risk": str(rec["R_in"]),
            "OPT_out_q": str(rec["q_out"]), "OPT_out_risk": str(rec["R_out"]),
            "gap_risk": str(gap), "gap_over_alpha2_pow_Nh": str(rec["gap_over_a2"]),
            "gap_over_alpha1_pow_Nh": str(gap / (ALPHA[0] ** nh)),
            "opt_u_in": {k: str(v) for k, v in rec["u_in"].items()},
            "opt_u_out": {k: str(v) for k, v in rec["u_out"].items()},
            "resim_in_collision_err": str(rec["resim_in"]["err"]),
            "resim_out_collision_err": str(rec["resim_out"]["err"]),
            "resim_out_realisable": rec["resim_out"]["realisable"],
            "resim_out_pre_window_state": [str(v) for v in rec["resim_out"]["pre"]],
            "resim_in_max_step": str(rec["resim_in"]["maxstep"]),
            "resim_in_box_violation": str(rec["resim_in"]["boxviol"]),
        })

    csv_path = out / "gap_curve.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["N_h", "OPT_in_q", "OPT_in_risk", "OPT_out_q", "OPT_out_risk",
                    "gap_q", "gap_risk", "OPT_in_risk_dec", "OPT_out_risk_dec",
                    "gap_risk_dec", "gap_over_alpha2_pow_Nh_dec",
                    "gap_over_alpha1_pow_Nh_dec"])
        for rec in rows:
            w.writerow([
                rec["N_h"], str(rec["q_in"]), str(rec["R_in"]),
                str(rec["q_out"]), str(rec["R_out"]),
                str(rec["gap_q"]), str(rec["gap_R"]),
                f"{float(rec['R_in']):.12f}", f"{float(rec['R_out']):.12f}",
                f"{float(rec['gap_R']):.12f}", f"{float(rec['gap_over_a2']):.12f}",
                f"{float(rec['gap_R'] / (ALPHA[0] ** rec['N_h'])):.12f}",
            ])
    print(f"\nCSV -> {csv_path}")

    print("\n=== 断言 ===")
    checks = []

    def ck(cid, desc, cond, ev=""):
        checks.append({"id": cid, "desc": desc, "evidence": str(ev),
                       "status": "PASS" if cond else "FAIL"})
        print(f"{cid:<10} {'PASS' if cond else 'FAIL':<5} {desc:<62} [{ev}]")

    for rec in rows:
        ck(f"A{rec['N_h']}-1", f"N_h={rec['N_h']}: OPT_in <= OPT_out",
           rec["R_in"] <= rec["R_out"], f"{rec['R_in']} <= {rec['R_out']}")
    for rec in rows:
        ck(f"A{rec['N_h']}-2", f"N_h={rec['N_h']}: OPT_in >= 41/576",
           rec["R_in"] >= RISK_WITNESS, str(rec["R_in"]))
    ck("B1", "N_h=2: OPT_in == 41/576 exactly (T-S2 witness is LP-optimal)",
       rows[0]["R_in"] == RISK_WITNESS, str(rows[0]["R_in"]))
    ck("B2", "N_h=2: the C_in vertex reproduces u_B componentwise",
       all(rows[0]["u_in"][f"u_{-m}"] == U_B[-m] for m in (1, 2))
       and all(rows[0]["u_in"][f"u_{n}"] == U_B[n] for n in (1, 2, 3)),
       str({k: str(v) for k, v in rows[0]["u_in"].items()}))
    ck("B3", "every C_in vertex re-simulates to an exact collision (max|y-10| == 0)",
       all(rec["resim_in"]["err"] == 0 for rec in rows),
       str([str(rec["resim_in"]["err"]) for rec in rows]))
    ck("B4", "every LP vertex is physically admissible (box + step bound)",
       all(rec["resim_in"]["boxviol"] <= 0 and rec["resim_in"]["maxstep"] <= L_DT
           for rec in rows),
       str([f"{rec['resim_in']['maxstep']}" for rec in rows]))
    ck("B8", "every C_out vertex is realisable by a bounded pre-history and still "
             "collides exactly",
       all(rec["resim_out"]["realisable"] and rec["resim_out"]["err"] == 0
           for rec in rows),
       str([(r["resim_out"]["realisable"], str(r["resim_out"]["err"])) for r in rows]))
    ck("B5", "gap strictly decreasing in N_h",
       all(rows[i + 1]["gap_R"] < rows[i]["gap_R"] for i in range(len(rows) - 1)),
       " > ".join(str(r["gap_R"]) for r in rows))
    ck("B6", "gap = O(alpha_2^{N_h}): gap/alpha_2^{N_h} is non-increasing",
       all(rows[i + 1]["gap_over_a2"] <= rows[i]["gap_over_a2"]
           for i in range(len(rows) - 1)),
       " > ".join(f"{float(r['gap_over_a2']):.4f}" for r in rows))
    sharp = [r["gap_R"] / (ALPHA[0] ** r["N_h"]) for r in rows[1:]]
    ck("B7", "sharp rate: gap/alpha_1^{N_h} is constant for N_h>=4, so the gap "
             "decays exactly like alpha_1^{N_h}=2^{-N_h}",
       all(abs(v - sharp[0]) == 0 for v in sharp),
       " = ".join(str(v) for v in sharp))

    n_fail = sum(1 for c in checks if c["status"] == "FAIL")
    print(f"\n结论: {len(checks) - n_fail}/{len(checks)} 项通过"
          f"（{'ALL PASS' if n_fail == 0 else str(n_fail) + ' FAIL'}）")

    detail["checks"] = checks
    detail["n_failed"] = n_fail
    detail["all_passed"] = n_fail == 0
    jp = out / "lp_detail.json"
    jp.write_text(json.dumps(detail, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"JSON -> {jp}")

    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
