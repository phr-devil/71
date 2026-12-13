#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""T-S2 verification: differential-driven generalised Maxwell (ZOH) with
equilibrium-modulus feedthrough.

Model card (exact, taken verbatim from the delivered parameter block)
--------------------------------------------------------------------
  parameters : M=2, g=1, E_inf=1, E_1=E_2=1, alpha_1=1/2, alpha_2=3/4,
               F_max=20, L*dt=8, u_0=10, delta=0
  states     : k = 1,2 ;  n = -2,-1,0,1,2
               s_{k,-2} = 0                                    (prescribed)
               s_{k,n+1} = alpha_k s_{k,n} + g E_k (u_{n+1} - u_n)   (ZOH difference)
  observation: y_n = g E_inf u_n + s_{1,n} + s_{2,n}                (feedthrough D=1)
  timing     : u_{n+1} enters s_{k,n+1} and y_{n+1} in the same slot, so u_3 is
               visible inside the observation window (no null-space leak).
  task       : q_unload(u) = u_0 - u_3
               R = |q_unload(u_B) - q_unload(u_A)| / 2

History window n in {-2,-1,0}; observation window n in {0,1,2,3}.

Every assertion below is exact (zero tolerance, `fractions.Fraction` only).
Stdlib only: fractions + hashlib.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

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
DELTA = Q(0)

HIST_NODES = (-2, -1, 0)
OBS_NODES = (0, 1, 2, 3)
ALL_NODES = (-2, -1, 0, 1, 2, 3)

U_A = tuple(Q(10) for _ in ALL_NODES)
U_B = (Q(7), Q(15), Q(10), Q(119, 12), Q(79, 8), Q(2839, 288))

# expected exact targets
EXPECTED_CB = (Q(-1), Q(1))
EXPECTED_RISK = Q(41, 576)
EXPECTED_RISK_NORM = Q(41, 11520)


# ---------------------------------------------------------------------------
# forward map
# ---------------------------------------------------------------------------
def simulate(u, nodes=ALL_NODES):
    """Return (states, obs) for one trajectory.

    states[i] = (s_{1,n}, s_{2,n}) at nodes[i]; obs[i] = y_n.
    s_{k, nodes[0]} = 0 is *prescribed*; it is not derived from u.
    """
    s = [Q(0), Q(0)]
    hist = []
    obs = []
    for i, n in enumerate(nodes):
        hist.append(tuple(s))
        obs.append(G * E_INF * u[i] + s[0] + s[1])
        if i + 1 < len(nodes):
            s = [ALPHA[k] * s[k] + G * E[k] * (u[i + 1] - u[i]) for k in range(M)]
    return hist, obs


# ---------------------------------------------------------------------------
# checks
# ---------------------------------------------------------------------------
class Report:
    def __init__(self):
        self.rows = []
        self.failed = 0

    def check(self, cid, desc, actual, expected):
        ok = actual == expected
        if not ok:
            self.failed += 1
        self.rows.append({
            "id": cid,
            "desc": desc,
            "actual": str(actual),
            "expected": str(expected),
            "status": "PASS" if ok else "FAIL",
        })
        return ok

    def check_true(self, cid, desc, cond, evidence=""):
        if not cond:
            self.failed += 1
        self.rows.append({
            "id": cid,
            "desc": desc,
            "actual": evidence,
            "expected": "True",
            "status": "PASS" if cond else "FAIL",
        })
        return cond

    def dump(self, as_json):
        d = {
            "verifier": "verify/t_s2_verify.py",
            "model_card": {
                "M": M, "g": str(G), "E_inf": str(E_INF),
                "E": [str(v) for v in E], "alpha": [str(v) for v in ALPHA],
                "F_max": str(F_MAX), "L_dt": str(L_DT), "u_0": str(U0),
                "delta": str(DELTA),
                "hist_nodes": list(HIST_NODES), "obs_nodes": list(OBS_NODES),
                "recursion": "s_{k,n+1} = alpha_k*s_{k,n} + g*E_k*(u_{n+1}-u_n)",
                "observation": "y_n = g*E_inf*u_n + s_{1,n} + s_{2,n}",
            },
            "trajectories": {
                "u_A": [str(v) for v in U_A],
                "u_B": [str(v) for v in U_B],
            },
            "checks": self.rows,
            "all_passed": self.failed == 0,
            "n_checks": len(self.rows),
            "n_failed": self.failed,
        } if as_json else None
        return d

    def print_table(self):
        w = max(len(r["id"]) for r in self.rows) + 2
        print("=" * 100)
        print(f"{'ID':<{w}}{'STATUS':<8}{'ASSERTION':<52}{'ACTUAL':<28}{'EXPECTED'}")
        print("=" * 100)
        for r in self.rows:
            print(f"{r['id']:<{w}}{r['status']:<8}{r['desc']:<52}{r['actual']:<28}{r['expected']}")
        print("=" * 100)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    rep = Report()

    sA, yA = simulate(U_A)
    sB, yB = simulate(U_B)
    idx = {n: i for i, n in enumerate(ALL_NODES)}

    if not args.quiet:
        print("\n=== 状态表（轨迹 B）: s_{k,n} ===")
        print(f"{'n':>4}{'s_1,n':>16}{'s_2,n':>16}{'u_B,n':>16}{'y_B,n':>16}")
        for i, n in enumerate(ALL_NODES):
            print(f"{n:>4}{str(sB[i][0]):>16}{str(sB[i][1]):>16}{str(U_B[i]):>16}{str(yB[i]):>16}")
        print("\n=== 状态表（轨迹 A，u≡10）: 恒为 0，y_A,n ≡ 10 ===")
        for i, n in enumerate(ALL_NODES):
            print(f"{n:>4}{str(sA[i][0]):>16}{str(sA[i][1]):>16}{str(U_A[i]):>16}{str(yA[i]):>16}")

    # --- P1: shared initial value -------------------------------------------
    rep.check("P1a", "u_A,0 == 10 (shared initial value)", U_A[idx[0]], U0)
    rep.check("P1b", "u_B,0 == 10 (shared initial value)", U_B[idx[0]], U0)
    rep.check_true("P1c", "u_A,0 == u_B,0 (two worlds truly share the initial state)",
                   U_A[idx[0]] == U_B[idx[0]], str(U_A[idx[0]]))

    # --- P2: physical admissibility ----------------------------------------
    lo_ok = all(Q(0) <= u <= F_MAX for u in U_A) and all(Q(0) <= u <= F_MAX for u in U_B)
    rep.check_true("P2a", f"all u in [0,{F_MAX}] for both trajectories", lo_ok,
                   f"A:[{min(U_A)},{max(U_A)}] B:[{min(U_B)},{max(U_B)}]")

    dA = [abs(U_A[i + 1] - U_A[i]) for i in range(len(U_A) - 1)]
    dB = [abs(U_B[i + 1] - U_B[i]) for i in range(len(U_B) - 1)]
    rep.check("P2b", "max |u_A,n+1 - u_A,n| (must be <= 8)", max(dA), Q(0))
    rep.check_true("P2c", "max |u_B,n+1 - u_B,n| <= 8", max(dB) <= L_DT, str(max(dB)))
    rep.check("P2d", "max |u_B,n+1 - u_B,n| == 8 (active bound L*dt, an LP vertex)",
              max(dB), L_DT)
    rep.check("P2e", "argmax sits on the history step u_{-2} -> u_{-1}",
              dB[0], L_DT)

    # --- P3: T-S2 mode pair at n=0 -----------------------------------------
    rep.check("P3a", "c_B,1 == s_{1,0} == -1", sB[idx[0]][0], Q(-1))
    rep.check("P3b", "c_B,2 == s_{2,0} == +1", sB[idx[0]][1], Q(1))
    rep.check("P3c", "c_B == (-1, 1) as an ordered pair", tuple(sB[idx[0]]), EXPECTED_CB)

    # --- P4: observational collision on the observation window -------------
    dy = {n: yA[idx[n]] - yB[idx[n]] for n in ALL_NODES}
    dy_obs = [abs(dy[n]) for n in OBS_NODES]
    rep.check("P4a", "y_A,n == 10 for all n in {0,1,2,3}",
              tuple(yA[idx[n]] for n in OBS_NODES), (Q(10),) * 4)
    rep.check("P4b", "y_B,n == 10 for all n in {0,1,2,3}",
              tuple(yB[idx[n]] for n in OBS_NODES), (Q(10),) * 4)
    rep.check("P4c", "max_{n in {0..3}} |y_A,n - y_B,n| == Fraction(0)",
              max(dy_obs), Q(0))
    rep.check_true("P4d", "no null-space leak: u_B,3 is inside the observation window "
                          "(feedthrough makes it visible)",
                   dy[3] == Q(0) and U_B[idx[3]] != U_A[idx[3]],
                   f"delta y_3={dy[3]}, delta u_3={U_B[idx[3]] - U_A[idx[3]]}")

    # --- P5: risk constants -------------------------------------------------
    qA = U_A[idx[0]] - U_A[idx[3]]
    qB = U_B[idx[0]] - U_B[idx[3]]
    rep.check("P5a", "q_unload(u_A) == 0", qA, Q(0))
    rep.check("P5b", "q_unload(u_B) == 41/288", qB, Q(41, 288))
    rep.check("P5c", "R == |q_B - q_A|/2 == 41/576 (Le Cam two-point lower bound)",
              abs(qB - qA) / 2, EXPECTED_RISK)
    rep.check("P5d", "R / F_max == 41/11520 (normalised risk)",
              abs(qB - qA) / 2 / F_MAX, EXPECTED_RISK_NORM)

    # --- P6: divergence lives in the history, not in the window ------------
    rep.check("P6a", "y_B,-1 == 31 (pre-window divergence, evidence that the "
                     "collision is a shared-history construction)",
              yB[idx[-1]], Q(31))
    rep.check("P6b", "y_B,-2 == 7", yB[idx[-2]], Q(7))

    if not args.quiet:
        rep.print_table()
        print(f"\n结论: {len(rep.rows) - rep.failed}/{len(rep.rows)} 项精确通过"
              f"（{'ALL PASS' if rep.failed == 0 else str(rep.failed) + ' FAIL'}）")
        print("关键量: c_B=(%s,%s)  max|dy|=%s  R=%s  R/Fmax=%s"
              % (sB[idx[0]][0], sB[idx[0]][1], max(dy_obs),
                 abs(qB - qA) / 2, abs(qB - qA) / 2 / F_MAX))

    payload = rep.dump(True)
    payload["derived"] = {
        "s_A": [[str(v) for v in s] for s in sA],
        "s_B": [[str(v) for v in s] for s in sB],
        "y_A": [str(v) for v in yA],
        "y_B": [str(v) for v in yB],
        "delta_y": {str(n): str(dy[n]) for n in ALL_NODES},
        "q_A": str(qA), "q_B": str(qB),
        "risk": str(abs(qB - qA) / 2),
        "risk_normalised": str(abs(qB - qA) / 2 / F_MAX),
    }
    if args.json_out:
        p = Path(args.json_out)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
        if not args.quiet:
            print(f"JSON -> {p}")

    return 0 if rep.failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
