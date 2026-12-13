#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""T-S3B verification: active modulation breaks the T-S2 collision.

Bilinear state modulation on top of the T-S2 witness:

    y_n(p) = y_n(0) + kappa * u_n * p_n

parameters
  kappa = 1, delta = 1/100 (so 2*delta = 1/50), p = [0, 0, 0, 1/5],
  mu = 1/2, F_t = 9/2, m_safe = 1/2, m_fail = 247/576.

Exact assertations (zero tolerance):
  * passive observational gap == 0
  * y_{A,3}(p) == 12, y_{B,3}(p) == 17239/1440, gap == 41/1440
  * break margin 41/1440 - 1/50 == 61/7200 > 0
  * B_min_lb == 20736/1050625 and ||p||_2^2 == 1/25 > B_min_lb
  * p_max = 1/10 gives kappa*p_max*(41/288) == 41/2880 < 1/50 (infeasible phase)

Stdlib only: fractions + hashlib.
"""

from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

# ---------------------------------------------------------------------------
# T-S2 backbone (identical constants to verify/t_s2_verify.py)
# ---------------------------------------------------------------------------
G = Q(1)
E_INF = Q(1)
E = (Q(1), Q(1))
ALPHA = (Q(1, 2), Q(3, 4))
ALL_NODES = (-2, -1, 0, 1, 2, 3)
OBS_NODES = (0, 1, 2, 3)
U_A = tuple(Q(10) for _ in ALL_NODES)
U_B = (Q(7), Q(15), Q(10), Q(119, 12), Q(79, 8), Q(2839, 288))

# ---------------------------------------------------------------------------
# T-S3B constants
# ---------------------------------------------------------------------------
KAPPA = Q(1)
DELTA = Q(1, 100)
TWO_DELTA = 2 * DELTA
P = (Q(0), Q(0), Q(0), Q(1, 5))          # keyed to OBS_NODES
MU = Q(1, 2)
F_T = Q(9, 2)
M_SAFE = Q(1, 2)
M_FAIL = Q(247, 576)
P_MAX = Q(1, 10)

EXPECTED_YA3 = Q(12)
EXPECTED_YB3 = Q(17239, 1440)
EXPECTED_GAP = Q(41, 1440)
EXPECTED_MARGIN = Q(61, 7200)
EXPECTED_BMIN = Q(20736, 1050625)
EXPECTED_NORM_P2 = Q(1, 25)


def simulate(u, nodes=ALL_NODES):
    s = [Q(0), Q(0)]
    hist, obs = [], []
    for i, n in enumerate(nodes):
        hist.append(tuple(s))
        obs.append(G * E_INF * u[i] + s[0] + s[1])
        if i + 1 < len(nodes):
            s = [ALPHA[k] * s[k] + G * E[k] * (u[i + 1] - u[i]) for k in range(2)]
    return hist, obs


class Report:
    def __init__(self):
        self.rows = []
        self.failed = 0

    def check(self, cid, desc, actual, expected):
        ok = actual == expected
        if not ok:
            self.failed += 1
        self.rows.append({"id": cid, "desc": desc, "actual": str(actual),
                          "expected": str(expected), "status": "PASS" if ok else "FAIL"})

    def check_true(self, cid, desc, cond, evidence=""):
        if not cond:
            self.failed += 1
        self.rows.append({"id": cid, "desc": desc, "actual": evidence,
                          "expected": "True", "status": "PASS" if cond else "FAIL"})

    def print_table(self):
        w = max(len(r["id"]) for r in self.rows) + 2
        print("=" * 104)
        print(f"{'ID':<{w}}{'STATUS':<8}{'ASSERTION':<56}{'ACTUAL':<24}{'EXPECTED'}")
        print("=" * 104)
        for r in self.rows:
            print(f"{r['id']:<{w}}{r['status']:<8}{r['desc']:<56}{r['actual']:<24}{r['expected']}")
        print("=" * 104)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args(argv)

    rep = Report()
    idx = {n: i for i, n in enumerate(ALL_NODES)}
    _, yA0 = simulate(U_A)
    _, yB0 = simulate(U_B)

    # --- passive (p = 0) ----------------------------------------------------
    P0 = (Q(0),) * 4
    yA_p0 = {n: yA0[idx[n]] + KAPPA * U_A[idx[n]] * P0[j] for j, n in enumerate(OBS_NODES)}
    yB_p0 = {n: yB0[idx[n]] + KAPPA * U_B[idx[n]] * P0[j] for j, n in enumerate(OBS_NODES)}
    rep.check("S1", "passive observational gap at n=3 == 0 (T-S2 collision, p=0)",
              abs(yA_p0[3] - yB_p0[3]), Q(0))
    rep.check("S1b", "passive gap == 0 on the whole window",
              max(abs(yA_p0[n] - yB_p0[n]) for n in OBS_NODES), Q(0))

    # --- active (p = [0,0,0,1/5]) -------------------------------------------
    yA_p = {n: yA0[idx[n]] + KAPPA * U_A[idx[n]] * P[j] for j, n in enumerate(OBS_NODES)}
    yB_p = {n: yB0[idx[n]] + KAPPA * U_B[idx[n]] * P[j] for j, n in enumerate(OBS_NODES)}

    rep.check("S2", "y_{A,3}(p) == 12", yA_p[3], EXPECTED_YA3)
    rep.check("S3", "y_{B,3}(p) == 17239/1440", yB_p[3], EXPECTED_YB3)
    rep.check("S4", "active observational gap y_{A,3}(p) - y_{B,3}(p) == 41/1440",
              yA_p[3] - yB_p[3], EXPECTED_GAP)

    gap = yA_p[3] - yB_p[3]
    margin = gap - TWO_DELTA
    rep.check("S5", "break margin (41/1440 - 1/50) == 61/7200", margin, EXPECTED_MARGIN)
    rep.check_true("S6", f"break margin > 0 (gap exceeds the quantisation band 2*delta={TWO_DELTA})",
                   margin > 0, str(margin))

    # the gain chain: kappa * p_3 * |delta u_3| reconstructs the gap exactly
    du3 = abs(U_A[idx[3]] - U_B[idx[3]])
    rep.check("S7", "gap == kappa * p_3 * |delta u_3| == 41/1440",
              KAPPA * P[3] * du3, EXPECTED_GAP)
    rep.check("S8", "|delta u_3| == 41/288", du3, Q(41, 288))

    # --- resource lower bound ----------------------------------------------
    #   ||p||^2 * kappa^2 * (delta_q)^2 >= (2*delta)^2
    #   => ||p||^2 >= (2 delta)^2 / (kappa^2 (delta_q)^2)
    bmin = TWO_DELTA ** 2 / (KAPPA ** 2 * du3 ** 2)
    rep.check("S9", "B_min_lb == (2*delta)^2/(kappa^2*|delta u_3|^2) == 20736/1050625",
              bmin, EXPECTED_BMIN)
    norm_p2 = sum(v * v for v in P)
    rep.check("S10", "||p||_2^2 == 1/25", norm_p2, EXPECTED_NORM_P2)
    rep.check_true("S11", "||p||_2^2 > B_min_lb (resource budget suffices)",
                   norm_p2 > bmin, f"{norm_p2} > {bmin}")
    rep.check_true("S12", "tight: ||p||_2^2 / B_min_lb == (1/25)/(20736/1050625) > 1 but < 3",
                   Q(1) < norm_p2 / bmin < Q(3), f"ratio={norm_p2 / bmin}")

    # --- infeasible phase at p_max = 1/10 ----------------------------------
    reach = KAPPA * P_MAX * du3
    rep.check("S13", "kappa * p_max * |delta u_3| == 41/2880", reach, Q(41, 2880))
    rep.check_true("S14", "kappa p_max |delta u_3| < 2*delta => no p exists at p_max (phase transition)",
                   reach < TWO_DELTA, f"{reach} < {TWO_DELTA}")
    rep.check_true("S15", "p_max^2 < B_min_lb: the box constraint alone already violates the budget",
                   P_MAX ** 2 < bmin, f"{P_MAX ** 2} < {bmin}")

    # --- threshold algebra --------------------------------------------------
    rep.check("S16", "m_fail == m_safe - R (fail region sits exactly R below the safe margin)",
              M_FAIL, M_SAFE - Q(41, 576))
    rep.check_true("S17", "p_3 threshold p* == 2*delta/(kappa*|delta u_3|) lies in (0,1/5)",
                   Q(0) < TWO_DELTA / du3 < P[3], f"p*={TWO_DELTA / du3}")

    rep.print_table()
    print(f"\n结论: {len(rep.rows) - rep.failed}/{len(rep.rows)} 项精确通过"
          f"（{'ALL PASS' if rep.failed == 0 else str(rep.failed) + ' FAIL'}）")
    print(f"破局: 主动观测差 {gap} > 2*delta {TWO_DELTA}，裕度 {margin}")
    print(f"资源: ||p||^2={norm_p2}  vs  B_min_lb={bmin}")

    if args.json_out:
        p = Path(args.json_out)
        p.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "verifier": "verify/t_s3b_verify.py",
            "params": {
                "kappa": str(KAPPA), "delta": str(DELTA), "two_delta": str(TWO_DELTA),
                "p": [str(v) for v in P], "mu": str(MU), "F_t": str(F_T),
                "m_safe": str(M_SAFE), "m_fail": str(M_FAIL), "p_max": str(P_MAX),
            },
            "observed": {
                "y_A3_p": str(yA_p[3]), "y_B3_p": str(yB_p[3]),
                "active_gap": str(gap), "margin": str(margin),
                "norm_p2": str(norm_p2), "B_min_lb": str(bmin),
                "reach_at_pmax": str(reach),
            },
            "checks": rep.rows,
            "n_checks": len(rep.rows),
            "n_failed": rep.failed,
            "all_passed": rep.failed == 0,
        }
        p.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
        print(f"JSON -> {p}")

    return 0 if rep.failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
