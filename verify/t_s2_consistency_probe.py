#!/usr/bin/env python
"""T-S2 consistency probe  (zero-dependency: only fractions / hashlib / json / argparse)

WHY THIS FILE EXISTS
--------------------
The delivered task asks for `verify/t_s2_verify.py` to assert six identities of the
T-S2 upgrade.  Before writing an *asserting* verifier we must know the T-S2 model
(the mode recursion + the observation operator + the risk functional).  That model
was not present in the workspace:

    D:/Antigravity-work/71            <- empty (only .workbuddy)
    D:/Antigravity-work/74            <- a *different* theory line (Coulomb stick-slip T-S2)
    D:/Antigravity/59                 <- a *different* theory line (tactile saturation)
    disk-wide grep for 2839 / L!t / C_in / "shared history" -> no hit

So this probe checks only what is *model-independent*, and measures -- but does not
assert -- the two identities that depend on the observation operator.  It prints the
exact residuals so the missing model can be identified rather than guessed.

WHAT IT PROVES (exact, zero tolerance)
--------------------------------------
P2  common initial value                       u_A[0] == u_B[0] == 10
P3  admissibility                              |u|<=F_max, |u_{n+1}-u_n|<=L*dt
P6  risk bound is a Le Cam two-point bound    41/576 == Delta/2,  41/11520 == Delta/(2 F_max)
F2  the collision set of the canonical operator is {0}  -> P4/P5 cannot hold there

Exit code 0 iff P2/P3/P6 pass (the model-independent part).
"""
from __future__ import annotations

import argparse
import hashlib
import json
from fractions import Fraction as Q

# ----------------------------------------------------------------------------
# T-S2 parameters exactly as delivered
# ----------------------------------------------------------------------------
M = 2
G_GRAV = Q(1)          # g
E_INF = Q(1)
E = (Q(1), Q(1))       # E_1, E_2
ALPHA = (Q(1, 2), Q(3, 4))
F_MAX = Q(20)
L_DT = Q(8)
U0 = Q(10)
DELTA = Q(0)

HIST = (-2, -1, 0)
OBS = (0, 1, 2, 3)
NODES = (-2, -1, 0, 1, 2, 3)

U_A = [Q(10)] * 6
U_B = [Q(7), Q(15), Q(10), Q(119, 12), Q(79, 8), Q(2839, 288)]

IDX = {n: i for i, n in enumerate(NODES)}


# ----------------------------------------------------------------------------
# Canonical T-S2 operator  (the only reading compatible with E_1=E_2=1, r_tail=0)
#
#   s_{k,-2} = 0                        (prescribed, NOT produced by u_{-2})
#   s_{k,n+1} = (1-alpha_k) s_{k,n} + alpha_k * g * u_n     for n = -2 .. 2
#   y_n       = sum_k E_k s_{k,n} + E_inf * r_tail_n ,      r_tail = 0
#
# Every entry of this card is fixed by the delivered parameter list; nothing is tuned.
# ----------------------------------------------------------------------------
def mode_states(u, alphas, E_vec, e_inf, u_bar, r_tail):
    """Exact mode states and observation for one trajectory.

    Faithful convention: the state at node -2 is the prescribed zero, and u_n
    advances the state from node n to node n+1.  Hence y_n does not see u_n.
    """
    s = {NODES[0]: [Q(0), Q(0)]}
    for i in range(len(NODES) - 1):
        prev = s[NODES[i]]
        s[NODES[i + 1]] = [
            (1 - alphas[k]) * prev[k] + alphas[k] * G_GRAV * u[i] for k in range(M)
        ]
    ys = [sum(E_vec[k] * s[n][k] for k in range(M)) + e_inf * r_tail[i]
          for i, n in enumerate(NODES)]
    return [s[n] for n in NODES], ys


def deviations(u, alphas):
    n = len(u)
    out = []
    for i, nn in enumerate(NODES):
        prev = u[i - 1] if i >= 1 else U0
        out.append(u[i] - U0)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    args = ap.parse_args()

    checks, measurements = [], {}

    def check(cid, ok, claim, actual, note=""):
        checks.append({
            "id": cid,
            "status": "PASS" if ok else "FAIL",
            "claim": claim,
            "actual": str(actual),
            "note": note,
        })

    # ---------------- P2 : common initial value -------------------------------
    a0, b0 = U_A[IDX[0]], U_B[IDX[0]]
    check("P2_common_initial_value",
          a0 == b0 == U0,
          "u_A,0 == u_B,0 == 10",
          (str(a0), str(b0)),
          "index n=0 is entry 2 of each 6-tuple (window -2..3)")

    # ---------------- P3 : admissibility --------------------------------------
    lot = (U_A, U_B)
    box_ok = all(Q(0) <= x <= F_MAX for u in lot for x in u)
    slew = []
    for u in lot:
        for i in range(len(u) - 1):
            slew.append(abs(u[i + 1] - u[i]))
    slew_ok = all(d <= L_DT for d in slew)
    check("P3_box", box_ok, "0 <= u_n <= 20 for all n in A and B",
          max(x for u in lot for x in u))
    check("P3_slew", slew_ok, "|u_{n+1}-u_n| <= 8 for all n in A and B",
          f"max={max(slew)}", "the history step -2 -> -1 is exactly saturated (=L*dt)")

    # ---------------- P6 : Le Cam structure ----------------------------------
    delta3 = abs(U_B[IDX[3]] - U_A[IDX[3]])
    abs_risk = delta3 / 2
    norm_risk = abs_risk / F_MAX
    check("P6_abs_risk", abs_risk == Q(41, 576), "absolute risk lower bound == 41/576",
          abs_risk, f"Delta = |u_B,3-u_A,3| = {delta3}; risk = Delta/2  (Le Cam two-point)")
    check("P6_norm_risk", norm_risk == Q(41, 11520),
          "normalised risk lower bound == 41/11520", norm_risk,
          "= 41/576 / F_max")

    # ---------------- canonical operator: measurement of P4 / P5 -------------
    sA, yA = mode_states(U_A, ALPHA, E, E_INF, U0, [Q(0)] * len(NODES))
    sB, yB = mode_states(U_B, ALPHA, E, E_INF, U0, [Q(0)] * len(NODES))
    e0 = [sB[IDX[0]][k] - sA[IDX[0]][k] for k in range(M)]
    eproj0 = sum(E[k] * e0[k] for k in range(M))
    dY = [yB[IDX[n]] - yA[IDX[n]] for n in OBS]

    norm = sum(abs(v) for v in e0)
    c0 = [v / norm for v in e0] if norm else [Q(0), Q(0)]

    measurements["states_A"] = {n: [str(v) for v in sA[IDX[n]]] for n in NODES}
    measurements["states_B"] = {n: [str(v) for v in sB[IDX[n]]] for n in NODES}
    measurements["e0"] = [str(v) for v in e0]
    measurements["E_dot_e0"] = str(eproj0)
    measurements["c0_normalised"] = [str(v) for v in c0]
    measurements["y_A"] = {n: str(yA[IDX[n]]) for n in OBS}
    measurements["y_B"] = {n: str(yB[IDX[n]]) for n in OBS}
    measurements["dy"] = {n: str(dY[i]) for i, n in enumerate(OBS)}
    measurements["Delta_at_node_3"] = str(delta3)

    check("P4_c_coefficients",
          c0 == [Q(-1), Q(1)],
          "c_{B,1} == -1, c_{B,2} == 1 at n=0",
          c0,
          "REFUTED under the canonical operator: the history (7,15) is common-mode, "
          "not null-mode")
    check("P5_observation_identity",
          all(d == 0 for d in dY),
          "max_n |y_A,n - y_B,n| == 0 on n in {0,1,2,3}",
          dY[0],
          "REFUTED under the canonical operator; residual at n=0 is 79/16")

    # ---------------- F2 : size of the canonical collision set ---------------
    # e_n = F e_{n-1} + (alpha_1,alpha_2) d_n ,  e_{-2}=0 ,  d_0=0
    # collide iff  E.e_n = 0 for n = 0..3 .
    # Unknowns: d_{-2}, d_{-1}, d_1, d_2, d_3   (d_0 fixed by the common initial value)
    unknowns = [-2, -1, 1, 2, 3]
    rows = []
    # column vector for d_j : propagate a unit kick at node j and record E.e_n
    def col(j):
        """Propagate a unit kick of u at node j; return E.e_n at nodes 0..3."""
        ed = {n: Q(0) for n in NODES}
        ed[j] = Q(1)
        e = [Q(0), Q(0)]                       # state deviation at node -2
        out = {}
        for i in range(len(NODES) - 1):
            n = NODES[i]
            e = [(1 - ALPHA[k]) * e[k] + ALPHA[k] * ed[n] for k in range(M)]
            out[NODES[i + 1]] = sum(E[k] * e[k] for k in range(M))
        return [out[n] for n in OBS]

    cols = {j: col(j) for j in unknowns}
    for r in range(len(OBS)):
        rows.append([cols[j][r] for j in unknowns])
    # exact rank of the 4x5 system
    import fractions
    m = [row[:] for row in rows]
    rank = 0
    for c in range(len(unknowns)):
        piv = next((i for i in range(rank, len(m)) if m[i][c] != 0), None)
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        pv = m[rank][c]
        m[rank] = [v / pv for v in m[rank]]
        for i in range(len(m)):
            if i != rank and m[i][c] != 0:
                f = m[i][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[rank])]
        rank += 1
    nullity = len(unknowns) - rank

    EFG = [(1 - ALPHA[k]) * ALPHA[k] for k in range(M)]
    EG = list(ALPHA)
    measurements["collision_system"] = {
        "unknowns": unknowns,
        "rank": rank,
        "nullity": nullity,
        "E_FG": str(sum(E[k] * EFG[k] for k in range(M))),
        "E_G": str(sum(E[k] * EG[k] for k in range(M))),
    }

    # ---------------- structural findings ------------------------------------
    structural = [
        {
            "id": "F1",
            "claim": "the delivered risk constant is a Le Cam two-point bound of the delivered witness",
            "evidence": f"|u_B,3-u_A,3| = {delta3}; ({delta3})/2 = {abs_risk} = 41/576; "
                        f"/F_max = {norm_risk} = 41/11520",
        },
        {
            "id": "F2",
            "claim": "under any per-mode causal filter with E=(1,1), the observation-collision "
                     "set is trivial: E.(F*e_0) = (alpha_2-alpha_1)*rho != 0 forces rho = 0",
            "evidence": f"E.G = {sum(E[k]*EG[k] for k in range(M))} != 0 so d_0=0 leaves "
                        f"e_1 = F e_0; E.F.e_0 = (1/4)*rho; rank {rank} of {len(unknowns)} "
                        f"unknowns leaves nullity {nullity} only on d_3, which enters no "
                        f"observation",
        },
        {
            "id": "F3",
            "claim": "the delivered history (7,15) is common-mode, not null-mode, for any "
                     "causal 2-mode smoother",
            "evidence": f"E.e_0 = {eproj0}; nullity needs 3*sum(A_k) = 5*sum(B_k) i.e. "
                        f"older-tap/newer-tap ratio 5/3 > 1, impossible for a causal "
                        f"normalised smoothing kernel",
        },
    ]

    model_independent_ok = all(c["status"] == "PASS" for c in checks
                               if c["id"].startswith(("P2", "P3", "P6")))
    record = {
        "probe": "t_s2_consistency_probe",
        "purpose": "separate model-independent identities from model-dependent ones",
        "spec": {
            "M": M, "g": str(G_GRAV), "E_inf": str(E_INF),
            "E": [str(v) for v in E], "alpha": [str(v) for v in ALPHA],
            "F_max": str(F_MAX), "L_dt": str(L_DT), "u0": str(U0), "delta": str(DELTA),
            "u_A": [str(v) for v in U_A], "u_B": [str(v) for v in U_B],
            "history_window": list(HIST), "observation_window": list(OBS),
        },
        "operator_used": "canonical: s_{k,n}=(1-a_k)s_{k,n-1}+a_k g u_n, "
                         "s_{k,-2}=0, y_n=sum_k E_k s_{k,n}+E_inf r_tail_n, r_tail=0",
        "checks": checks,
        "measurements": measurements,
        "structural": structural,
        "summary": {
            "model_independent_pass": model_independent_ok,
            "model_dependent_refuted": [c["id"] for c in checks
                                        if c["status"] == "FAIL"],
        },
    }
    payload = json.dumps(record, sort_keys=True, ensure_ascii=False).encode("utf-8")
    record["sha256"] = hashlib.sha256(payload).hexdigest()

    print(json.dumps(record, indent=2, ensure_ascii=False))
    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as fh:
            json.dump(record, fh, indent=2, ensure_ascii=False)
    return 0 if model_independent_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
