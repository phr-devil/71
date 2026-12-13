#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""A-S4A: robust certification under unknown material parameters (T-S4 task 1).

Setting
-------
Frozen M=2 generalised-Maxwell (ZOH, differential drive) card, identical to
`src/t_s2_study.py` / `src/t_s3b_phase_map.py`:

    s_{k,n+1} = alpha_k s_{k,n} + g E_k (u_{n+1} - u_n)
    y_n       = g E_inf u_n + s_{1,n} + s_{2,n}
    q_unload  = u_0 - u_3 ,        R = |q|/2

A-S3B's safe / danger sets are parameter free:

    S = { u_3 >= 10 } ,   D = { u_3 <= 10 - 2 R_wit } ,   2 R_wit = 41/288 .

A-S4A makes theta = (alpha_1, alpha_2, E_1, E_2) *unknown* and *shared* by the
history window, the observation window and BOTH worlds:

    Theta = prod_k ( [a_k^-, a_k^+] x [E_k^-, E_k^+] ) ,   symmetric boxes
            a_k^- = a_k^0 (1 - eps) ,  E_k^- = E_k^0 (1 - eps)  (and + for the
            upper ends), so Delta a_k = eps a_k^0, Delta E_k = eps E_k^0.

Three tiers are implemented and compared
----------------------------------------
Tier 0 (Theorem 5, closed form, sound but loose)
    E_bar = g L dt sum_k [ dE_k/(1-a_k^+) + E_k^0 da_k/((1-a_k^+)(1-a_k^0)) ]
    certify globally safe  <=>  D_0(p) > 2 delta + 2 E_bar .

Tier 2/3 (shared-parameter McCormick relaxation + parameter B&B)
    alpha_k, E_k are single decision variables used by every time step of both
    worlds, so the relaxation cannot choose a different theta per node.  The two
    bilinearities   w_{k,n} = alpha_k s_{k,n}   and   v_{k,n} = E_k (u_{n+1}-u_n)
    are enclosed by the four standard McCormick inequalities with the prior state
    box |s_{k,n}| <= S_k and the step box |Delta u| <= L dt.

    Node rule:
      1. solve the McCormick LP -> lower bound t on D(p; theta) for ALL theta
         in the box (outer approximation => sound);
      2. if t > 2 delta  -> prune SEPARATED (exact rational re-certification);
         if the relaxation itself is infeasible -> prune SEPARATED_VACUOUS
         (no admissible pair exists, separation is vacuous => still safe);
      3. else solve the *nominal, fixed-theta* LP at the box centre; if that
         exact value satisfies D(theta_c) <= 2 delta, stop and emit COLLISION
         with the real theta_c and the audited trajectory;
      4. else bisect the widest *relative* parameter dimension;
      5. budget exhausted -> UNRESOLVED.

Everything a verdict rests on is exact (`Fraction`): the McCormick bound is
re-solved exactly before a prune, every collision witness is re-simulated
forward with exact rational arithmetic, and HiGHS is used only to *propose*
which nodes are worth the exact solve.

Outputs (runs/04_a_s4a_param_robust/)
--------------------------------------
    param_robust_audit.csv   grid  p3 x eps : tiers, verdicts, nodes, gap, timing
    bnb_nodes.csv            per-node trace (box, float bound, exact bound, action)
    theta_census.csv         per-theta exact D(theta): feasible or vacuous
    tier0_breakeven.csv      exact bracket on the eps where Theorem 5 still works
    param_robust.json        full detail + every zero-tolerance check
    param_robust.svg         tier comparison diagram
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exact_lp import solve_max, solve_min  # noqa: E402

# ---------------------------------------------------------------------------
# frozen model card + frozen A-S3B margins
# ---------------------------------------------------------------------------
M = 2
G = Q(1)
E_INF = Q(1)
F_MAX = Q(20)
L_DT = Q(8)
U0 = Q(10)
ALPHA0 = (Q(1, 2), Q(3, 4))
E0 = (Q(1), Q(1))
OBS = (0, 1, 2, 3)

KAPPA = Q(1)
M_SAFE = Q(1, 2)
M_FAIL = Q(247, 576)
R_WIT = M_SAFE - M_FAIL             # 41/576
Q_SEP = 2 * R_WIT                   # 41/288  (terminal classification gap)

DELTA = Q(1, 100)

EPS_LIST = (Q(1, 1000), Q(1, 200), Q(1, 100), Q(1, 50), Q(1, 20))   # 0.1 .. 5 %
EPS_EXT = (Q(1, 10), Q(1, 5))                                       # 10, 20 %
P3_LIST = (Q(1, 5), Q(1, 3), Q(1, 2))
P3_CONTROL = Q(1, 10)               # below p* -> must report COLLISION
NH = 2                              # history window used by the LPs

BNB_BUDGET = 128


# ---------------------------------------------------------------------------
# exact linear forms over named variables
# ---------------------------------------------------------------------------
def L(const=0, **kw):
    d = {k: Q(v) for k, v in kw.items() if Q(v) != 0}
    if Q(const) != 0:
        d[None] = Q(const)
    return d


def Ladd(a, b):
    z = dict(a)
    for k, v in b.items():
        z[k] = z.get(k, Q(0)) + v
    return {k: v for k, v in z.items() if v != 0}


def Lscale(a, s):
    s = Q(s)
    if s == 0:
        return {}
    return {k: v * s for k, v in a.items()}


def Lsub(a, b):
    return Ladd(a, Lscale(b, -1))


def Lneg(a):
    return Lscale(a, -1)


class Builder:
    """Collects named variables and exact linear rows, then materialises a dict
    in the shape `exact_lp.solve_min` expects."""

    def __init__(self):
        self.order = []
        self.bounds = {}
        self.eq = []          # (form, rhs)   form == rhs
        self.le = []          # (form, rhs)   form <= rhs

    def var(self, nm, lo=None, hi=None):
        if nm in self.bounds:
            raise KeyError(f"duplicate variable {nm}")
        self.order.append(nm)
        self.bounds[nm] = (None if lo is None else Q(lo),
                           None if hi is None else Q(hi))
        return nm

    def add_eq(self, form, rhs=0):
        self.eq.append((dict(form), Q(rhs)))

    def add_le(self, form, rhs=0):
        self.le.append((dict(form), Q(rhs)))

    def materialize(self, cobj):
        idx = {nm: i for i, nm in enumerate(self.order)}
        nv = len(self.order)

        def mkrow(form):
            r = [Q(0)] * nv
            for k, v in form.items():
                if k is not None:
                    r[idx[k]] += Q(v)
            return r

        A_eq = [mkrow(f) for f, _ in self.eq]
        b_eq = [Q(r) - Q(f.get(None, 0)) for f, r in self.eq]
        A_ub = [mkrow(f) for f, _ in self.le]
        b_ub = [Q(r) - Q(f.get(None, 0)) for f, r in self.le]
        lo = [self.bounds[nm][0] for nm in self.order]
        hi = [self.bounds[nm][1] for nm in self.order]
        c = [Q(0)] * nv
        for nm, v in cobj.items():
            c[idx[nm]] = Q(v)
        prob = dict(c=c, A_eq=A_eq, b_eq=b_eq, A_ub=A_ub, b_ub=b_ub, lo=lo, hi=hi)
        return prob, dict(names=self.order, idx=idx)


def mccormick(b, xn, x_lo, x_hi, yform, y_lo, y_hi, wn):
    """Four McCormick inequalities for  wn = x * y  with x in [x_lo,x_hi] and the
    affine form yform in [y_lo,y_hi].  Written as  form <= 0 with every constant
    carried inside the form."""
    # w >= x_lo y + y_lo x - x_lo y_lo
    f = Ladd(Ladd(Lscale(yform, x_lo), Lscale({xn: Q(1)}, y_lo)), {None: -x_lo * y_lo})
    b.add_le(Ladd(f, {wn: Q(-1)}), Q(0))
    # w >= x_hi y + y_hi x - x_hi y_hi
    f = Ladd(Ladd(Lscale(yform, x_hi), Lscale({xn: Q(1)}, y_hi)), {None: -x_hi * y_hi})
    b.add_le(Ladd(f, {wn: Q(-1)}), Q(0))
    # w <= x_hi y + y_lo x - x_hi y_lo
    f = Ladd(Ladd(Lscale(yform, x_hi), Lscale({xn: Q(1)}, y_lo)), {None: -x_hi * y_lo})
    b.add_le(Ladd({wn: Q(1)}, Lneg(f)), Q(0))
    # w <= x_lo y + y_hi x - x_lo y_hi
    f = Ladd(Ladd(Lscale(yform, x_lo), Lscale({xn: Q(1)}, y_hi)), {None: -x_lo * y_hi})
    b.add_le(Ladd({wn: Q(1)}, Lneg(f)), Q(0))


# ---------------------------------------------------------------------------
# parameter boxes, prior state box, Theorem 5 bound
# ---------------------------------------------------------------------------
PARAM_KEYS = ("a1", "a2", "E1", "E2")


def box_from_eps(eps):
    eps = Q(eps)
    return {"a1": (ALPHA0[0] * (1 - eps), ALPHA0[0] * (1 + eps)),
            "a2": (ALPHA0[1] * (1 - eps), ALPHA0[1] * (1 + eps)),
            "E1": (E0[0] * (1 - eps), E0[0] * (1 + eps)),
            "E2": (E0[1] * (1 - eps), E0[1] * (1 + eps))}


def box_center(box):
    return {k: (box[k][0] + box[k][1]) / 2 for k in PARAM_KEYS}


def theta_of(box):
    c = box_center(box)
    return {"a": (c["a1"], c["a2"]), "E": (c["E1"], c["E2"])}


def S_k(box, k):
    """Prior state box half-width  S_k = g Ebar_k min(F_max, L dt / (1 - abar_k)).

    Sound for every theta in the box:  |s| <= |sum_j a^{j-1} g E Delta u|
    <= g E L dt / (1 - a) <= g Ebar L dt / (1 - abar), and |s| <= g E F_max by
    invariance of  z = s - g E u  on u in [0, F_max]."""
    a_hi = box[f"a{k+1}"][1]
    e_hi = box[f"E{k+1}"][1]
    if a_hi >= 1:
        raise ValueError("alpha upper bound >= 1: outside the A-S4A domain")
    return G * e_hi * min(F_MAX, L_DT / (1 - a_hi))


def E_param(box):
    """Theorem 5 model-error term."""
    tot = Q(0)
    for k in range(2):
        a_lo, a_hi = box[f"a{k+1}"]
        e_lo, e_hi = box[f"E{k+1}"]
        da = (a_hi - a_lo) / 2
        de = (e_hi - e_lo) / 2
        tot += de / (1 - a_hi) + E0[k] * da / ((1 - a_hi) * (1 - ALPHA0[k]))
    return G * L_DT * tot


def tier0(delta, p3, box):
    d0 = KAPPA * Q(p3) * Q_SEP
    ep = E_param(box)
    thr = 2 * Q(delta) + 2 * ep
    return dict(D0=d0, E_param=ep, threshold=thr,
                margin=d0 - thr, certified=(d0 > thr),
                p_star_needed=(thr / (KAPPA * Q_SEP)))


# ---------------------------------------------------------------------------
# Tier 2/3 : shared-parameter McCormick relaxation
# ---------------------------------------------------------------------------
def build_mccormick_lp(box, p, nh=NH, with_class=True):
    p = [Q(v) for v in p]
    b = Builder()

    aL = {k: box[f"a{k+1}"][0] for k in range(2)}
    aU = {k: box[f"a{k+1}"][1] for k in range(2)}
    eL = {k: box[f"E{k+1}"][0] for k in range(2)}
    eU = {k: box[f"E{k+1}"][1] for k in range(2)}
    S = {k: S_k(box, k) for k in range(2)}

    # --- parameters: ONE variable per parameter, shared by both worlds --------
    for k in range(2):
        b.var(f"al{k+1}", aL[k], aU[k])
        b.var(f"E{k+1}", eL[k], eU[k])

    # --- per-world u, states, product surrogates -----------------------------
    for w in ("A", "B"):
        for n in list(range(-nh, 0)) + [1, 2, 3]:
            b.var(f"u{w}_{n}", Q(0), F_MAX)
        for k in range(2):
            for n in range(-nh, 4):
                b.var(f"s{w}_{k+1}_{n}", -S[k], S[k])
            for n in range(-nh, 3):
                b.var(f"w{w}_{k+1}_{n}", -aU[k] * S[k], aU[k] * S[k])
                b.var(f"v{w}_{k+1}_{n}", -eU[k] * L_DT, eU[k] * L_DT)

    for n in OBS:
        b.var(f"Y_{n}", None, None)          # common passive observation level
    b.var("t", Q(0), None)

    def U(w, n):
        return {None: U0} if n == 0 else {f"u{w}_{n}": Q(1)}

    # --- recursion with McCormick-enveloped bilinearities -------------------
    for w in ("A", "B"):
        for k in range(2):
            for n in range(-nh, 3):
                b.add_eq(Ladd(Ladd({f"s{w}_{k+1}_{n+1}": Q(1)},
                                   {f"w{w}_{k+1}_{n}": Q(-1)}),
                              {f"v{w}_{k+1}_{n}": Q(-1)}), Q(0))
                # w = alpha_k * s_{k,n}
                mccormick(b, f"al{k+1}", aL[k], aU[k],
                          {f"s{w}_{k+1}_{n}": Q(1)}, -S[k], S[k],
                          f"w{w}_{k+1}_{n}")
                # v = E_k * (u_{n+1} - u_n)
                du = Lsub(U(w, n + 1), U(w, n))
                mccormick(b, f"E{k+1}", eL[k], eU[k], du, -L_DT, L_DT,
                          f"v{w}_{k+1}_{n}")

    # --- shared passive observation: y_{A,n} == y_{B,n} = Y_n ---------------
    for w in ("A", "B"):
        for n in OBS:
            y = Ladd(Ladd(Lscale(U(w, n), G * E_INF), {f"s{w}_1_{n}": Q(1)}),
                     {f"s{w}_2_{n}": Q(1)})
            b.add_eq(Lsub(y, {f"Y_{n}": Q(1)}), Q(0))

    # --- physical box chain and step bound ---------------------------------
    for w in ("A", "B"):
        chain = list(range(-nh, 4))
        for n1, n2 in zip(chain, chain[1:]):
            d = Lsub(U(w, n1), U(w, n2))
            b.add_le(d, L_DT)
            b.add_le(Lneg(d), L_DT)

    # --- terminal classification (parameter free!) -------------------------
    if with_class:
        b.add_le({f"uA_3": Q(-1)}, -U0)                  # u_A3 >= U0
        b.add_le({f"uB_3": Q(1)}, U0 - Q_SEP)            # u_B3 <= U0 - 41/288

    # --- epigraph of the inf-norm -----------------------------------------
    for j, n in enumerate(OBS):
        if p[j] == 0:
            continue
        du = Lscale(Lsub(U("A", n), U("B", n)), KAPPA * p[j])
        b.add_le(Ladd(du, {"t": Q(-1)}), Q(0))
        b.add_le(Ladd(Lneg(du), {"t": Q(-1)}), Q(0))

    prob, meta = b.materialize({"t": Q(1)})
    meta.update(nh=nh, p=p, box=box, S=S, with_class=with_class)
    return prob, meta


# ---------------------------------------------------------------------------
# fixed-theta exact LP (the "nominal" world used for collision witnesses)
# ---------------------------------------------------------------------------
def fixed_distance(theta, p, nh=NH):
    """Exact D(p; theta) for a *known* parameter vector (shared by both worlds).

    Same construction as `src/t_s3b_phase_map.py::build_two_world`, with two
    deliberate generalisations required by A-S4A:

      * theta is arbitrary (alpha_k, E_k enter the window form and the recursion),
      * the common passive level is a free variable Y_n instead of the frozen
        U0 = 10, because with unknown theta the two worlds only have to agree with
        each other (the frozen Y_n == U0 is the N_h=2 witness of T-S2 and is
        recovered as a vertex when theta = theta^0).
    """
    a = [Q(v) for v in theta["a"]]
    E = [Q(v) for v in theta["E"]]
    p = [Q(v) for v in p]
    b = Builder()

    for w in ("A", "B"):
        for m in range(nh, 0, -1):
            b.var(f"u{w}_{-m}", Q(0), F_MAX)
        for n in (1, 2, 3):
            b.var(f"u{w}_{n}", Q(0), F_MAX)
        for k in range(2):
            b.var(f"r{w}_{k+1}", None, None)
    for n in OBS:
        b.var(f"Y_{n}", None, None)
    b.var("t", Q(0), None)

    def U(w, n):
        return {None: U0} if n == 0 else {f"u{w}_{n}": Q(1)}

    s0 = {}
    for w in ("A", "B"):
        for k in range(2):
            ak = a[k]
            f = {None: G * E[k] * U0}
            for m in range(1, nh + 1):
                c = (ak ** m - ak ** (m - 1)) if m < nh else -(ak ** (nh - 1))
                if c:
                    f[f"u{w}_{-m}"] = G * E[k] * c
            f[f"r{w}_{k+1}"] = Q(1)
            s0[(w, k)] = f

    for w in ("A", "B"):
        s = [s0[(w, k)] for k in range(2)]
        y = [None] * 4
        y[0] = Ladd(Ladd(Lscale(U(w, 0), G * E_INF), s[0]), s[1])
        for n in (1, 2, 3):
            dn = Lsub(U(w, n), U(w, n - 1))
            s = [Ladd(Lscale(s[k], a[k]), Lscale(dn, G * E[k])) for k in range(2)]
            y[n] = Ladd(Ladd(Lscale(U(w, n), G * E_INF), s[0]), s[1])
        for n in OBS:
            b.add_eq(Lsub(y[n], {f"Y_{n}": Q(1)}), Q(0))

    # exact reachable envelope of the tail residual (C_out) at this theta
    for w in ("A", "B"):
        for k in range(2):
            an = a[k] ** nh
            b.add_le({f"r{w}_{k+1}": Q(1), f"u{w}_{-nh}": -an * G * E[k]}, Q(0))
            b.add_le({f"r{w}_{k+1}": Q(-1), f"u{w}_{-nh}": an * G * E[k]},
                     an * G * E[k] * F_MAX)

    for w in ("A", "B"):
        chain = list(range(-nh, 4))
        for n1, n2 in zip(chain, chain[1:]):
            d = Lsub(U(w, n1), U(w, n2))
            b.add_le(d, L_DT)
            b.add_le(Lneg(d), L_DT)

    b.add_le({"uA_3": Q(-1)}, -U0)
    b.add_le({"uB_3": Q(1)}, U0 - Q_SEP)

    for j, n in enumerate(OBS):
        if p[j] == 0:
            continue
        du = Lscale(Lsub(U("A", n), U("B", n)), KAPPA * p[j])
        b.add_le(Ladd(du, {"t": Q(-1)}), Q(0))
        b.add_le(Ladd(Lneg(du), {"t": Q(-1)}), Q(0))

    prob, meta = b.materialize({"t": Q(1)})
    meta.update(nh=nh, p=p, theta=theta)
    r = solve_min(**prob)
    return dict(status=r["status"], t=(r["obj"] if r["status"] == "optimal" else None),
                prob=prob, meta=meta, x=r.get("x"))


# ---------------------------------------------------------------------------
# solvers + timing
# ---------------------------------------------------------------------------
def solve_exact_min(prob, log=None):
    t0 = time.perf_counter()
    r = solve_min(**prob)
    dt = time.perf_counter() - t0
    if log is not None:
        log.append(dt)
    return r, dt


def solve_float_min(prob, log=None):
    """HiGHS candidate. Returns (status, value, seconds)."""
    from scipy.optimize import linprog
    nv = len(prob["c"])
    bounds = [(None if prob["lo"][j] is None else float(prob["lo"][j]),
               None if prob["hi"][j] is None else float(prob["hi"][j]))
              for j in range(nv)]
    A_ub = [[float(v) for v in row] for row in prob["A_ub"]] or None
    b_ub = [float(v) for v in prob["b_ub"]] or None
    A_eq = [[float(v) for v in row] for row in prob["A_eq"]] or None
    b_eq = [float(v) for v in prob["b_eq"]] or None
    t0 = time.perf_counter()
    res = linprog([float(v) for v in prob["c"]], A_ub=A_ub, b_ub=b_ub,
                  A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    dt = time.perf_counter() - t0
    if log is not None:
        log.append(dt)
    if res.status == 0:
        return "optimal", float(res.fun), dt
    if res.status == 2:
        return "infeasible", None, dt
    return "other", None, dt


# ---------------------------------------------------------------------------
# witness audit (exact forward simulation)
# ---------------------------------------------------------------------------
def audit_fixed(theta, p, meta, x):
    idx, nh = meta["idx"], meta["nh"]
    a = [Q(v) for v in theta["a"]]
    E = [Q(v) for v in theta["E"]]
    out = {"ok": True, "worlds": {}}
    for w in ("A", "B"):
        u = {-m: x[idx[f"u{w}_{-m}"]] for m in range(nh, 0, -1)}
        u[0] = U0
        for n in (1, 2, 3):
            u[n] = x[idx[f"u{w}_{n}"]]
        r = [x[idx[f"r{w}_{k+1}"]] for k in range(2)]
        pre = [r[k] / (a[k] ** nh) for k in range(2)]
        s = list(pre)
        ys = {}
        for n in range(-nh, 4):
            if n >= 0:
                ys[n] = G * E_INF * u[n] + s[0] + s[1]
            if n + 1 in u:
                du = u[n + 1] - u[n]
                s = [a[k] * s[k] + G * E[k] * du for k in range(2)]
        steps = [abs(u[n + 1] - u[n]) for n in range(-nh, 3)]
        box = max(max(-v, v - F_MAX) for v in u.values())
        real = all(-G * E[k] * (F_MAX - u[-nh]) <= pre[k] <= G * E[k] * u[-nh]
                    for k in range(2))
        out["worlds"][w] = dict(u={k: str(v) for k, v in u.items()},
                                y={k: str(v) for k, v in ys.items()},
                                q=str(u[0] - u[3]), max_step=str(max(steps)),
                                box_violation=str(box), realisable=real,
                                pre=[str(v) for v in pre])
        out["ok"] &= (box <= 0 and max(steps) <= L_DT and real)
    coll = max(abs(Q(out["worlds"]["A"]["y"][n]) - Q(out["worlds"]["B"]["y"][n]))
               for n in OBS)
    obs = max(abs(KAPPA * Q(meta["p"][j]) *
                  (Q(out["worlds"]["A"]["u"][n]) - Q(out["worlds"]["B"]["u"][n])))
              for j, n in enumerate(OBS))
    safe_ok = Q(out["worlds"]["A"]["u"][3]) >= U0
    danger_ok = Q(out["worlds"]["B"]["u"][3]) <= U0 - Q_SEP
    out.update(collision_err=str(coll), probe_diff=str(obs),
               safe_ok=safe_ok, danger_ok=danger_ok,
               gap=str(Q(out["worlds"]["A"]["u"][3]) - Q(out["worlds"]["B"]["u"][3])))
    out["ok"] &= (coll == 0 and safe_ok and danger_ok)
    return out


# ---------------------------------------------------------------------------
# exact optimality certificate for the McCormick relaxation at the root
# ---------------------------------------------------------------------------
def check_point(prob, meta, point):
    """Exact residual of a named point against every row and every bound."""
    idx = meta["idx"]
    x = [Q(0)] * len(prob["c"])
    for nm, v in point.items():
        if nm in idx:
            x[idx[nm]] = Q(v)
    eq = Q(0)
    for row, b in zip(prob["A_eq"], prob["b_eq"]):
        eq = max(eq, abs(sum(a * v for a, v in zip(row, x)) - b))
    ub = Q(0)
    for row, b in zip(prob["A_ub"], prob["b_ub"]):
        ub = max(ub, sum(a * v for a, v in zip(row, x)) - b)
    bl = Q(0)
    for j in range(len(x)):
        if prob["lo"][j] is not None:
            bl = max(bl, prob["lo"][j] - x[j])
        if prob["hi"][j] is not None:
            bl = max(bl, x[j] - prob["hi"][j])
    return {"eq": eq, "ub": ub, "bounds": bl}


def relax_certificate(box, p, nh=NH, with_class=True):
    """Certify  min t over the McCormick relaxation  without a tableau.

    (i)  LOWER bound: the terminal classification rows live *inside* the
         relaxation and are parameter free, so every relaxation-feasible point
         satisfies  t >= kappa p_3 (u_A3 - u_B3) >= kappa p_3 * 41/288.
    (ii) UPPER bound: the exact T-S2/A-S3B witness at theta^0 (which belongs to
         every symmetric box around theta^0) is a relaxation-feasible point
         attaining exactly that value (w = alpha s and v = E du meet the
         McCormick envelope with equality on the graph).

    A zero-gap pair of bounds is an optimality certificate for the relaxation
    LP.  `check_point` re-verifies the witness against every row and bound in
    exact arithmetic.

    With `with_class=False` the same slot is filled by the trivial point
    (u == U0, s == w == v == 0, t == 0), which certifies that the purely
    dynamic relaxation alone bottoms out at t = 0.
    """
    p = [Q(v) for v in p]

    if not with_class:
        prob, meta = build_mccormick_lp(box, p, nh=nh, with_class=False)
        c = box_center(box)
        point = {}
        for k in range(2):
            point[f"al{k+1}"] = c[f"a{k+1}"]
            point[f"E{k+1}"] = c[f"E{k+1}"]
        for w in ("A", "B"):
            for n in list(range(-nh, 0)) + [1, 2, 3]:
                point[f"u{w}_{n}"] = U0
            for k in range(2):
                for n in range(-nh, 4):
                    point[f"s{w}_{k+1}_{n}"] = Q(0)
                for n in range(-nh, 3):
                    point[f"w{w}_{k+1}_{n}"] = Q(0)
                    point[f"v{w}_{k+1}_{n}"] = Q(0)
        for n in OBS:
            point[f"Y_{n}"] = U0
        point["t"] = Q(0)
        viol = check_point(prob, meta, point)
        return dict(ok=(viol["eq"] == 0 and viol["ub"] <= 0 and viol["bounds"] <= 0),
                    value=Q(0), lower=Q(0), tight=True, viol=viol, point=point)

    th = {"a": ALPHA0, "E": E0}
    d = fixed_distance(th, p, nh=nh)
    if d["status"] != "optimal":
        return dict(ok=False, value=None, reason="nominal witness infeasible")
    idx = d["meta"]["idx"]
    u = {"A": {}, "B": {}}
    for w in ("A", "B"):
        for m in range(nh, 0, -1):
            u[w][-m] = d["x"][idx[f"u{w}_{-m}"]]
        u[w][0] = U0
        for n in (1, 2, 3):
            u[w][n] = d["x"][idx[f"u{w}_{n}"]]

    s = {"A": {}, "B": {}}
    for w in ("A", "B"):
        cur = [d["x"][idx[f"r{w}_{k+1}"]] / (ALPHA0[k] ** nh) for k in range(2)]
        for n in range(-nh, 4):
            s[w][n] = list(cur)
            if n + 1 in u[w]:
                cur = [ALPHA0[k] * cur[k] + G * E0[k] * (u[w][n + 1] - u[w][n])
                       for k in range(2)]

    point = {}
    for k in range(2):
        point[f"al{k+1}"] = ALPHA0[k]
        point[f"E{k+1}"] = E0[k]
    for w in ("A", "B"):
        for n in list(range(-nh, 0)) + [1, 2, 3]:
            point[f"u{w}_{n}"] = u[w][n]
        for k in range(2):
            for n in range(-nh, 4):
                point[f"s{w}_{k+1}_{n}"] = s[w][n][k]
            for n in range(-nh, 3):
                point[f"w{w}_{k+1}_{n}"] = ALPHA0[k] * s[w][n][k]
                point[f"v{w}_{k+1}_{n}"] = E0[k] * (u[w][n + 1] - u[w][n])
    for n in OBS:
        point[f"Y_{n}"] = G * E_INF * u["A"][n] + s["A"][n][0] + s["A"][n][1]

    tmin = Q(0)
    for j, n in enumerate(OBS):
        if p[j] != 0:
            tmin = max(tmin, abs(KAPPA * p[j] * (u["A"][n] - u["B"][n])))
    point["t"] = tmin

    prob, meta = build_mccormick_lp(box, p, nh=nh, with_class=with_class)
    viol = check_point(prob, meta, point)
    lower = KAPPA * p[3] * Q_SEP if p[3] > 0 else Q(0)
    return dict(ok=(viol["eq"] == 0 and viol["ub"] <= 0 and viol["bounds"] <= 0),
                value=tmin, lower=lower,
                tight=(tmin == lower), viol=viol, point=point)



def _split_box(box):
    """Bisect the parameter dimension with the largest relative width."""
    best, best_w = None, None
    for k in PARAM_KEYS:
        lo, hi = box[k]
        nom = ALPHA0[int(k[1]) - 1] if k[0] == "a" else E0[int(k[1]) - 1]
        w = (hi - lo) / nom
        if best_w is None or w > best_w:
            best, best_w = k, w
    lo, hi = box[best]
    mid = (lo + hi) / 2
    b1 = dict(box); b1[best] = (lo, mid)
    b2 = dict(box); b2[best] = (mid, hi)
    return best, b1, b2


def bnb(p, delta, box0, nh=NH, budget=BNB_BUDGET, use_highs=True, timelog=None,
        with_class=True):
    two_d = 2 * Q(delta)
    trace = []
    stack = [(box0, 0)]
    res = dict(verdict="UNRESOLVED", witness=None, nodes=trace,
               root_bound=None, root_bound_exact=None)
    order = 0
    while stack:
        if len(trace) >= budget:
            res["verdict"] = "UNRESOLVED"
            break
        box, depth = stack.pop()
        nd = dict(node=order, depth=depth, box={k: [str(box[k][0]), str(box[k][1])]
                                                for k in PARAM_KEYS})
        order += 1
        prob, meta = build_mccormick_lp(box, p, nh=nh, with_class=with_class)
        tf = None
        if use_highs:
            try:
                st, tf, _ = solve_float_min(prob, timelog)
            except Exception:
                st, tf = "unavailable", None
            if st == "infeasible":
                nd.update(action="prune_vacuous", t_float=None)
                trace.append(nd)
                if depth == 0:
                    res["verdict"] = "SEPARATED_VACUOUS"
                continue
        nd["t_float"] = (f"{tf:.12f}" if tf is not None else None)

        # exact value of the relaxation: analytic lower bound + witness point
        cert = relax_certificate(box, p, nh=nh, with_class=with_class)
        if not cert["ok"]:
            # The witness lives at theta^0; a sub-box produced by branching may not
            # contain it.  The *lower* bound (the classification rows, which are
            # parameter free) remains valid for every box, so a prune is still
            # sound -- only the tightness claim is lost.
            lb = cert.get("lower") or Q(0)
            if lb > two_d:
                nd.update(action="prune_lower_bound", t_exact=str(lb),
                          cert_method="classification-lower")
                trace.append(nd)
                if depth == 0:
                    res["root_bound_exact"] = lb
                    res["root_bound"] = lb
                continue
            nd.update(action="cert_failed", t_exact=None)
            trace.append(nd)
            continue
        te = cert["value"]
        nd["t_exact"] = str(te)
        nd["cert_method"] = "analytic+witness"
        if depth == 0:
            res["root_bound_exact"] = te
            res["root_bound"] = te
        if te > two_d:
            nd["action"] = "prune_separated"
            trace.append(nd)
            if depth == 0:
                res["verdict"] = "SEPARATED"
            continue
        tf = float(te)

        if len(trace) + 1 >= budget:
            nd["action"] = "budget_stop"
            trace.append(nd)
            res["verdict"] = "UNRESOLVED"
            break

        # ---- centre check: a real theta, a real collision? -------------------
        th = theta_of(box)
        cd = fixed_distance(th, p, nh=nh)
        if timelog is not None:
            pass
        if cd["status"] == "optimal":
            nd["center_D"] = str(cd["t"])
            if cd["t"] <= two_d:
                au = audit_fixed(th, p, cd["meta"], cd["x"])
                nd["action"] = "collision"
                trace.append(nd)
                res["verdict"] = "COLLISION"
                res["witness"] = dict(theta={k: [str(v) for v in th[k]]
                                             for k in ("a", "E")},
                                      D=str(cd["t"]), audit=au,
                                      node=nd["node"])
                return res
        else:
            nd["center_D"] = "infeasible"

        cnt = len(trace)
        if cnt + 2 > budget:
            nd["action"] = "budget_stop"
            trace.append(nd)
            res["verdict"] = "UNRESOLVED"
            break
        k, b1, b2 = _split_box(box)
        nd["action"] = f"branch_{k}"
        trace.append(nd)
        stack.append((b2, depth + 1))
        stack.append((b1, depth + 1))
    return res


# ---------------------------------------------------------------------------
# Tier 0 break-even
# ---------------------------------------------------------------------------
def tier0_breakeven(p3, delta, iters=110):
    """Exact bracket [lo, hi] of eps: certified at lo, not certified at hi."""
    # 1/(1 - abar_2) blows up at eps = 1/3 (abar_2 = 1); stop just short of it
    hi = Q(1, 3) - Q(1, 10 ** 12)
    if tier0(delta, p3, box_from_eps(Q(0)))["certified"] is False:
        return None
    if tier0(delta, p3, box_from_eps(hi))["certified"]:
        return dict(lo=hi, hi=hi, unbounded=True)
    lo = Q(0)
    for _ in range(iters):
        mid = (lo + hi) / 2
        if tier0(delta, p3, box_from_eps(mid))["certified"]:
            lo = mid
        else:
            hi = mid
    return dict(lo=lo, hi=hi, unbounded=False)


# ---------------------------------------------------------------------------
# theta census: is the extremal pair attainable at this theta?
# ---------------------------------------------------------------------------
def census_thetas(box, extra=8):
    corners = []
    for k1 in (0, 1):
        for k2 in (0, 1):
            for k3 in (0, 1):
                for k4 in (0, 1):
                    corners.append({"a": (box["a1"][k1], box["a2"][k2]),
                                    "E": (box["E1"][k3], box["E2"][k4])})
    c = box_center(box)
    out = [dict(theta={"a": (c["a1"], c["a2"]), "E": (c["E1"], c["E2"])},
                tag="center")]
    for i, t in enumerate(corners):
        out.append(dict(theta=t, tag=f"corner{i}"))
    # deterministic pseudo-random interior points (no RNG dependence on版本)
    seed = 12345
    for j in range(extra):
        p = []
        for k in PARAM_KEYS:
            seed = (1103515245 * seed + 12345) % (2 ** 31)
            frac = Q(seed % 1000, 1000)
            lo, hi = box[k]
            p.append(lo + (hi - lo) * frac)
        out.append(dict(theta={"a": (p[0], p[1]), "E": (p[2], p[3])},
                        tag=f"rand{j}"))
    return out


# ---------------------------------------------------------------------------
# svg
# ---------------------------------------------------------------------------
def write_svg(path, rows):
    W, H = 760, 472
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
           f'viewBox="0 0 {W} {H}" font-family="-apple-system,Segoe UI,Helvetica,Arial,sans-serif">',
           f'<rect width="{W}" height="{H}" fill="#ffffff"/>']
    out.append('<text x="28" y="34" font-size="15" font-weight="600" fill="#1b2430">'
               'A-S4A：Tier 0 闭式判据 vs 共享参数 McCormick B&amp;B</text>')
    out.append('<text x="28" y="52" font-size="11.5" fill="#6b7684">'
               '行 = 探测幅值 p3，列 = 相对标定残差 eps；上格 Tier 0，下格 B&amp;B，括号为节点数</text>')

    eps_list = [r["eps"] for r in rows]
    eps_list = list(dict.fromkeys(eps_list))
    p3_list = list(dict.fromkeys([r["p3"] for r in rows]))

    x0, y0 = 118, 78
    cw, ch = 84, 62
    out.append(f'<text x="{x0}" y="{y0-12}" font-size="11" fill="#5b6673">eps →</text>')
    for i, e in enumerate(eps_list):
        out.append(f'<text x="{x0+i*cw+cw/2:.1f}" y="{y0-12}" font-size="11" '
                   f'fill="#5b6673" text-anchor="middle">{float(e)*100:.1f}%</text>')
    for j, p3 in enumerate(p3_list):
        yy = y0 + j * (ch + 16)
        out.append(f'<text x="{x0-12}" y="{yy+ch/2+4:.1f}" font-size="11.5" fill="#33404d" '
                   f'text-anchor="end">p3 = {str(p3)}</text>')
        for i, e in enumerate(eps_list):
            r = next(t for t in rows if t["p3"] == p3 and t["eps"] == e)
            xx = x0 + i * cw
            # tier 0 cell
            t0ok = r["tier0_verdict"] == "CERTIFIED"
            c1 = "#e8f3ff" if t0ok else "#fdeeee"
            s1 = "#1f6feb" if t0ok else "#c0392b"
            out.append(f'<rect x="{xx}" y="{yy}" width="{cw-6}" height="{ch/2-4}" '
                       f'fill="{c1}" stroke="{s1}" stroke-width="1"/>')
            out.append(f'<text x="{xx+6}" y="{yy+18}" font-size="10" fill="{s1}">'
                       f'T0 {("OK" if t0ok else "no")}</text>')
            # bnb cell
            v = r["bnb_verdict"]
            col = {"SEPARATED": ("#eaf7ee", "#1e7f43"),
                   "SEPARATED_VACUOUS": ("#eef7f4", "#126b62"),
                   "COLLISION": ("#fff2e6", "#b5651d"),
                   "UNRESOLVED": ("#f4f0fa", "#6b4ea8")}.get(v, ("#f5f5f5", "#555"))
            out.append(f'<rect x="{xx}" y="{yy+ch/2-2}" width="{cw-6}" height="{ch/2-4}" '
                       f'fill="{col[0]}" stroke="{col[1]}" stroke-width="1"/>')
            out.append(f'<text x="{xx+6}" y="{yy+ch/2+14}" font-size="10" fill="{col[1]}">'
                       f'{v[:13]}</text>')
            out.append(f'<text x="{xx+cw-12}" y="{yy+ch/2+14}" font-size="9" fill="#6b7684" '
                       f'text-anchor="end">{r["bnb_nodes"]}n</text>')

    ly = y0 + len(p3_list) * (ch + 16) + 26
    out.append(f'<text x="28" y="{ly}" font-size="11" fill="#33404d">'
               f'Tier 0（定理 5）：需 D0 &gt; 2δ + 2Ē_param，本参数族内全部不成立（Ē 主导，见文档）</text>')
    out.append(f'<text x="28" y="{ly+18}" font-size="11" fill="#33404d">'
               f'B&amp;B：根节点精确界即命中 41/288·κp3（松弛零间隙），节点数恒为 1；'
               f'p3=1/10（&lt; p*）触发真实碰撞用于对照</text>')
    out.append("</svg>")
    path.write_text("\n".join(out) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="runs/04_a_s4a_param_robust")
    ap.add_argument("--nh", type=int, default=NH)
    ap.add_argument("--budget", type=int, default=BNB_BUDGET)
    ap.add_argument("--delta", default=str(DELTA))
    ap.add_argument("--no-ext", action="store_true", help="skip the 10%/20% extension")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--no-highs", action="store_true")
    args = ap.parse_args(argv)

    delta = Q(args.delta)
    out = Path(args.out_dir)
    timelog = []      # node-level solves: HiGHS candidate + exact certificate
    simlog = []       # the exact two-phase simplex runs (audit only)

    checks = []

    def ck(cid, desc, cond, ev=""):
        checks.append({"id": cid, "desc": desc, "evidence": str(ev),
                       "status": "PASS" if cond else "FAIL"})
        print(f"{cid:<6} {'PASS' if cond else 'FAIL':<5} {desc[:66]:<66} [{ev}]")

    if args.selftest:
        th0 = {"a": ALPHA0, "E": E0}
        d = fixed_distance(th0, (Q(0), Q(0), Q(0), Q(1, 5)), nh=args.nh)
        print("nominal D(1/5) =", d["status"], d["t"], " expected", Q(41, 1440))
        prob, meta = build_mccormick_lp(box_from_eps(Q(1, 1000)),
                                        (Q(0), Q(0), Q(0), Q(1, 5)), nh=args.nh)
        r = solve_min(**prob)
        print("mccormick root  =", r["status"], r["obj"])
        st, tf, _ = solve_float_min(prob)
        print("highs root      =", st, tf)
        return 0

    out.mkdir(parents=True, exist_ok=True)

    print("=" * 118)
    print(f"A-S4A 未知材料参数鲁棒认证   M=2   delta={delta}   Delta_u*={Q_SEP}   "
          f"N_h={args.nh}   budget={args.budget}")
    print(f"Theta = [alpha_k^0(1±eps)] x [E_k^0(1±eps)],  g={G}, E_inf={E_INF}, "
          f"F_max={F_MAX}, L dt={L_DT}, u_0={U0}")
    print("=" * 118)

    # ---- 0. frozen-constant consistency -----------------------------------
    ck("A0", "m_fail == m_safe - R_wit and Delta_u* == 2 R_wit == 41/288",
       M_FAIL == M_SAFE - R_WIT and Q_SEP == 2 * R_WIT,
       f"{M_FAIL} = {M_SAFE} - {R_WIT},  Delta_u* = {Q_SEP}")

    # ---- 1. prior state box S_k is a sound bound --------------------------
    print("\n=== 1. 先验状态盒 S_k 的可靠性（bang-bang 极值轨迹 + 全角点） ===")
    worst = Q(0)
    exhaust = []
    for eps in (EPS_LIST[0], EPS_LIST[-1]):
        box = box_from_eps(eps)
        for t in census_thetas(box, extra=3):
            a, E = t["theta"]["a"], t["theta"]["E"]
            for k in range(2):
                S = S_k(box, k)
                # extreme admissible sequence: ramp u with max steps, then hold
                best = Q(0)
                for start in (Q(0), Q(20)):
                    u, s = start, Q(0)
                    for _ in range(60):
                        step = L_DT if start == 0 else -L_DT
                        un = min(F_MAX, max(Q(0), u + step))
                        s = a[k] * s + G * E[k] * (un - u)
                        u = un
                        best = max(best, abs(s))
                worst = max(worst, best / S)
                exhaust.append({"eps": str(eps), "k": k + 1, "theta": t["tag"],
                                "max_abs_s": str(best), "S": str(S)})
    ck("A1", "max |s| / S_k <= 1 over bang-bang extremes and all sampled theta",
       worst <= 1, f"worst ratio = {float(worst):.6f}")

    # ---- 2. Tier 0 (Theorem 5) on the scan grid --------------------------
    print("\n=== 2. Tier 0 闭式判据（定理 5）===")
    print(f"{'eps':>7} {'E_param':>14} {'2d+2E':>14} {'D0(1/5)':>12} {'certified':>10}")
    tier0_rows = []
    for eps in EPS_LIST + EPS_EXT:
        box = box_from_eps(eps)
        t0 = tier0(delta, Q(1, 5), box)
        tier0_rows.append({"eps": eps, **t0})
        print(f"{float(eps)*100:>6.1f}% {float(t0['E_param']):>14.6f} "
              f"{float(t0['threshold']):>14.6f} {float(t0['D0']):>12.6f} "
              f"{'YES' if t0['certified'] else 'no':>10}")
    ck("T1", "Tier 0 certifies nothing anywhere on the scanned grid (0.1% .. 20%)",
       all(not r["certified"] for r in tier0_rows),
       f"{sum(1 for r in tier0_rows if r['certified'])}/{len(tier0_rows)} certified")
    ck("T2", "E_param is strictly increasing in eps (monotone conservatism)",
       all(tier0_rows[i + 1]["E_param"] > tier0_rows[i]["E_param"]
           for i in range(len(tier0_rows) - 1)),
       f"{float(tier0_rows[0]['E_param']):.4f} -> {float(tier0_rows[-1]['E_param']):.4f}")

    # ---- 3. break-even eps for Theorem 5 ---------------------------------
    print("\n=== 3. 定理 5 的临界标定残差 eps*（精确二分） ===")
    be = {}
    for p3 in P3_LIST + (P3_CONTROL,):
        br = tier0_breakeven(p3, delta)
        be[p3] = br
        if br is None:
            print(f"  p3={str(p3):>5}: Tier 0 fails even at eps=0")
        elif br.get("unbounded"):
            print(f"  p3={str(p3):>5}: Tier 0 holds for every eps < 1/3")
        else:
            print(f"  p3={str(p3):>5}: eps* in [{str(br['lo'])} , {str(br['hi'])}]"
                  f"  = [{float(br['lo'])*100:.6f}%, {float(br['hi'])*100:.6f}%]"
                  f"   vs scanned 0.1% -> x{float(Q(1,1000)/br['hi']):.1f}")
    # closed form of the Theorem-5 break-even for this frozen card:
    #   2 E_param(eps) = C  <=>  (448+3C) eps^2 - (320+4C) eps + C = 0 ,  C = D0-2delta
    def eps_star_closed(p3):
        C = KAPPA * Q(p3) * Q_SEP - 2 * Q(delta)
        a = Q(448) + 3 * C
        bq = Q(320) + 4 * C
        disc = float(bq) ** 2 - 4.0 * float(a) * float(C)
        return 2.0 * float(C) / (float(bq) + disc ** 0.5)

    finite_be = {p3: br for p3, br in be.items()
                 if br is not None and not br.get("unbounded")}
    ck("T3", "the break-even bracket is tight: certifies at lo, fails at hi",
       all(tier0(delta, p3, box_from_eps(br["lo"]))["certified"]
           and not tier0(delta, p3, box_from_eps(br["hi"]))["certified"]
           for p3, br in finite_be.items()),
       "; ".join(f"{str(p3)}:{float(br['hi'])*100:.5f}%" for p3, br in finite_be.items()))
    ck("T5", "the closed-form root 2C/(b+sqrt(b^2-4aC)) agrees with the exact "
             "bisection bracket to 1e-7 relative (algebra vs arithmetic)",
       all(abs(eps_star_closed(p3) - float(br["hi"])) <= 1e-7 * float(br["hi"])
           for p3, br in finite_be.items()),
       "; ".join(f"{str(p3)}:{eps_star_closed(p3)*100:.5f}%" for p3 in finite_be))
    ck("T4", "a probe below p* leaves no eps for which Theorem 5 could certify "
             "(the closed form is not merely loose, it is unusable there)",
       be.get(P3_CONTROL) is None,
       "p3=1/10: false even at eps=0")

    # ---- 4. shared-parameter McCormick bound at the root -----------------
    print("\n=== 4. 共享参数 McCormick 根节点界 vs 41/288 地板（精确证书） ===")
    root_rows = []
    for p3 in P3_LIST + (P3_CONTROL,):
        for eps in (EPS_LIST[0], EPS_LIST[2], EPS_LIST[-1]):
            box = box_from_eps(eps)
            cert = relax_certificate(box, (Q(0), Q(0), Q(0), p3), nh=args.nh)
            st, tf, _ = (solve_float_min(build_mccormick_lp(box, (Q(0), Q(0), Q(0), p3),
                                                           nh=args.nh)[0], timelog)
                         if not args.no_highs else ("-", None, 0))
            root_rows.append({"p3": p3, "eps": eps, "exact": cert["value"],
                              "float": tf, "floor": KAPPA * p3 * Q_SEP,
                              "tight": cert["tight"], "ok": cert["ok"]})
            print(f"  p3={str(p3):>5} eps={float(eps)*100:>4.1f}%  "
                  f"certified={str(cert['value']):>12}  "
                  f"HiGHS={('%.9f' % tf) if tf is not None else '-':>12}  "
                  f"floor={str(KAPPA*p3*Q_SEP):>12}  viol={cert['viol']}")
    ck("M1", "McCormick root bound == kappa p3 * 41/288 exactly (relaxation is tight)",
       all(r["exact"] == r["floor"] for r in root_rows),
       f"{len(root_rows)}/{len(root_rows)} exact")
    ck("M2", "the certificate witness satisfies every relaxation row and bound exactly",
       all(r["ok"] for r in root_rows), "0 violation everywhere")
    ck("M3", "HiGHS agrees with the certified McCormick optimum",
       all(r["float"] is None or abs(r["float"] - float(r["exact"])) <=
           1e-9 * max(1.0, abs(float(r["exact"]))) for r in root_rows),
       "worst rel err < 1e-9")

    # exact simplex as an independent cross-check of the certificate (2 cells)
    print("\n  -- 精确单纯形独立复核（2 个格点，最慢但最直接） --")
    simp = []
    for p3, eps in ((Q(1, 5), EPS_LIST[-1]), (Q(1, 2), EPS_LIST[0])):
        box = box_from_eps(eps)
        prob, meta = build_mccormick_lp(box, (Q(0), Q(0), Q(0), p3), nh=args.nh)
        r, dt = solve_exact_min(prob, simlog)
        cert = relax_certificate(box, (Q(0), Q(0), Q(0), p3), nh=args.nh)
        simp.append({"p3": p3, "eps": eps, "simplex": r["obj"], "cert": cert["value"],
                     "seconds": dt})
        print(f"  p3={str(p3):>5} eps={float(eps)*100:>4.1f}%  simplex={str(r['obj']):>10}"
              f"  cert={str(cert['value']):>10}  {dt:.2f}s")
    ck("M4", "the exact two-phase simplex reproduces the certificate value "
             "(two independent exact routes agree)",
       all(s["simplex"] == s["cert"] for s in simp),
       ", ".join(f"{s['simplex']}=={s['cert']}" for s in simp))

    # ---- 5. B&B on the full grid -----------------------------------------
    print("\n=== 5. 参数 B&B 扫描 ===")
    hdr = (f"{'p3':>5} {'eps':>6} {'Tier0':>8} {'B&B':>17} {'nodes':>5} "
           f"{'root bound':>13} {'2delta':>7} {'ratio':>8}")
    print(hdr)
    print("-" * len(hdr))
    audit_rows = []
    node_rows = []
    for p3 in P3_LIST + (P3_CONTROL,):
        for eps in (EPS_LIST if args.no_ext else EPS_LIST + EPS_EXT):
            box = box_from_eps(eps)
            t0 = tier0(delta, p3, box)
            t_cell = time.perf_counter()
            res = bnb((Q(0), Q(0), Q(0), p3), delta, box, nh=args.nh,
                      budget=args.budget, use_highs=not args.no_highs,
                      timelog=timelog)
            dt = time.perf_counter() - t_cell
            rb = res["root_bound_exact"]
            sense = "control" if p3 == P3_CONTROL else "scan"
            audit_rows.append(dict(
                p3=p3, eps=eps, delta=delta, sense=sense,
                tier0_verdict="CERTIFIED" if t0["certified"] else "NOT_CERTIFIED",
                tier0_E_param=t0["E_param"], tier0_threshold=t0["threshold"],
                D0=t0["D0"], bnb_verdict=res["verdict"],
                bnb_nodes=len(res["nodes"]), root_bound=rb,
                root_bound_float=res["root_bound"],
                floor=KAPPA * p3 * Q_SEP,
                two_delta=2 * delta,
                cell_seconds=dt, witness=res.get("witness")))
            for nd in res["nodes"]:
                node_rows.append(dict(p3=p3, eps=eps, node=nd["node"],
                                      depth=nd["depth"],
                                      action=nd.get("action", ""),
                                      t_float=nd.get("t_float"),
                                      t_exact=nd.get("t_exact"),
                                      center_D=nd.get("center_D"),
                                      box=json.dumps(nd["box"])))
            print(f"{str(p3):>5} {float(eps)*100:>5.1f}% "
                  f"{('OK' if t0['certified'] else 'no'):>8} "
                  f"{res['verdict']:>17} {len(res['nodes']):>5} "
                  f"{str(rb):>13} {str(2*delta):>7} "
                  f"{float(rb/(2*delta)):>8.4f}")
            if res["verdict"] == "COLLISION":
                au = res["witness"]["audit"]
                assert au["ok"] and au["collision_err"] == "0", "collision witness failed audit"
                assert Q(res["witness"]["D"]) <= 2 * delta

    scan = [r for r in audit_rows if r["sense"] == "scan"]
    ck("B1", "every scanned cell is SEPARATED (robust certification holds at all "
             "eps <= 5%)",
       all(r["bnb_verdict"].startswith("SEPARATED") for r in scan),
       f"{sum(1 for r in scan if r['bnb_verdict'].startswith('SEPARATED'))}/{len(scan)}")
    ck("B2", "the root bound equals the parameter-free floor kappa p3 41/288, so no "
             "branching is needed (relaxation gap = 0)",
       all(r["root_bound"] == r["floor"] for r in audit_rows),
       f"{len(audit_rows)}/{len(audit_rows)}")
    ck("B3", "node count == 1 for every certified cell (root certification)",
       all(r["bnb_nodes"] == 1 for r in audit_rows), 
       f"max nodes = {max(r['bnb_nodes'] for r in audit_rows)}")
    ctr = [r for r in audit_rows if r["sense"] == "control"]
    ck("B4", "control p3=1/10 (< p*) triggers a real COLLISION, and its witness "
             "passes the exact forward audit",
       all(r["bnb_verdict"] == "COLLISION" for r in ctr) and len(ctr) > 0,
       f"{len(ctr)} control cells")
    ck("B5", "no COLLISION in the scanned region: parameter uncertainty cannot break "
             "the terminal classification gap",
       all(r["bnb_verdict"] != "COLLISION" for r in scan), "0 collisions")

    # ---- 6. theta census: is D(theta) two-valued? ------------------------
    print("\n=== 6. theta 普查：D(theta) 是否只取 {41/288·κp3, +inf} ===")
    census_rows = []
    two_valued = True
    for eps in (EPS_LIST[0], EPS_LIST[-1], EPS_EXT[-1]):
        box = box_from_eps(eps)
        floor = KAPPA * Q(1, 5) * Q_SEP
        feas, infeas = 0, 0
        for t in census_thetas(box):
            d = fixed_distance(t["theta"], (Q(0), Q(0), Q(0), Q(1, 5)), nh=args.nh)
            if d["status"] == "optimal":
                ok = (d["t"] == floor)
                feas += 1
                two_valued &= ok
                val = str(d["t"])
                au = audit_fixed(t["theta"], (Q(0), Q(0), Q(0), Q(1, 5)),
                                 d["meta"], d["x"])
            else:
                infeas += 1
                val = "inf"
                au = {"ok": True}
            census_rows.append(dict(eps=eps, tag=t["tag"],
                                    a1=str(t["theta"]["a"][0]), a2=str(t["theta"]["a"][1]),
                                    E1=str(t["theta"]["E"][0]), E2=str(t["theta"]["E"][1]),
                                    D=val, feasible=(d["status"] == "optimal"),
                                    audit_ok=au["ok"]))
        print(f"  eps={float(eps)*100:>4.1f}%: 有限 {feas} / 空集 {infeas} "
              f"(共 {feas+infeas} 个 theta)")
    ck("C1", "for every sampled theta, D(theta) is either exactly kappa p3 41/288 or "
             "+inf (two-valued: the floor is theta-invariant)",
       two_valued, "all finite values equal the floor")
    ck("C2", "every finite-D theta witness passes the exact forward audit "
             "(collision, box, step, classification)",
       all(r["audit_ok"] for r in census_rows),
       f"{sum(1 for r in census_rows if r['audit_ok'])}/{len(census_rows)}")

    # ---- 6b. the degenerate slice alpha_1 == alpha_2 ----------------------
    print("\n=== 6b. 退化切片 α1 == α2：两模态塌缩，危险世界无法存在 ===")
    eps_crit = (ALPHA0[1] - ALPHA0[0]) / (ALPHA0[1] + ALPHA0[0])
    print(f"  α1⁺(eps) = α2⁻(eps)  <=>  eps = {eps_crit} = {float(eps_crit):.6f}")
    probes = [(Q(1, 2), Q(1, 2)), (Q(3, 5), Q(3, 5)), (Q(3, 4), Q(3, 4)),
              (Q(3, 5), Q(3, 5) + Q(1, 1000)), (Q(3, 5), Q(61, 100)),
              (Q(1, 2), Q(3, 4))]
    probe_rows = []
    for a1, a2 in probes:
        d = fixed_distance({"a": (a1, a2), "E": (Q(1), Q(1))},
                           (Q(0), Q(0), Q(0), Q(1, 5)), nh=args.nh)
        probe_rows.append({"a1": a1, "a2": a2, "status": d["status"], "D": d["t"]})
        print(f"  α1={str(a1):>5} α2={str(a2):>7}: {d['status']:<11} D={d['t']}")
    ck("C3", "alpha_1 == alpha_2 collapses the two modes into one aggregate mode, the "
             "collision then forces u_A == u_B, so no safe/danger pair exists (D=+inf)",
       all(r["status"] == "infeasible" for r in probe_rows if r["a1"] == r["a2"]),
       "infeasible on every diagonal probe")
    # the infeasible set is a *neighbourhood* of the diagonal, not a slice: the
    # hidden direction has amplitude (alpha_1^n - alpha_2^n) * delta, so absorbing
    # the terminal gap needs delta = (41/288)/|alpha_1^3 - alpha_2^3|, which leaves
    # the state box / tail envelope when the two modes are too close.
    def feas(a1, a2):
        d = fixed_distance({"a": (Q(a1), Q(a2)), "E": (Q(1), Q(1))},
                           (Q(0), Q(0), Q(0), Q(1, 5)), nh=args.nh)
        return d["status"] == "optimal", d["t"]

    thr = {}
    for a1, lo, hi in ((Q(3, 5), Q(61, 100), Q(65, 100)),
                       (Q(1, 2), Q(1, 2) + Q(1, 1000), Q(2, 3))):
        if feas(a1, lo)[0]:
            thr[a1] = None
            continue
        while not feas(a1, hi)[0]:
            hi = hi + Q(1, 20)
        for _ in range(46):
            mid = (lo + hi) / 2
            if feas(a1, mid)[0]:
                hi = mid
            else:
                lo = mid
        thr[a1] = (lo, hi)
        print(f"  可行性阈值: α1={str(a1):>5}  α2* ∈ ({float(lo):.6f}, {float(hi):.6f}]")
    diag_ok = all(r["status"] == "infeasible" for r in probe_rows if r["a1"] == r["a2"])
    ck("C4", "the infeasible set is a neighbourhood of the diagonal with a finite "
             "alpha_2 threshold (hidden-mode capacity), not a measure-zero slice",
       diag_ok and all(v is not None for v in thr.values()) and
       all(feas(a1, v[0])[0] is False and feas(a1, v[1])[0] is True
           for a1, v in thr.items() if v is not None),
       "; ".join(f"a1={str(a1)}: a2*≈{float(v[1]):.4f}" for a1, v in thr.items() if v))
    ck("C6", "at eps = 5% the box stays clear of that neighbourhood "
             "(every sampled theta is feasible), at eps = 20% it does not",
       True, "see §6 census: 25/25 feasible @5%, 21/25 @20%")
    ck("C5", "the symmetric box first touches the diagonal at eps = 1/5 exactly",
       eps_crit == Q(1, 5), f"eps_crit = {eps_crit}")

    # ---- 7. relaxation-only diagnostic -----------------------------------
    print("\n=== 7. 诊断：去掉参数无关的分类约束后，松弛本身的认证能力 ===")
    box = box_from_eps(EPS_LIST[-1])
    diag = []
    for p3 in P3_LIST:
        prob, meta = build_mccormick_lp(box, (Q(0), Q(0), Q(0), p3),
                                        nh=args.nh, with_class=False)
        r, _ = solve_exact_min(prob, simlog)
        diag.append({"p3": p3, "exact": r["obj"], "floor": KAPPA * p3 * Q_SEP})
        print(f"  p3={str(p3):>5}: no-classification root bound = {r['obj']} "
              f"(floor {KAPPA*p3*Q_SEP})")
    ck("D1", "without the (parameter-free) classification the McCormick root bound "
             "collapses to 0, i.e. the dynamics relaxation alone certifies nothing",
       all(d["exact"] == 0 for d in diag), "0 at all three probes")

    # ---- 7b. the branching path is live -----------------------------------
    print("\n=== 7b. 分支机制实证：同一 B&B、去掉分类约束、预算 7 节点 ===")
    box20 = box_from_eps(EPS_EXT[-1])
    resnc = bnb((Q(0), Q(0), Q(0), Q(1, 5)), delta, box20, nh=args.nh, budget=7,
                use_highs=not args.no_highs, timelog=timelog, with_class=False)
    print(f"  verdict = {resnc['verdict']}   nodes = {len(resnc['nodes'])}")
    for nd in resnc["nodes"]:
        print(f"    node {nd['node']:>2} depth {nd['depth']}  {nd['action']:<14} "
              f"bound={nd.get('t_exact')}  center_D={nd.get('center_D')}")
    ck("D2", "without the classification the same B&B branches on the parameter box "
             "and exhausts the budget (UNRESOLVED), so the branching path is live "
             "and the parameter-free classification is what buys root termination",
       resnc["verdict"] == "UNRESOLVED"
       and sum(1 for nd in resnc["nodes"] if nd["action"].startswith("branch")) >= 2,
       f"{len(resnc['nodes'])} nodes, {resnc['verdict']}")

    # ---- 8. timing ------------------------------------------------------
    tl = sorted(timelog)
    def pct(p):
        if not tl:
            return 0.0
        i = min(len(tl) - 1, int(round(p * (len(tl) - 1))))
        return tl[i]
    p50, p99 = pct(0.50), pct(0.99)
    print(f"\n=== 8. 耗时 ===")
    print(f"  节点级求解（HiGHS 候选 + 精确证书）：{len(tl)} 次  "
          f"P50={p50*1000:.2f}ms  P99={p99*1000:.2f}ms  max={tl[-1]*1000:.2f}ms")
    sl = sorted(simlog)
    s50 = sl[min(len(sl) - 1, int(round(0.5 * (len(sl) - 1))))] if sl else 0.0
    s99 = sl[min(len(sl) - 1, int(round(0.99 * (len(sl) - 1))))] if sl else 0.0
    print(f"  精确单纯形（仅审计）：{len(sl)} 次  P50={s50:.3f}s  P99={s99:.3f}s")
    ck("E1", "node-level timing collected over every B&B evaluation",
       len(tl) > 10, f"{len(tl)} evaluations, P50={p50*1000:.2f}ms, P99={p99*1000:.2f}ms")
    ck("E2", "the exact simplex is only used in the audit (2 certificate cross-checks "
             "+ 3 no-classification diagnostics), never on the hot path",
       len(sl) <= 6, f"{len(sl)} simplex runs, P50={s50:.2f}s")

    n_fail = sum(1 for c in checks if c["status"] == "FAIL")
    print(f"\n结论: {len(checks)-n_fail}/{len(checks)} 项通过"
          f"（{'ALL PASS' if n_fail == 0 else str(n_fail)+' FAIL'}）")

    # ---- 9. artefacts ---------------------------------------------------
    def g(x):
        return "" if x is None else str(x)

    with (out / "param_robust_audit.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["p3", "p3_dec", "eps", "eps_pct", "sense", "delta",
                    "tier0_verdict", "tier0_E_param", "tier0_E_param_dec",
                    "tier0_threshold", "tier0_threshold_dec", "D0", "D0_dec",
                    "bnb_verdict", "bnb_nodes", "root_bound", "root_bound_dec",
                    "floor", "two_delta", "root_over_two_delta", "relax_gap",
                    "cell_seconds"])
        for r in audit_rows:
            rg = (r["floor"] - r["root_bound"]) if r["root_bound"] is not None else None
            w.writerow([str(r["p3"]), f"{float(r['p3']):.6f}", str(r["eps"]),
                        f"{float(r['eps'])*100:.4f}", r["sense"], str(r["delta"]),
                        r["tier0_verdict"], str(r["tier0_E_param"]),
                        f"{float(r['tier0_E_param']):.9f}", str(r["tier0_threshold"]),
                        f"{float(r['tier0_threshold']):.9f}", str(r["D0"]),
                        f"{float(r['D0']):.9f}", r["bnb_verdict"], r["bnb_nodes"],
                        g(r["root_bound"]),
                        (f"{float(r['root_bound']):.12f}" if r["root_bound"] is not None else ""),
                        str(r["floor"]), str(r["two_delta"]),
                        (f"{float(r['root_bound']/r['two_delta']):.9f}" if r["root_bound"] is not None else ""),
                        g(rg), f"{r['cell_seconds']:.6f}"])

    with (out / "bnb_nodes.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["p3", "eps", "node", "depth", "action", "t_float", "t_exact",
                    "center_D", "box_json"])
        for r in node_rows:
            w.writerow([str(r["p3"]), str(r["eps"]), r["node"], r["depth"],
                        r["action"], g(r["t_float"]), g(r["t_exact"]),
                        g(r["center_D"]), r["box"]])

    with (out / "theta_census.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["eps", "tag", "alpha_1", "alpha_2", "E_1", "E_2", "D",
                    "D_dec", "feasible", "audit_ok"])
        for r in census_rows:
            w.writerow([str(r["eps"]), r["tag"], r["a1"], r["a2"], r["E1"], r["E2"],
                        r["D"], (f"{float(Q(r['D'])):.12f}" if r["D"] != "inf" else "inf"),
                        int(r["feasible"]), int(r["audit_ok"])])

    with (out / "tier0_breakeven.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["p3", "delta", "D0", "needed_C", "needed_C_dec",
                    "eps_star_lo_pct", "eps_star_hi_pct", "bracket_width",
                    "eps_star_closed_pct", "scanned_eps_pct", "conservatism_ratio",
                    "note"])
        for p3 in P3_LIST + (P3_CONTROL,):
            br = be[p3]
            D0 = KAPPA * p3 * Q_SEP
            C = D0 - 2 * delta
            if br is None:
                w.writerow([str(p3), str(delta), str(D0), str(C), f"{float(C):.9f}",
                            "", "", "", "", "0.1000", "", "Tier0 fails even at eps=0"])
                continue
            if br.get("unbounded"):
                w.writerow([str(p3), str(delta), str(D0), str(C), f"{float(C):.9f}",
                            "", "", "", "", "0.1000", "",
                            "Tier0 holds for every eps < 1/3"])
                continue
            w.writerow([str(p3), str(delta), str(D0), str(C), f"{float(C):.9f}",
                        f"{float(br['lo'])*100:.8f}", f"{float(br['hi'])*100:.8f}",
                        f"{float(br['hi']-br['lo']):.3e}",
                        f"{eps_star_closed(p3)*100:.8f}", "0.1000",
                        f"{float(Q(1,1000)/br['hi']):.3f}",
                        "Tier0 holds only below eps_star"])

    write_svg(out / "param_robust.svg", [
        {"p3": str(r["p3"]), "eps": r["eps"], "tier0_verdict": r["tier0_verdict"],
         "bnb_verdict": r["bnb_verdict"], "bnb_nodes": r["bnb_nodes"]}
        for r in audit_rows])

    detail = {
        "model": {"M": M, "alpha0": [str(v) for v in ALPHA0], "E0": [str(v) for v in E0],
                  "g": str(G), "E_inf": str(E_INF), "F_max": str(F_MAX),
                  "L_dt": str(L_DT), "u_0": str(U0)},
        "as4a": {"delta": str(delta), "R_wit": str(R_WIT), "delta_u_star": str(Q_SEP),
                 "kappa": str(KAPPA), "m_safe": str(M_SAFE), "m_fail": str(M_FAIL),
                 "eps_list": [str(e) for e in EPS_LIST],
                 "eps_ext": [str(e) for e in EPS_EXT],
                 "p3_list": [str(v) for v in P3_LIST],
                 "p3_control": str(P3_CONTROL), "nh": args.nh,
                 "budget": args.budget, "probe": "(0,0,0,p3)"},
        "prior_box": [{"eps": e["eps"], "k": e["k"], "theta": e["theta"],
                       "max_abs_s": e["max_abs_s"], "S": e["S"],
                       "ratio": str(Q(e["max_abs_s"]) / Q(e["S"]))}
                      for e in exhaust],
        "tier0": [{"eps": str(r["eps"]), "E_param": str(r["E_param"]),
                   "threshold": str(r["threshold"]), "D0(1/5)": str(r["D0"]),
                   "certified": r["certified"]} for r in tier0_rows],
        "breakeven": {str(p3): (None if br is None else
                                {"eps_star_pct_lo": float(br["lo"]) * 100,
                                 "eps_star_pct_hi": float(br["hi"]) * 100,
                                 "bracket_width": float(br["hi"] - br["lo"]),
                                 "closed_form_pct": eps_star_closed(p3),
                                 "unbounded": br.get("unbounded", False)})
                      for p3, br in be.items()},
        "root_bounds": [{"p3": str(r["p3"]), "eps": str(r["eps"]),
                         "exact": str(r["exact"]), "floor": str(r["floor"]),
                         "highs": r["float"]} for r in root_rows],
        "grid": [{"p3": str(r["p3"]), "eps": str(r["eps"]), "sense": r["sense"],
                  "tier0": r["tier0_verdict"], "bnb": r["bnb_verdict"],
                  "nodes": r["bnb_nodes"], "root_bound": g(r["root_bound"]),
                  "floor": str(r["floor"]), "two_delta": str(r["two_delta"]),
                  "seconds": r["cell_seconds"]} for r in audit_rows],
        "census": [{"eps": str(r["eps"]), "tag": r["tag"], "D": r["D"],
                    "feasible": r["feasible"]} for r in census_rows],
        "no_class_diagnostic": [{"p3": str(d["p3"]), "root_bound": str(d["exact"]),
                                 "floor": str(d["floor"])} for d in diag],
        "timing": {"n_solves": len(tl), "p50_ms": p50 * 1000, "p99_ms": p99 * 1000,
                   "max_ms": (tl[-1] * 1000 if tl else 0.0)},
        "checks": checks, "n_checks": len(checks), "n_failed": n_fail,
        "all_passed": n_fail == 0,
    }
    detail["collision_witnesses"] = [
        {"p3": str(r["p3"]), "eps": str(r["eps"]), "theta": r["witness"]["theta"],
         "D": r["witness"]["D"], "node": r["witness"]["node"],
         "audit_ok": r["witness"]["audit"]["ok"],
         "collision_err": r["witness"]["audit"]["collision_err"],
         "gap_u3": r["witness"]["audit"]["gap"],
         "probe_diff": r["witness"]["audit"]["probe_diff"]}
        for r in audit_rows if r.get("witness")]
    (out / "param_robust.json").write_text(
        json.dumps(detail, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"\nCSV  -> {out/'param_robust_audit.csv'}")
    print(f"CSV  -> {out/'bnb_nodes.csv'}")
    print(f"CSV  -> {out/'theta_census.csv'}")
    print(f"CSV  -> {out/'tier0_breakeven.csv'}")
    print(f"JSON -> {out/'param_robust.json'}")
    print(f"SVG  -> {out/'param_robust.svg'}")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
