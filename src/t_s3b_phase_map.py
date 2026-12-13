#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""A-S3B phase map: minimal active-resource budget B_min and the infeasible phase.

Setting
-------
Same M=2 generalised-Maxwell (ZOH, differential drive) model and the same
shared-history two-world construction as `src/t_s2_study.py`:

    s_{k,n+1} = alpha_k s_{k,n} + g E_k (u_{n+1} - u_n)
    y_n       = g E_inf u_n + s_{1,n} + s_{2,n}
    q_unload  = u_0 - u_3

A-S3B adds the bilinear terminal probe

    F_p(z)_n = y_n(0) + kappa * u_n * p_n ,      p = (0, 0, 0, p_3)

Safe / danger sets (fixed by the delivered margins)
--------------------------------------------------
The safety margin of a world is

    M(z) = m_safe - |q_unload(z)| / 2

so that  M = m_safe  <=>  q = 0  and  M = m_fail  <=>  |q|/2 = R_wit  with
R_wit = m_safe - m_fail = 41/576 (the T-S2 witness risk, i.e. the fail
threshold is *pinned* to the witness separation):

    S (safe)   = { z : q_unload(z) <= 0 }        i.e.  u_3 >= 10
    D (danger) = { z : q_unload(z) >= 2 R_wit }  i.e.  u_3 <= 2839/288

Admissible worlds must reproduce the *shared passive observation*
y_n(0) = 10 on n = 0..3 (otherwise the two hypotheses are already
distinguishable passively and the probe question is void), obey the physical
box and step bound, and carry a tail residual inside the exact reachable
envelope of C_out (so every LP vertex is realisable by a bounded pre-history).

Separation distance
-------------------
    D(p) = inf_{z_A in S, z_B in D} || F_p(z_A) - F_p(z_B) ||_inf

is computed by an exact LP (`t` is the epigraph variable)

    minimise t   s.t.  +/- kappa p_n (u_{A,n} - u_{B,n}) <= t   (n = 0..3)
                       collision rows, box, step, tail envelope for both worlds
                       u_{A,3} >= 10,  u_{B,3} <= 10 - 2 R_wit

and certified by an exact dual solution (multiplier recovery + zero
strong-duality gap).  A finite budget exists iff D(p) > 2 delta for some
admissible p; the minimal budget is then

    B_min = inf { ||p||_2^2 : D(p) > 2 delta, |p_n| <= p_max } .

Everything is exact (`Fraction`); no floating point enters a verdict.

Outputs (runs/03_t_s3b_phase_map/)
----------------------------------
    phase_map.csv             grid: delta x p_max -> status, B_min, D
    phase_boundary.csv        exact boundary p*(delta), B_min, lb/ub comparison
    coordinate_gain.csv       per-node unit-probe gain g_n = D(e_n)
    dual_certificates.csv     primal/dual objective per delta (gap must be 0)
    phase_map.json            full detail + all zero-tolerance checks
    phase_map.svg             the phase diagram
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exact_lp import solve_max, solve_min  # noqa: E402

# ---------------------------------------------------------------------------
# model card (identical to src/t_s2_study.py)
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

# ---------------------------------------------------------------------------
# A-S3B margins and probe
# ---------------------------------------------------------------------------
KAPPA = Q(1)
MU = Q(1, 2)
F_T = Q(9, 2)
M_SAFE = Q(1, 2)
M_FAIL = Q(247, 576)
R_WIT = M_SAFE - M_FAIL              # 41/576
Q_SEP = 2 * R_WIT                    # 41/288  (terminal separation at the fail edge)

DEFAULT_NH = 8
DELTA_LIST = (Q(1, 500), Q(1, 200), Q(1, 100), Q(1, 50))
P_MAX_LIST = tuple(Q(i, 20) for i in range(1, 11))       # 0.05 ... 0.50

#: sensitivity: what one gets if the *set diameter* q_max = 533/1440 is
#: (incorrectly) plugged in as Delta u^*_max instead of the boundary separation.
Q_DIAMETER_SAT = Q(533, 1440)


# ---------------------------------------------------------------------------
# linear forms over named variables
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


def leval(form, x, idx):
    tot = form.get(None, Q(0))
    for k, v in form.items():
        if k is not None:
            tot += v * x[idx[k]]
    return tot


# ---------------------------------------------------------------------------
# two-world LP
# ---------------------------------------------------------------------------
def build_two_world(nh, p, kappa=KAPPA):
    """Exact LP for D(p).  Minimise t (epigraph of the inf-norm)."""
    p = [Q(v) for v in p]
    names = []
    for w in ("A", "B"):
        names += [f"u{w}_{-m}" for m in range(nh, 0, -1)]
        names += [f"u{w}_{n}" for n in (1, 2, 3)]
        names += [f"r{w}_1", f"r{w}_2"]
    names.append("t")
    idx = {nm: i for i, nm in enumerate(names)}
    nv = len(names)

    def uf(w, n):
        """linear form of node n of world w (n == 0 is the shared fixed value)."""
        return {None: U0} if n == 0 else {f"u{w}_{n}": Q(1)}

    # s_{k,0} = c_k^win(u_{-nh:0}) + r_k        (window part starts at s_{-nh} = 0)
    s0 = {}
    for w in ("A", "B"):
        for k in range(M):
            a = ALPHA[k]
            f = {None: U0}                       # the +u_0 contribution
            for m in range(1, nh + 1):
                c = (a ** m - a ** (m - 1)) if m < nh else -(a ** (nh - 1))
                if c:
                    f[f"u{w}_{-m}"] = c
            f[f"r{w}_{k+1}"] = Q(1)
            s0[(w, k)] = f

    # observation forms y_n (n = 0..3), then the collision rows y_n - U0 = 0
    A_eq, b_eq = [], []
    yform = {}
    for w in ("A", "B"):
        s = [s0[(w, k)] for k in range(M)]
        yform[(w, 0)] = ladd(ladd(uf(w, 0), s[0]), s[1])
        for n in (1, 2, 3):
            dn = lsub(uf(w, n), uf(w, n - 1))
            s = [ladd(lscale(s[k], ALPHA[k]), lscale(dn, G * E[k])) for k in range(M)]
            yform[(w, n)] = ladd(ladd(uf(w, n), s[0]), s[1])
        for n in OBS_NODES:
            f = lsub(yform[(w, n)], {None: U0})
            A_eq.append([f.get(nm, Q(0)) for nm in names])
            b_eq.append(-f.get(None, Q(0)))

    A_ub, b_ub = [], []

    def add_le(coefs, rhs):
        row = [Q(0)] * nv
        for nm, c in coefs.items():
            if nm is not None:
                row[idx[nm]] = Q(c)
        A_ub.append(row)
        b_ub.append(Q(rhs) - Q(coefs.get(None, Q(0))))

    def add_ge(coefs, rhs):
        add_le({k: -v for k, v in coefs.items()}, -Q(rhs))

    # physical box chain and step bound, per world
    for w in ("A", "B"):
        chain = list(range(-nh, 4))
        for n1, n2 in zip(chain, chain[1:]):
            d = lsub(uf(w, n1), uf(w, n2))
            add_le(d, L_DT)
            add_ge(d, -L_DT)

    # exact reachable envelope of the tail residual (C_out), per world and mode
    for w in ("A", "B"):
        for k in range(M):
            an = ALPHA[k] ** nh
            # r_k <= a^nh u_{-nh}          ->  r_k - a^nh u_{-nh} <= 0
            add_le({f"r{w}_{k+1}": Q(1), f"u{w}_{-nh}": -an}, Q(0))
            # r_k >= -a^nh (F_max - u)     ->  -r_k + a^nh u_{-nh} <= a^nh F_max
            add_le({f"r{w}_{k+1}": Q(-1), f"u{w}_{-nh}": an}, an * F_MAX)

    # classification: world A safe (u_3 >= 10), world B danger (u_3 <= 10 - 2R)
    add_ge({"uA_3": Q(1)}, U0)                                  # u_A3 >= U0
    add_le({"uB_3": Q(1)}, U0 - Q_SEP)                          # u_B3 <= U0 - Q_SEP

    # epigraph: +/- kappa p_n (u_{A,n} - u_{B,n}) <= t
    for j, n in enumerate(OBS_NODES):
        if p[j] == 0:
            continue
        d = lsub(uf("A", n), uf("B", n))
        d = lscale(d, kappa * p[j])
        add_le(ladd(d, {"t": Q(-1)}), Q(0))
        add_le(ladd(lscale(d, -1), {"t": Q(-1)}), Q(0))
    add_ge({"t": Q(1)}, Q(0))

    lo = [Q(0)] * nv
    hi = [F_MAX] * nv
    for w in ("A", "B"):
        for nm in (f"r{w}_1", f"r{w}_2"):
            lo[idx[nm]] = None
            hi[idx[nm]] = None
    lo[idx["t"]] = Q(0)
    hi[idx["t"]] = None

    c = [Q(0)] * nv
    c[idx["t"]] = Q(1)

    prob = dict(c=c, A_eq=A_eq, b_eq=b_eq, A_ub=A_ub, b_ub=b_ub, lo=lo, hi=hi)
    return prob, dict(names=names, idx=idx, nh=nh, p=p, kappa=Q(kappa))


# ---------------------------------------------------------------------------
# distance + certificate + audit
# ---------------------------------------------------------------------------
def separation_distance(p, nh=DEFAULT_NH):
    prob, meta = build_two_world(nh, p)
    r = solve_min(**prob)
    if r["status"] != "optimal":
        return dict(status=r["status"], t=None, prob=prob, meta=meta, x=None)
    return dict(status="optimal", t=r["x"][meta["idx"]["t"]], prob=prob,
                meta=meta, x=r["x"])


def dual_certificate(prob, primal_obj):
    """Exact dual optimum for the primal   min c.x  s.t. A_eq x = b_eq, A_le x <= b_le.

    Bounds are promoted to explicit <= rows so the dual is a plain (free-structure)
    LP:   max b_eq'lam + b_le'nu   s.t.  A_eq'lam + A_le'nu = c,  nu <= 0.
    A zero gap is a *certificate* of primal optimality, not a numerical accident.
    """
    c = prob["c"]
    nv = len(c)
    A_eq = [[Q(v) for v in row] for row in prob["A_eq"]]
    b_eq = [Q(v) for v in prob["b_eq"]]
    A_le = [[Q(v) for v in row] for row in prob["A_ub"]]
    b_le = [Q(v) for v in prob["b_ub"]]
    for j in range(nv):
        if prob["lo"][j] is not None:
            row = [Q(0)] * nv
            row[j] = Q(-1)
            A_le.append(row)
            b_le.append(-Q(prob["lo"][j]))
        if prob["hi"][j] is not None:
            row = [Q(0)] * nv
            row[j] = Q(1)
            A_le.append(row)
            b_le.append(Q(prob["hi"][j]))

    ne, nl = len(A_eq), len(A_le)
    dn = ne + nl
    rows, rhs = [], []
    for j in range(nv):
        row = [Q(0)] * dn
        for i in range(ne):
            row[i] = A_eq[i][j]
        for i in range(nl):
            row[ne + i] = A_le[i][j]
        rows.append(row)
        rhs.append(Q(c[j]))

    dc = [Q(v) for v in b_eq] + [Q(v) for v in b_le]
    dlo = [None] * ne + [None] * nl
    dhi = [None] * ne + [Q(0)] * nl
    r = solve_max(dc, A_eq=rows, b_eq=rhs, lo=dlo, hi=dhi)
    if r["status"] != "optimal":
        return dict(status=r["status"], dual_obj=None, gap=None,
                    n_eq=ne, n_le=nl)
    return dict(status="optimal", dual_obj=r["obj"], gap=r["obj"] - primal_obj,
                n_eq=ne, n_le=nl, lam=[r["x"][i] for i in range(ne)],
                nu=[r["x"][ne + i] for i in range(nl)])


def audit_pair(meta, x):
    """Independent forward simulation of the LP vertex (model semantics only)."""
    idx, nh = meta["idx"], meta["nh"]
    out = {"ok": True, "worlds": {}}
    for w in ("A", "B"):
        u = {-m: x[idx[f"u{w}_{-m}"]] for m in range(nh, 0, -1)}
        u[0] = U0
        for n in (1, 2, 3):
            u[n] = x[idx[f"u{w}_{n}"]]
        r = [x[idx[f"r{w}_{k+1}"]] for k in range(M)]
        pre = [r[k] / (ALPHA[k] ** nh) for k in range(M)]
        s = list(pre)
        ys = {}
        for n in range(-nh, 4):
            if n >= 0:
                ys[n] = G * E_INF * u[n] + s[0] + s[1]
            if n + 1 in u:
                s = [ALPHA[k] * s[k] + G * E[k] * (u[n + 1] - u[n]) for k in range(M)]
        steps = [abs(u[n + 1] - u[n]) for n in range(-nh, 3)]
        box = max(max(-v, v - F_MAX) for v in u.values())
        real = all(-G * E[k] * (F_MAX - u[-nh]) <= pre[k] <= G * E[k] * u[-nh]
                   for k in range(M))
        coll = max(abs(ys[n] - U0) for n in OBS_NODES)
        out["worlds"][w] = dict(u={k: str(v) for k, v in u.items()},
                                q=str(u[0] - u[3]), collision_err=str(coll),
                                realisable=real, max_step=str(max(steps)),
                                box_violation=str(box), pre=[str(v) for v in pre])
        out["ok"] &= (box <= 0 and max(steps) <= L_DT and real and coll == 0)
    out["du3"] = str(x[idx["uA_3"]] - x[idx["uB_3"]])
    return out


# ---------------------------------------------------------------------------
# phase algebra
# ---------------------------------------------------------------------------
def p_star(delta, kappa=KAPPA, q_sep=Q_SEP):
    """Amplitude threshold: the smallest p_3 with kappa p_3 q_sep > 2 delta."""
    return 2 * Q(delta) / (kappa * q_sep)


def cell(delta, p_max, nh=DEFAULT_NH):
    """One (delta, p_max) cell: exact status, minimal budget, LP-checked D."""
    ps = p_star(delta)
    D_cap = separation_distance((Q(0), Q(0), Q(0), Q(p_max)), nh=nh)
    if D_cap["status"] != "optimal":
        raise SystemExit(f"LP failed at delta={delta} p_max={p_max}: {D_cap['status']}")
    t_cap = D_cap["t"]
    exact_t = KAPPA * Q(p_max) * Q_SEP
    if t_cap != exact_t:
        raise SystemExit(f"D(p_max) mismatch: LP {t_cap} != closed form {exact_t}")
    feasible = Q(p_max) > ps
    if feasible:
        status = "breakable"
        bmin = ps * ps                      # infimum (attained only in the closure)
        regime = "budget-limited"
    elif Q(p_max) == ps:
        status = "boundary"
        bmin = None
        regime = "cap-limited (closed boundary)"
    else:
        status = "infeasible"
        bmin = None
        regime = "cap-limited"
    return dict(delta=Q(delta), p_max=Q(p_max), p_star=ps, status=status,
                regime=regime, B_min=bmin, D_at_pmax=t_cap,
                D_at_pstar=TWO_DELTA(delta),
                audit=audit_pair(D_cap["meta"], D_cap["x"]), exact_t=exact_t)


def TWO_DELTA(delta):
    return 2 * Q(delta)


# ---------------------------------------------------------------------------
# svg phase diagram (hand-built, deterministic, no fonts beyond the family hint)
# ---------------------------------------------------------------------------
def write_svg(path, cells, x_max=Q(11, 20), y_max=Q(9, 400)):
    W, H = 720, 470
    L, R, T, B = 78, 34, 54, 62
    pw, ph = W - L - R, H - T - B

    def sx(p):
        return L + float(p) / float(x_max) * pw

    def sy(d):
        return T + ph - float(d) / float(y_max) * ph

    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
           f'viewBox="0 0 {W} {H}" font-family="-apple-system,Segoe UI,Helvetica,Arial,sans-serif">',
           f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
           f'<rect x="{L}" y="{T}" width="{pw}" height="{ph}" fill="#fbfcfd" stroke="#dfe3e8"/>']

    # feasible polygon: delta < kappa q_sep p / 2
    def d_line(p):
        return KAPPA * Q_SEP * Q(p) / 2

    p_top = None
    lo, hi = Q(0), x_max
    # solve d_line(p) = y_max
    cand = y_max * 2 / (KAPPA * Q_SEP)
    if cand <= x_max:
        p_top = cand

    pts = [(Q(0), Q(0))]
    if p_top is not None:
        pts.append((p_top, y_max))
    pts.append((x_max, y_max))
    pts.append((x_max, Q(0)))
    poly = " ".join(f"{sx(p):.2f},{sy(d):.2f}" for p, d in pts)
    out.append(f'<polygon points="{poly}" fill="#eaf3ff" stroke="none"/>')

    # axis grid
    for i in range(0, 11):
        p = Q(i, 20)
        x = sx(p)
        out.append(f'<line x1="{x:.2f}" y1="{T}" x2="{x:.2f}" y2="{T+ph}" '
                   f'stroke="#e6eaef" stroke-width="1"/>')
        out.append(f'<text x="{x:.2f}" y="{T+ph+18}" font-size="11" fill="#5b6673" '
                   f'text-anchor="middle">{float(p):.2f}</text>')
    for k in range(0, 5):
        d = Q(k, 200)                      # 0, 0.005, 0.01, 0.015, 0.02
        y = sy(d)
        out.append(f'<line x1="{L}" y1="{y:.2f}" x2="{L+pw}" y2="{y:.2f}" '
                   f'stroke="#e6eaef" stroke-width="1"/>')
        out.append(f'<text x="{L-8}" y="{y+4:.2f}" font-size="11" fill="#5b6673" '
                   f'text-anchor="end">{float(d):.3f}</text>')

    # exact boundary (solid)
    p_end = x_max if d_line(x_max) <= y_max else p_top
    out.append(f'<line x1="{sx(Q(0)):.2f}" y1="{sy(Q(0)):.2f}" '
               f'x2="{sx(p_end):.2f}" y2="{sy(d_line(p_end)):.2f}" '
               f'stroke="#1f6feb" stroke-width="2.6"/>')

    # diameter-misuse boundary (dashed, invalid over-claim)
    dl = lambda p: KAPPA * Q_DIAMETER_SAT * Q(p) / 2
    p2 = x_max if dl(x_max) <= y_max else y_max * 2 / (KAPPA * Q_DIAMETER_SAT)
    out.append(f'<line x1="{sx(Q(0)):.2f}" y1="{sy(Q(0)):.2f}" '
               f'x2="{sx(p2):.2f}" y2="{sy(dl(p2)):.2f}" '
               f'stroke="#c98a00" stroke-width="1.8" stroke-dasharray="7 5"/>')

    # sample cells
    for c in cells:
        x, y = sx(c["p_max"]), sy(c["delta"])
        if c["status"] == "breakable":
            out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.6" fill="#1f6feb" '
                       f'stroke="#ffffff" stroke-width="1.4"/>')
        elif c["status"] == "boundary":
            out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="5.2" fill="#f0a500" '
                       f'stroke="#8a5c00" stroke-width="1.2"/>')
        else:
            out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.6" fill="#ffffff" '
                       f'stroke="#d1495b" stroke-width="2.0"/>')

    # frame + titles
    out.append(f'<rect x="{L}" y="{T}" width="{pw}" height="{ph}" fill="none" stroke="#9aa6b2"/>')
    out.append(f'<text x="{L}" y="{T-22}" font-size="15" font-weight="600" fill="#1b2430">'
               f'A-S3B 相变图谱：可破局区 vs 不可行区（精确有理 LP）</text>')
    out.append(f'<text x="{L}" y="{T-6}" font-size="11.5" fill="#6b7684">'
               f'边界 kappa p_max Δu*/2 = δ，Δu* = 41/288；内部点由 LP 逐个判定</text>')
    out.append(f'<text x="{L+pw/2:.1f}" y="{H-14}" font-size="12" fill="#1b2430" '
               f'text-anchor="middle">探测幅值上限 p_max</text>')
    out.append(f'<text x="20" y="{T+ph/2:.1f}" font-size="12" fill="#1b2430" '
               f'text-anchor="middle" transform="rotate(-90 20 {T+ph/2:.1f})">'
               f'噪声半径 δ</text>')

    # legend
    ly = T + 14
    items = [("#1f6feb", "可破局（有限 B_min）", "line"),
             ("#1f6feb", "实心点：可破局", "dot"),
             ("#d1495b", "空心点：B_min=+∞", "ring"),
             ("#c98a00", "误用集直径 533/1440（会过度宣称）", "dash")]
    for i, (col, txt, kind) in enumerate(items):
        y = ly + i * 17
        x0 = L + pw - 232
        if kind == "line":
            out.append(f'<line x1="{x0}" y1="{y}" x2="{x0+22}" y2="{y}" stroke="{col}" stroke-width="2.6"/>')
        elif kind == "dot":
            out.append(f'<circle cx="{x0+11}" cy="{y}" r="4.4" fill="{col}"/>')
        elif kind == "ring":
            out.append(f'<circle cx="{x0+11}" cy="{y}" r="4.2" fill="#ffffff" stroke="{col}" stroke-width="2"/>')
        else:
            out.append(f'<line x1="{x0}" y1="{y}" x2="{x0+22}" y2="{y}" stroke="{col}" '
                       f'stroke-width="1.8" stroke-dasharray="7 5"/>')
        out.append(f'<text x="{x0+30}" y="{y+4}" font-size="11" fill="#33404d">{txt}</text>')

    out.append("</svg>")
    path.write_text("\n".join(out) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="runs/03_t_s3b_phase_map")
    ap.add_argument("--nh", type=int, default=DEFAULT_NH)
    ap.add_argument("--highs", action="store_true", help="float cross-check vs HiGHS")
    args = ap.parse_args(argv)

    nh = args.nh
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)

    checks = []

    def ck(cid, desc, cond, ev=""):
        checks.append({"id": cid, "desc": desc, "evidence": str(ev),
                       "status": "PASS" if cond else "FAIL"})
        print(f"{cid:<7} {'PASS' if cond else 'FAIL':<5} {desc:<68} [{ev}]")

    print("=" * 118)
    print(f"A-S3B 相变图谱  N_h={nh}  M=2  kappa={KAPPA}  R_wit={R_WIT}  Δu*={Q_SEP}")
    print(f"m_safe={M_SAFE}  m_fail={M_FAIL}  mu={MU}  F_t={F_T}  F_max={F_MAX}")
    print("=" * 118)

    # ---- 0. parameter consistency -----------------------------------------
    ck("P1", "m_fail == m_safe - R_wit (fail edge pinned to the T-S2 witness risk)",
       M_FAIL == M_SAFE - R_WIT, f"{M_FAIL} == {M_SAFE} - {R_WIT}")
    ck("P2", "Δu* == 2 R_wit == 41/288", Q_SEP == 2 * R_WIT, str(Q_SEP))
    ck("P3", "mu == m_safe (prior weight coincides with the safe margin)",
       MU == M_SAFE, f"{MU} == {M_SAFE}")
    ck("P4", "F_t >= Δu* (displacement budget non-binding)",
       F_T >= Q_SEP, f"{F_T} >= {Q_SEP}")

    # ---- 1. single-coordinate gains ---------------------------------------
    print("\n=== 1. 单坐标单位探测增益 g_n = D(e_n) ===")
    gains = {}
    for j, n in enumerate(OBS_NODES):
        p = [Q(0)] * 4
        p[j] = Q(1)
        d = separation_distance(tuple(p), nh=nh)
        if d["status"] != "optimal":
            raise SystemExit(f"LP failed at unit probe n={n}")
        gains[n] = d["t"]
        print(f"  n={n}: D(e_n) = {gains[n]}  ({float(gains[n]):.10f})")
    gmax = max(gains.values())
    best_n = [n for n in OBS_NODES if gains[n] == gmax]
    print(f"  argmax = {best_n}")

    ck("G1", "g_0 == 0 (the shared initial value carries no probe gain)",
       gains[0] == 0, str(gains[0]))
    ck("G2", "g_2 == 1/8 == |u_{B,2} - u_0| (live, but dominated by the terminal node)",
       gains[2] == Q(1, 8), str(gains[2]))
    ck("G3", "g_3 == Δu* == 41/288 and g_3 is the maximal single-node gain",
       gains[3] == Q_SEP and best_n == [3], f"g_3={gains[3]}, argmax={best_n}")
    ck("G4", "g_1 == 1/12 == |u_{B,1} - u_0| < g_2 < g_3 (node order is by gain)",
       gains[1] == Q(1, 12) and gains[1] < gains[2], f"{gains[1]} < {gains[2]} < {gains[3]}")

    # ---- 2. linearity + window invariance --------------------------------
    print("\n=== 2. D(p) 对 p_3 精确线性 & 窗口不变性 ===")
    lin_rows = []
    for m in (1, 2, 4, 5, 10):
        p3 = Q(m, 20)
        d = separation_distance((Q(0), Q(0), Q(0), p3), nh=nh)
        pred = KAPPA * p3 * Q_SEP
        lin_rows.append({"p3": p3, "D": d["t"], "pred": pred})
        print(f"  p_3={str(p3):>5}  D={str(d['t']):>12}  κp_3Δu*={str(pred):>12}  "
              f"{'OK' if d['t'] == pred else 'MISMATCH'}")
    ck("L1", "D(0,0,0,p_3) == kappa p_3 Δu* exactly, for all 5 tested p_3",
       all(r["D"] == r["pred"] for r in lin_rows),
       ", ".join(str(r["D"]) for r in lin_rows))

    base = separation_distance((Q(0), Q(0), Q(0), Q(1, 5)), nh=2)["t"]
    inv = {}
    for m in (2, 4, 8, 16):
        inv[m] = separation_distance((Q(0), Q(0), Q(0), Q(1, 5)), nh=m)["t"]
        print(f"  N_h={m:>2}: D(1/5) = {inv[m]}")
    ck("L2", "D is invariant to the history window (N_h in {2,4,8,16})",
       all(v == base for v in inv.values()), " = ".join(str(v) for v in inv.values()))

    # probe spreading cannot buy anything: the terminal floor kappa p_3 Δu*
    # already binds, so any budget placed on n <= 2 is idle
    spread = separation_distance((Q(1, 10), Q(1, 10), Q(1, 10), Q(1, 5)), nh=nh)
    ck("L3", "spreading budget onto n<=2 leaves D at the terminal floor "
             "kappa p_3 Δu* (extra coordinates are idle)",
       spread["t"] == KAPPA * Q(1, 5) * Q_SEP,
       f"D(1/10,1/10,1/10,1/5)={spread['t']} == {KAPPA * Q(1, 5) * Q_SEP}")

    # ---- 2b. the boundary holds for the WHOLE probe family, not just p^(N) ----
    #   upper: for any pair the witness is admissible, so
    #          D(p) <= max_n kappa p_n |du_n(witness)| <= kappa p_max Δu*
    #   lower: every admissible pair has |du_3| >= Δu*, so D(p) >= kappa p_3 Δu*
    print("\n=== 2b. 全探测族上界（|p_n| <= p_max） ===")
    pmax_chk = Q(1, 2)
    probes = [(Q(0), Q(0), Q(0), Q(1, 5)), (Q(1, 5), Q(0), Q(0), Q(0)),
              (Q(0), Q(1, 5), Q(0), Q(0)), (Q(0), Q(0), Q(1, 5), Q(1, 5)),
              (Q(1, 5), Q(1, 5), Q(1, 5), Q(1, 5)),
              (Q(1, 10), Q(1, 5), Q(3, 10), Q(1, 20)),
              (Q(1, 2), Q(0), Q(0), Q(0)), (Q(0), Q(1, 2), Q(0), Q(0)),
              (Q(1, 2), Q(1, 2), Q(1, 2), Q(1, 2)),
              (Q(1, 3), Q(1, 7), Q(1, 11), Q(1, 13))]
    fam = []
    ub = KAPPA * pmax_chk * Q_SEP
    for p in probes:
        d = separation_distance(p, nh=nh)
        if d["status"] != "optimal":
            raise SystemExit(f"LP failed on probe {p}")
        floor = KAPPA * p[3] * Q_SEP
        fam.append({"p": [str(v) for v in p], "D": d["t"],
                    "floor": floor, "ub": ub})
        print(f"  p={[str(float(v)) for v in p]}  D={str(d['t']):>10}  "
              f"floor={str(floor):>10}  ub={str(ub):>10}")
    ck("U1", "D(p) <= kappa p_max Δu* for every cap-constrained probe "
             "(no probe can beat the boundary at p_max=1/2)",
       all(r["D"] <= r["ub"] for r in fam), f"ub={ub}")
    ck("U2", "D(p) >= kappa p_3 Δu* (terminal floor) for every probe",
       all(r["D"] >= r["floor"] for r in fam),
       "floor respected in all 10 probes")

    # ---- 3. grid ----------------------------------------------------------
    print("\n=== 3. 相变网格：δ × p_max ===")
    hdr = (f"{'δ':>7} {'p*':>22} {'p_max':>6} {'status':>11} {'B_min':>22} {'D(p_max)':>14}")
    print(hdr)
    print("-" * len(hdr))
    cells = []
    for delta in DELTA_LIST:
        for p_max in P_MAX_LIST:
            c = cell(delta, p_max, nh=nh)
            cells.append(c)
            print(f"{float(delta):>7.3f} {str(c['p_star']):>22} {float(c['p_max']):>6.2f} "
                  f"{c['status']:>11} {str(c['B_min']):>22} {str(c['D_at_pmax']):>14}")

    # ---- 4. boundary table ------------------------------------------------
    print("\n=== 4. 精确相变边界与 lb / ub 对比 ===")
    print(f"{'δ':>7} {'p*(δ)':>18} {'B_min^lb':>20} {'B_suff(p_max=1/2)':>20} {'ub/lb':>14}")
    bnd = []
    for delta in DELTA_LIST:
        ps = p_star(delta)
        bmin = ps * ps
        bsuff = Q(1, 2) ** 2
        bnd.append({"delta": delta, "p_star": ps, "B_min": bmin,
                    "B_suff": bsuff, "ratio": bsuff / bmin})
        print(f"{float(delta):>7.3f} {str(ps):>18} {str(bmin):>20} "
              f"{str(bsuff):>20} {float(bsuff / bmin):>14.4f}")

    # ---- 5. dual certificates --------------------------------------------
    print("\n=== 5. 对偶证书（强对偶间隙必须为 0） ===")
    duals = []
    for delta in DELTA_LIST:
        ps = p_star(delta)
        d = separation_distance((Q(0), Q(0), Q(0), ps), nh=nh)
        cert = dual_certificate(d["prob"], d["t"])
        duals.append({"delta": delta, "p3": ps, "primal": d["t"],
                      "dual": cert["dual_obj"], "gap": cert["gap"],
                      "n_eq": cert["n_eq"], "n_le": cert["n_le"]})
        print(f"  δ={float(delta):.3f}  p_3=p*={ps}  primal={d['t']}  "
              f"dual={cert['dual_obj']}  gap={cert['gap']}  "
              f"(eq={cert['n_eq']}, le={cert['n_le']})")

    ck("D1", "at p_3 = p*(δ) the exact LP returns D == 2δ (boundary is sharp)",
       all(x["primal"] == TWO_DELTA(x["delta"]) for x in duals),
       ", ".join(f"{x['primal']}=={TWO_DELTA(x['delta'])}" for x in duals))
    ck("D2", "zero strong-duality gap at every boundary point (optimality certified)",
       all(x["gap"] == 0 for x in duals), ", ".join(str(x["gap"]) for x in duals))

    # ---- 6. phase-map consistency ----------------------------------------
    ck("B1", "status == breakable  <=>  p_max > p*(δ), for all 40 cells",
       all((c["status"] == "breakable") == (c["p_max"] > c["p_star"]) for c in cells),
       f"{len(cells)} cells")
    ck("B2", "B_min == p*(δ)^2 whenever breakable, +inf otherwise",
       all((c["B_min"] == c["p_star"] ** 2) if c["status"] == "breakable"
           else (c["B_min"] is None) for c in cells),
       "exact")
    ck("B3", "D(p_max) == kappa p_max Δu* in every cell (closed form == LP)",
       all(c["D_at_pmax"] == c["exact_t"] for c in cells), "40/40")
    ck("B4", "B_min is independent of p_max inside the breakable region "
             "(the cap only decides feasibility)",
       len({c["B_min"] for c in cells if c["status"] == "breakable"}) == len(DELTA_LIST),
       "one value per delta")
    ck("B5", "every LP vertex is physically admissible, realisable and collides exactly",
       all(c["audit"]["ok"] for c in cells),
       f"{sum(1 for c in cells if c['audit']['ok'])}/{len(cells)}")

    # ---- 7. optional HiGHS cross-check -----------------------------------
    highs = None
    if args.highs:
        print("\n=== 7. HiGHS 交叉验证（浮点，仅作独立复核） ===")
        highs = []
        try:
            from scipy.optimize import linprog
            for delta in DELTA_LIST:
                ps = p_star(delta)
                prob, meta = build_two_world(nh, (Q(0), Q(0), Q(0), ps))
                nv = len(prob["c"])
                bounds = [(None if prob["lo"][j] is None else float(prob["lo"][j]),
                           None if prob["hi"][j] is None else float(prob["hi"][j]))
                          for j in range(nv)]
                res = linprog([float(v) for v in prob["c"]],
                              A_ub=[[float(v) for v in r] for r in prob["A_ub"]],
                              b_ub=[float(v) for v in prob["b_ub"]],
                              A_eq=[[float(v) for v in r] for r in prob["A_eq"]],
                              b_eq=[float(v) for v in prob["b_eq"]],
                              bounds=bounds, method="highs")
                got = separation_distance((Q(0), Q(0), Q(0), ps), nh=nh)["t"]
                err = abs(float(got) - float(res.fun)) / max(1e-12, abs(float(res.fun)))
                highs.append({"delta": str(delta), "exact": str(got),
                              "highs": float(res.fun), "rel_err": err})
                print(f"  δ={float(delta):.3f}  exact={str(got):>12}  "
                      f"HiGHS={res.fun:.12f}  rel_err={err:.3e}")
            ck("H1", "HiGHS agrees with the exact optimum on all boundary LPs",
               all(h["rel_err"] < 1e-9 for h in highs),
               f"worst={max(h['rel_err'] for h in highs):.2e}")
        except Exception as exc:                             # pragma: no cover
            print(f"  skipped: {exc}")

    n_fail = sum(1 for c in checks if c["status"] == "FAIL")
    print(f"\n结论: {len(checks) - n_fail}/{len(checks)} 项通过"
          f"（{'ALL PASS' if n_fail == 0 else str(n_fail) + ' FAIL'}）")

    # ---- 8. write artefacts ----------------------------------------------
    with (out / "phase_map.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["delta", "delta_dec", "p_star", "p_star_dec", "p_max", "p_max_dec",
                    "status", "regime", "B_min", "B_min_dec", "D_at_pmax",
                    "D_at_pmax_dec", "boundary_ratio"])
        for c in cells:
            ratio = c["p_max"] / c["p_star"]
            w.writerow([str(c["delta"]), f"{float(c['delta']):.6f}", str(c["p_star"]),
                        f"{float(c['p_star']):.12f}", str(c["p_max"]),
                        f"{float(c['p_max']):.4f}", c["status"], c["regime"],
                        (str(c["B_min"]) if c["B_min"] is not None else "inf"),
                        (f"{float(c['B_min']):.12f}" if c["B_min"] is not None else "inf"),
                        str(c["D_at_pmax"]), f"{float(c['D_at_pmax']):.12f}",
                        f"{float(ratio):.12f}"])

    with (out / "phase_boundary.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["delta", "delta_dec", "p_star", "p_star_dec", "B_min_lb",
                    "B_min_lb_dec", "B_suff_cap_dec", "ub_over_lb",
                    "B_min_if_diameter_used", "ratio_diameter_bound"])
        for r in bnd:
            bd = (TWO_DELTA(r["delta"]) / (KAPPA * Q_DIAMETER_SAT)) ** 2
            w.writerow([str(r["delta"]), f"{float(r['delta']):.6f}", str(r["p_star"]),
                        f"{float(r['p_star']):.12f}", str(r["B_min"]),
                        f"{float(r['B_min']):.12f}", f"{float(r['B_suff']):.12f}",
                        f"{float(r['ratio']):.6f}", str(bd),
                        f"{float(r['B_min'] / bd):.6f}"])

    with (out / "coordinate_gain.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["node", "p_unit", "D", "D_dec", "is_argmax"])
        for n in OBS_NODES:
            w.writerow([n, "1", str(gains[n]), f"{float(gains[n]):.12f}",
                        "1" if n in best_n else "0"])

    with (out / "dual_certificates.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["delta", "p3", "primal_obj", "dual_obj", "gap", "n_eq", "n_le"])
        for d in duals:
            w.writerow([str(d["delta"]), str(d["p3"]), str(d["primal"]),
                        str(d["dual"]), str(d["gap"]), d["n_eq"], d["n_le"]])

    write_svg(out / "phase_map.svg", cells)

    detail = {
        "model": {"M": M, "alpha": [str(a) for a in ALPHA], "g": str(G),
                  "E": [str(e) for e in E], "E_inf": str(E_INF),
                  "F_max": str(F_MAX), "L_dt": str(L_DT), "u_0": str(U0)},
        "as3b": {"kappa": str(KAPPA), "delta_list": [str(d) for d in DELTA_LIST],
                 "p_max_list": [str(p) for p in P_MAX_LIST],
                 "m_safe": str(M_SAFE), "m_fail": str(M_FAIL),
                 "mu": str(MU), "F_t": str(F_T),
                 "R_wit": str(R_WIT), "delta_u_star": str(Q_SEP),
                 "diameter_sensitivity": str(Q_DIAMETER_SAT),
                 "nh": nh, "probe": "(0,0,0,p_3)"},
        "coordinate_gains": {str(n): str(g) for n, g in gains.items()},
        "argmax_nodes": best_n,
        "probe_family": [{"p": r["p"], "D": str(r["D"]), "floor": str(r["floor"]),
                          "ub": str(r["ub"])} for r in fam],
        "grid": [{"delta": str(c["delta"]), "p_max": str(c["p_max"]),
                  "p_star": str(c["p_star"]), "status": c["status"],
                  "regime": c["regime"],
                  "B_min": (str(c["B_min"]) if c["B_min"] is not None else "inf"),
                  "D_at_pmax": str(c["D_at_pmax"]),
                  "audit_ok": c["audit"]["ok"],
                  "audit": c["audit"]["worlds"]} for c in cells],
        "boundary": [{"delta": str(r["delta"]), "p_star": str(r["p_star"]),
                      "B_min": str(r["B_min"]), "B_suff_cap": str(r["B_suff"]),
                      "ub_over_lb": str(r["ratio"])} for r in bnd],
        "duals": [{k: (str(v) if not isinstance(v, list) else [str(t) for t in v])
                   for k, v in d.items() if k != "lam" and k != "nu"} for d in duals],
        "linearity": [{"p3": str(r["p3"]), "D": str(r["D"]), "pred": str(r["pred"])}
                      for r in lin_rows],
        "window_invariance": {str(k): str(v) for k, v in inv.items()},
        "highs": highs,
        "checks": checks,
        "n_checks": len(checks),
        "n_failed": n_fail,
        "all_passed": n_fail == 0,
    }
    jp = out / "phase_map.json"
    jp.write_text(json.dumps(detail, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\nCSV  -> {out/'phase_map.csv'}")
    print(f"CSV  -> {out/'phase_boundary.csv'}")
    print(f"CSV  -> {out/'coordinate_gain.csv'}")
    print(f"CSV  -> {out/'dual_certificates.csv'}")
    print(f"JSON -> {jp}")
    print(f"SVG  -> {out/'phase_map.svg'}")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
