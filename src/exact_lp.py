#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Exact rational LP solver: two-phase simplex with Bland's rule.

Stdlib only (`fractions`). No floating point anywhere, so every optimal value
is an exact rational and every assertion downstream can be validated at zero
tolerance.

Problem form
------------
    maximize    c . x
    subject to  A_eq x  =  b_eq
                A_ub x <=  b_ub
                lo <= x <= hi        (lo[i] is None  -> x[i] free, split as w+ - w-)
                                     (hi[i] is None  -> no upper bound)

All rows are converted to equality form with slacks; rows that cannot supply a
feasible unit basis vector receive an artificial variable, which phase 1 drives
to zero. Bland's rule (smallest eligible index) is used for both the entering
and the leaving choice, which rules out cycling on degenerate vertices.

The solver is deliberately small and auditable: every pivot is a `Fraction`
division, so the returned optimum is exact.
"""

from fractions import Fraction as Q

__all__ = ["LPError", "solve_max", "solve_min"]


class LPError(RuntimeError):
    """Raised on a malformed problem, a cycling guard trip, or numeric surprise."""


# ----------------------------------------------------------------------------
# tableau primitives
# ----------------------------------------------------------------------------
def _pivot(T, basis, r, c):
    row = T[r]
    p = row[c]
    if p == 0:
        raise LPError("attempted pivot on an exact zero")
    row[:] = [v / p for v in row]
    for i in range(len(T)):
        if i == r:
            continue
        f = T[i][c]
        if f:
            Ti = T[i]
            Ti[:] = [a - f * b for a, b in zip(Ti, row)]
    basis[r] = c


def _objective_row(T, basis, cost, ncols, m):
    """Canonical objective row  o = c_aug - sum_i c_{B,i} g_i.

    Components 0..ncols-1 are the reduced costs  d_j = c_j - c_B^T G_j,
    and the LAST component is  -z  with  z = c_B^T h.  Keeping the last
    component as -z is what makes the row a genuine linear combination of the
    constraint rows, so that ordinary pivot row-operations preserve it.
    """
    row = [cost[j] for j in range(ncols)]
    z = Q(0)
    for i in range(m):
        cb = cost[basis[i]]
        if cb:
            Ti = T[i]
            z += cb * Ti[-1]
            for j in range(ncols):
                row[j] -= cb * Ti[j]
    row.append(-z)
    return row


def _simplex(T, basis, ncols, allowed, max_iter=500000):
    """Minimisation simplex. Returns 'optimal' or 'unbounded'."""
    m = len(T) - 1
    it = 0
    while True:
        it += 1
        if it > max_iter:
            raise LPError("iteration cap hit (possible cycling)")
        obj = T[m]
        ent = -1
        for j in range(ncols):
            if allowed is not None and not allowed[j]:
                continue
            if obj[j] < 0:                 # negative reduced cost -> improve
                ent = j
                break
        if ent < 0:
            return "optimal"

        row = -1
        best = None
        for i in range(m):
            a = T[i][ent]
            if a > 0:
                ratio = T[i][-1] / a
                if best is None or ratio < best or (ratio == best and basis[i] < basis[row]):
                    best = ratio
                    row = i
        if row < 0:
            return "unbounded"
        _pivot(T, basis, row, ent)


# ----------------------------------------------------------------------------
# public entry point
# ----------------------------------------------------------------------------
def solve_max(c, A_eq=(), b_eq=(), A_ub=(), b_ub=(), lo=None, hi=None):
    """Exact maximisation. Returns a dict with status / x / obj / detail."""
    c = [Q(v) for v in c]
    n0 = len(c)
    lo = [None] * n0 if lo is None else list(lo)
    hi = [None] * n0 if hi is None else list(hi)
    if len(lo) != n0 or len(hi) != n0:
        raise LPError("bounds length mismatch")
    A_eq = [[Q(v) for v in r] for r in A_eq]
    b_eq = [Q(v) for v in b_eq]
    A_ub = [[Q(v) for v in r] for r in A_ub]
    b_ub = [Q(v) for v in b_ub]

    # ---- column map ------------------------------------------------------
    #   lo finite          -> x = lo + w            (w >= 0), explicit hi row
    #   lo None, hi finite -> x = hi - w            (w >= 0); the upper bound is
    #                         inherent, so NO hi row is emitted (splitting such a
    #                         variable into w+ - w- and bounding both columns
    #                         would silently force x == 0)
    #   both None          -> x = w+ - w-
    cols = []                 # (original index, sign, shift)
    cols_of = [[] for _ in range(n0)]
    hi_inherent = set()
    for j in range(n0):
        if lo[j] is None and hi[j] is not None:
            t = len(cols)
            cols_of[j].append((t, Q(-1), Q(hi[j])))
            cols.append((j, Q(-1), Q(hi[j])))
            hi_inherent.add(t)
        elif lo[j] is None:
            for sgn in (Q(1), Q(-1)):
                cols_of[j].append((len(cols), sgn, Q(0)))
                cols.append((j, sgn, Q(0)))
        else:
            cols_of[j].append((len(cols), Q(1), Q(lo[j])))
            cols.append((j, Q(1), Q(lo[j])))
    n = len(cols)

    def expand(a):
        out = [Q(0)] * n
        shift = Q(0)
        for t, (j, sgn, sh) in enumerate(cols):
            if a[j]:
                out[t] = a[j] * sgn
                shift += a[j] * sh
        return out, shift

    rows = []                 # (coefrow, rhs, kind)
    for a, b in zip(A_eq, b_eq):
        r, sh = expand(a)
        rows.append((r, b - sh, "eq"))
    for a, b in zip(A_ub, b_ub):
        r, sh = expand(a)
        rows.append((r, b - sh, "le"))
    for t, (j, sgn, sh) in enumerate(cols):
        if hi[j] is not None and t not in hi_inherent:
            r = [Q(0)] * n
            r[t] = Q(1)
            rows.append((r, Q(hi[j]) - sh, "le"))

    m = len(rows)
    # normalise every row to a non-negative right-hand side so that the
    # starting basis (slack or artificial) is primal feasible
    norm = []
    for r, b, kind in rows:
        if b < 0:
            r = [-v for v in r]
            b = -b
            kind = "ge" if kind == "le" else "eq"
        norm.append((r, b, kind))
    rows = norm

    n_le = sum(1 for _, _, kind in rows if kind == "le")
    n_ge = sum(1 for _, _, kind in rows if kind == "ge")
    n_art = n_ge + sum(1 for _, _, kind in rows if kind == "eq")
    ncols = n + n_le + n_ge + n_art

    T = []
    basis = []
    si_le = 0
    si_ge = 0
    ai = n + n_le + n_ge
    for r, b, kind in rows:
        row = r + [Q(0)] * (n_le + n_ge + n_art) + [b]
        if kind == "le":                       # +1 slack, basic and feasible
            row[n + si_le] = Q(1)
            basis.append(n + si_le)
            si_le += 1
        elif kind == "ge":                     # -1 surplus + artificial
            row[n + n_le + si_ge] = Q(-1)
            si_ge += 1
            row[ai] = Q(1)
            basis.append(ai)
            ai += 1
        else:                                  # equality + artificial
            row[ai] = Q(1)
            basis.append(ai)
            ai += 1
        T.append(row)

    # ---- phase 1: minimise the sum of artificials
    cost1 = [Q(0)] * ncols
    for t in range(n + n_le + n_ge, ncols):
        cost1[t] = Q(1)
    T.append(_objective_row(T, basis, cost1, ncols, m))
    st = _simplex(T, basis, ncols, None)
    if st == "unbounded":
        raise LPError("phase 1 unbounded (impossible for a feasibility sum)")
    z1 = -T[-1][-1]        # row stores -z
    if z1 != 0:
        return {"status": "infeasible", "x": None, "obj": None,
                "detail": {"phase1_residual": str(z1)}}

    # ---- purge artificials from the basis -----------------------------------
    # An artificial that stays basic at value 0 can be pushed strictly positive
    # by later pivots (it is no longer blocked, only forbidden to *enter*), which
    # would silently destroy primal feasibility.  So pivot each surviving
    # artificial out; a row with no non-artificial entry is redundant and drops.
    T = T[:-1]
    art_cols = set(range(n + n_le + n_ge, ncols))

    def _purge(T, basis):
        i = 0
        while i < len(T):                   # objective row already removed
            if basis[i] in art_cols:
                row = T[i]
                pcol = next((j for j in range(ncols)
                             if j not in art_cols and row[j] != 0), -1)
                if pcol >= 0:
                    _pivot(T, basis, i, pcol)
                    i += 1
                else:
                    del T[i]
                    del basis[i]
            else:
                i += 1

    _purge(T, basis)

    # ---- phase 2: minimise -c.x, artificials frozen out of the basis
    c_exp = [Q(0)] * n
    offset = Q(0)
    for t, (j, sgn, sh) in enumerate(cols):
        c_exp[t] = c[j] * sgn
        offset += c[j] * sh
    cost2 = [-v for v in c_exp] + [Q(0)] * (ncols - n)
    allowed = [True] * ncols
    for t in art_cols:
        allowed[t] = False

    m2 = len(T)
    T.append(_objective_row(T, basis, cost2, ncols, m2))
    st = _simplex(T, basis, ncols, allowed)
    if st == "unbounded":
        return {"status": "unbounded", "x": None, "obj": None, "detail": {}}

    w = [Q(0)] * ncols
    for i in range(m2):
        w[basis[i]] = T[i][-1]
    if any(w[t] != 0 for t in art_cols):
        raise LPError("an artificial variable is positive after phase 2")

    x = []
    for j in range(n0):
        v = Q(0)
        for t, sgn, sh in cols_of[j]:
            v += sgn * w[t] + sh
        x.append(v)

    # ---- hard feasibility guard: never return a point we cannot certify -----
    for row, b in zip(A_eq, b_eq):
        if sum(r_ * xv for r_, xv in zip(row, x)) != b:
            raise LPError("returned point violates an equality (exact check)")
    for row, b in zip(A_ub, b_ub):
        if sum(r_ * xv for r_, xv in zip(row, x)) > b:
            raise LPError("returned point violates an inequality (exact check)")
    for j in range(n0):
        if lo[j] is not None and x[j] < lo[j]:
            raise LPError("returned point violates a lower bound")
        if hi[j] is not None and x[j] > hi[j]:
            raise LPError("returned point violates an upper bound")

    obj = sum(c[j] * x[j] for j in range(n0))
    return {"status": "optimal", "x": x, "obj": obj,
            "detail": {"ncols": ncols, "m": m2}}


def solve_min(c, A_eq=(), b_eq=(), A_ub=(), b_ub=(), lo=None, hi=None):
    """Exact minimisation, obtained by negating the objective."""
    c = [Q(v) for v in c]
    r = solve_max([-v for v in c], A_eq, b_eq, A_ub, b_ub, lo, hi)
    if r["status"] == "optimal":
        r["obj"] = -r["obj"]
    return r


# ----------------------------------------------------------------------------
# self test
# ----------------------------------------------------------------------------
def _self_test():
    ok = []

    # max x+y  s.t. x+y<=1, x,y>=0  -> 1
    r = solve_max([1, 1], A_ub=[[1, 1]], b_ub=[1], lo=[0, 0])
    ok.append(("basic-le", r["status"] == "optimal" and r["obj"] == 1))

    # max 2x+3y s.t. x+y<=4, x+3y<=6, x,y>=0 -> 9 at the interior vertex (3,1)
    r = solve_max([2, 3], A_ub=[[1, 1], [1, 3]], b_ub=[4, 6], lo=[0, 0])
    ok.append(("vertex", r["status"] == "optimal" and r["obj"] == 9 and r["x"] == [Q(3), Q(1)]))

    # equality + free variable: max x+z s.t. x-z=0, x<=2, z free; -> 2 at (1,1)?  bounded by x<=2 -> x=z=2 -> 4
    r = solve_max([1, 1], A_eq=[[1, -1]], b_eq=[0], A_ub=[[1, 0]], b_ub=[2], lo=[0, None])
    ok.append(("free-var", r["status"] == "optimal" and r["obj"] == 4 and r["x"][1] == Q(2)))

    # upper bound only (lo=None, hi=3): max x -> 3.  Splitting this variable into
    # w+ - w- and bounding both columns used to force x == 0 (silent wrong answer).
    r = solve_max([1], lo=[None], hi=[Q(3)])
    ok.append(("upper-bound-only", r["status"] == "optimal" and r["obj"] == 3
               and r["x"][0] == Q(3)))

    # half-line with an equality: min x s.t. x >= 1 encoded as -x <= -1
    r = solve_max([-1], A_ub=[[-1]], b_ub=[-1], lo=[None], hi=[Q(5)])
    ok.append(("half-line", r["status"] == "optimal" and r["obj"] == -1
               and r["x"][0] == Q(1)))

    # infeasible: x>=3 and x<=1
    r = solve_max([1], A_ub=[[-1], [1]], b_ub=[-3, 1], lo=[0])
    ok.append(("infeasible", r["status"] == "infeasible"))

    # fractional optimum: max x+y s.t. 2x+y<=3, x+2y<=3 -> (1,1) 2 ; and
    # max x s.t. 3x<=1 -> 1/3 exact
    r = solve_max([1], A_ub=[[3]], b_ub=[1], lo=[0])
    ok.append(("exact-fraction", r["status"] == "optimal" and r["obj"] == Q(1, 3)))

    # unbounded: max x, x>=0
    r = solve_max([1], lo=[0])
    ok.append(("unbounded", r["status"] == "unbounded"))

    # mixed <=, >= and equality rows with interleaved negative right-hand sides
    # (the ordering that previously aliased surplus columns onto artificial ones)
    r = solve_max([1], A_ub=[[-1], [1]], b_ub=[-2, 10], A_eq=[[1]], b_eq=[4], lo=[0])
    ok.append(("mixed-signed-rows", r["status"] == "optimal" and r["obj"] == 4))

    r = solve_max([1, 1, 1],
                  A_ub=[[-1, 0, 0], [1, 0, 0], [0, -1, 0], [0, 1, 0], [0, 0, -1], [0, 0, 1]],
                  b_ub=[-1, 5, -1, 5, -1, 5],
                  A_eq=[[1, 1, 1]], b_eq=[7], lo=[0, 0, 0], hi=[5, 5, 5])
    ok.append(("interleaved", r["status"] == "optimal" and r["obj"] == 7 and
               all(Q(1) <= v <= Q(5) for v in r["x"])))

    bad = [name for name, good in ok if not good]
    if bad:
        raise LPError("self-test failures: " + ", ".join(bad))
    return ok


# ----------------------------------------------------------------------------
# independent cross-check against HiGHS (scipy), float-level only
# ----------------------------------------------------------------------------
def cross_check(trials=80, seed=7, tol=1e-7):
    """Compare against scipy.optimize.linprog on random rational LPs.

    The exact solver must (a) report the same optimal objective, and (b) return
    a point that satisfies every constraint exactly.  This is the guard that
    keeps the zero-tolerance claims downstream honest.
    """
    import random
    rng = random.Random(seed)
    try:
        from scipy.optimize import linprog
    except Exception:                                   # pragma: no cover
        return {"skipped": "scipy unavailable"}

    stats = {"trials": 0, "obj_mismatch": 0, "primal_infeasible": 0,
             "status_mismatch": 0, "worst_rel_err": 0.0}
    for _ in range(trials):
        nv = rng.randint(2, 4)
        # exercise every bound type: lower only, both, and upper-only (lo=None)
        lo = [Q(0) if rng.random() < 0.6 else None for _ in range(nv)]
        hi = [Q(rng.randint(2, 9)) if rng.random() < 0.85 else None for _ in range(nv)]
        for i in range(nv):
            if lo[i] is None and hi[i] is None:
                hi[i] = Q(6)
        x0 = []
        for i in range(nv):
            l = lo[i] if lo[i] is not None else hi[i] - Q(6)
            h = hi[i] if hi[i] is not None else l + Q(6)
            x0.append(Q(rng.randint(int(l), int(h))))

        A_eq, b_eq = [], []
        for _r in range(rng.randint(1, min(3, nv))):
            row = [Q(rng.randint(-3, 3)) for _ in range(nv)]
            if all(v == 0 for v in row):
                row[0] = Q(1)
            A_eq.append(row)
            b_eq.append(sum(c * v for c, v in zip(row, x0)))

        A_ub, b_ub = [], []
        for _r in range(rng.randint(2, 6)):
            row = [Q(rng.randint(-3, 3)) for _ in range(nv)]
            slack = Q(rng.randint(0, 3))
            val = sum(c * v for c, v in zip(row, x0))
            if rng.random() < 0.5:
                A_ub.append(row)
                b_ub.append(val + slack)          # <=
            else:
                A_ub.append([-c for c in row])
                b_ub.append(-val + slack)         # >=  (encoded as -row <= ...)

        c = [Q(rng.randint(-4, 4)) for _ in range(nv)]
        mine = solve_max(c, A_eq, b_eq, A_ub, b_ub, lo, hi)
        theirs = linprog([float(-v) for v in c],   # negate: we maximise
                         A_ub=[[float(v) for v in r] for r in A_ub],
                         b_ub=[float(v) for v in b_ub],
                         A_eq=[[float(v) for v in r] for r in A_eq],
                         b_eq=[float(v) for v in b_eq],
                         bounds=[(None if lo[i] is None else float(lo[i]),
                                  None if hi[i] is None else float(hi[i]))
                                 for i in range(nv)],
                         method="highs")
        stats["trials"] += 1
        if not theirs.success:
            continue
        if mine["status"] != "optimal":
            stats["status_mismatch"] += 1
            continue
        x = mine["x"]
        if any(sum(cj * v for cj, v in zip(row, x)) != b for row, b in zip(A_eq, b_eq)):
            stats["primal_infeasible"] += 1
        if any(sum(cj * v for cj, v in zip(row, x)) > b for row, b in zip(A_ub, b_ub)):
            stats["primal_infeasible"] += 1
        ref = -theirs.fun          # min(-c.x) == -max(c.x)
        got = float(mine["obj"])
        err = abs(got - ref) / max(1.0, abs(ref))
        stats["worst_rel_err"] = max(stats["worst_rel_err"], err)
        if err > tol:
            stats["obj_mismatch"] += 1
    return stats


if __name__ == "__main__":
    import sys
    for name, good in _self_test():
        print(f"{'PASS' if good else 'FAIL'}  {name}")
    if "--crosscheck" in sys.argv:
        cc = cross_check(int(sys.argv[sys.argv.index("--crosscheck") + 1])
                         if len(sys.argv) > sys.argv.index("--crosscheck") + 1 else 80)
        print("cross-check vs HiGHS:", cc)
        bad = cc.get("obj_mismatch", 0) + cc.get("primal_infeasible", 0) + cc.get("status_mismatch", 0)
        sys.exit(1 if bad else 0)
