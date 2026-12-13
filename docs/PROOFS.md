# Appendix: Formal Mathematical Proofs (`docs/PROOFS.md`)

**Version**: `P71-v1.1-FINAL`  
**Scope**: Complete, self-contained formal proofs for all theorems, lemmas, and baseline envelopes in Project 71 (*Non-Markovian Information Blind Spots and Certified Optimal Active Probing in Dynamic Viscoelastic Tactile Interaction*).

---

## 1. Preliminaries, System Operators, and Three Separation Distances

### 1.1 Continuous-Time and Discrete-Time Forward Operators
Let $T > 0$, $M \in \mathbb{Z}_{\ge 1}$, $g > 0$, $E_\infty > 0$, $E_k > 0$, and $0 < \tau_1 < \dots < \tau_M < \infty$ (with relaxation rates $\lambda_k := 1/\tau_k$ and instantaneous modulus $E_0 := E_\infty + \sum_{k=1}^M E_k$).

* **Continuous-Time Model**: For an absolutely continuous input $u \in \mathrm{AC}([0, T]; \mathbb{R}_{\ge 0})$ and initial modal residual vector $c = (c_1, \dots, c_M)^\top \in \mathbb{R}^M$, the $M$-dimensional hidden state $s_k(t)$ and noise-free observation $\mathcal{F}_0(u, c)(t)$ satisfy:
  $$\dot{s}_k(t) = -\lambda_k s_k(t) + g E_k \dot{u}(t) \quad (\text{a.e. } t \in [0, T]), \qquad s_k(0) = c_k, \qquad \mathcal{F}_0(u, c)(t) = g E_\infty u(t) + \sum_{k=1}^{M} s_k(t).$$
* **Discrete-Time ZOH Model**: On a uniform grid $t_n = n \Delta t$ ($n \in \{0, 1, \dots, N\}$, $\Delta t = T/N$) with $\alpha_k := e^{-\Delta t / \tau_k} \in (0, 1)$, the zero-order-hold (Stieltjes step) recursion is:
  $$s_{k, n+1} = \alpha_k s_{k, n} + g E_k (u_{n+1} - u_n), \qquad s_{k, 0} = c_k, \qquad \big(\mathcal{F}_0(u, c)\big)_n = g E_\infty u_n + \sum_{k=1}^{M} s_{k, n}.$$
  In matrix form, $\mathcal{F}_0(u, c) = H_u u + H_c c$, where $(H_c)_{n, k} = \alpha_k^n$.

### 1.2 Feasible State Space, Safe/Danger Sets, and Three Separation Distances
Let $\mathcal{U} := \{u : 0 \le u_n \le F_{\max},\; |u_{n+1} - u_n| \le L \Delta t\}$ (or its continuous-time counterpart $0 \le u(t) \le F_{\max},\; |\dot{u}(t)| \le L$ a.e.), and let $\mathcal{Z} := \{z = (u, c) : u \in \mathcal{U},\; c \in \mathcal{C}_{\text{reach}}(u_0, F_{\max}, L)\}$.

Given friction coefficient $\mu > 0$, nominal terminal tangential load $F_t \ge 0$, and ordered safety margins $0 \le m_{\text{fail}} < m_{\text{safe}}$, define the terminal friction margin $m(u) := \mu u_N - F_t$, the **safe set** $\mathcal{S} := \{z \in \mathcal{Z} : m(u) \ge m_{\text{safe}}\}$, and the **danger set** $\mathcal{D} := \{z \in \mathcal{Z} : m(u) \le m_{\text{fail}}\}$. Their minimum terminal load gap is:
$$\Delta u^* := \inf_{z_A \in \mathcal{S},\, z_B \in \mathcal{D}} (u_{A, N} - u_{B, N}) \ge \frac{m_{\text{safe}} - m_{\text{fail}}}{\mu} > 0.$$

Under deterministic $L_\infty$ observation noise $\|e\|_\infty \le \delta$ ($\delta \ge 0$) and an active probing action $p \in \mathcal{P}_{\text{safe}} := \{p \in \mathbb{R}^{N+1} : \|p\|_\infty \le p_{\max}\}$ with forward operator $\mathcal{F}_p$, we strictly distinguish three domain subsets of $\mathcal{S} \times \mathcal{D}$:
1. **Exact Zero-Residual Collision Set**:
   $$\mathcal{Q}_0 := \big\{(z_A, z_B) \in \mathcal{S} \times \mathcal{D} \;\big|\; \mathcal{F}_0(z_A) = \mathcal{F}_0(z_B)\big\}.$$
2. **Full $\delta$-Noise Blind Set**:
   $$\mathcal{Q}_\delta := \big\{(z_A, z_B) \in \mathcal{S} \times \mathcal{D} \;\big|\; \|\mathcal{F}_0(z_A) - \mathcal{F}_0(z_B)\|_\infty \le 2\delta\big\}.$$
3. **Unconstrained Safe–Danger Pair Set**: $\mathcal{S} \times \mathcal{D}$.

Clearly $\mathcal{Q}_0 \subseteq \mathcal{Q}_\delta \subseteq \mathcal{S} \times \mathcal{D}$. Correspondingly, we define three distinct separation distances (with the convention $\inf \emptyset = +\infty$):
$$D_0(p) := \inf_{(z_A, z_B) \in \mathcal{Q}_0} \|\mathcal{F}_p(z_A) - \mathcal{F}_p(z_B)\|_\infty, \qquad D_\delta(p) := \inf_{(z_A, z_B) \in \mathcal{Q}_\delta} \|\mathcal{F}_p(z_A) - \mathcal{F}_p(z_B)\|_\infty,$$
$$D_{\text{all}}(p) := \inf_{(z_A, z_B) \in \mathcal{S} \times \mathcal{D}} \|\mathcal{F}_p(z_A) - \mathcal{F}_p(z_B)\|_\infty.$$
By set inclusion, $D_{\text{all}}(p) \le D_\delta(p) \le D_0(p)$ holds for all $p \in \mathcal{P}_{\text{safe}}$.

---

## 2. Formal Proof of T-S1R: Physically Reachable History Set and Inner/Outer Nesting

**Theorem 1 (T-S1R: Reachable History Interval and Multi-Modal Nesting).**
Let $u_{\text{hist}} \in \mathrm{AC}_{\text{loc}}((-\infty, 0]; \mathbb{R})$ satisfy $0 \le u_{\text{hist}}(s) \le F_{\max}$ for all $s \le 0$, $|\dot{u}_{\text{hist}}(s)| \le L$ a.e. on $(-\infty, 0]$, and $u_{\text{hist}}(0) = u_0 \in [0, F_{\max}]$.
1. For $M = 1$, the exact physically reachable set of $c_1 = g E_1 \int_{-\infty}^{0} e^{s/\tau_1}\dot{u}_{\text{hist}}(s)\,ds$ is the closed interval:
   $$\mathcal{C}_{\text{reach}}(u_0, F_{\max}, L) = \left[-g E_1 L \tau_1 \left(1 - e^{-(F_{\max}-u_0)/(L\tau_1)}\right),\;\; g E_1 L \tau_1 \left(1 - e^{-u_0/(L\tau_1)}\right)\right].$$
2. For $M \ge 2$ and any finite history horizon $T_h = N_h \Delta t > 0$ ($N_h \in \mathbb{Z}_{\ge 1}$), decompose $c_k = c_k^{\text{win}}(u_{\text{hist}}|_{[-T_h, 0]}) + e^{-T_h/\tau_k} r_k^{\text{tail}}$, where $r_k^{\text{tail}} := g E_k \int_{-\infty}^{-T_h} e^{(s+T_h)/\tau_k}\dot{u}_{\text{hist}}(s)\,ds$. Define:
   * **Reachable Inner Set** $\mathcal{C}_{\text{in}}(u_0)$: set $r_k^{\text{tail}} = 0$ for all $k=1,\dots,M$ (constant pre-history $u_{\text{hist}}(s) \equiv u_{\text{hist}}(-T_h)$ for $s \le -T_h$).
   * **Certified Outer Set** $\mathcal{C}_{\text{out}}(u_0)$: retain shared history $u_{\text{hist}}|_{[-T_h, 0]}$ and constrain each $r_k^{\text{tail}}$ by the linear box:
     $$\max\big(g E_k(u_{\text{hist}}(-T_h) - F_{\max}),\; -g E_k L \tau_k\big) \le r_k^{\text{tail}} \le \min\big(g E_k u_{\text{hist}}(-T_h),\; g E_k L \tau_k\big).$$
   Then $\mathcal{C}_{\text{in}}(u_0) \subseteq \mathcal{C}_{\text{reach}}(u_0, F_{\max}, L) \subseteq \mathcal{C}_{\text{out}}(u_0)$, and the Hausdorff distance satisfies $d_H(\mathcal{C}_{\text{in}}, \mathcal{C}_{\text{out}}) = O(e^{-T_h/\tau_M})$.

**Proof.**
*Part 1 ($M=1$)*: Since $0 \le u_{\text{hist}}(s) \le F_{\max}$ is bounded, $\lim_{s \to -\infty} e^{s/\tau_1} u_{\text{hist}}(s) = 0$. Integration by parts yields:
$$c_1 = g E_1 \left[ e^{s/\tau_1} u_{\text{hist}}(s) \right]_{-\infty}^{0} - \frac{g E_1}{\tau_1} \int_{-\infty}^{0} e^{s/\tau_1} u_{\text{hist}}(s)\,ds = g E_1 u_0 - \frac{g E_1}{\tau_1} \int_{-\infty}^{0} e^{s/\tau_1} u_{\text{hist}}(s)\,ds.$$
By the Lipschitz constraint $|\dot{u}_{\text{hist}}(s)| \le L$ and boundary $u_{\text{hist}}(0) = u_0$, every feasible trajectory satisfies the pointwise envelope:
$$u_{\text{hist}}^-(s) := \max(0,\, u_0 + L s) \le u_{\text{hist}}(s) \le \min(F_{\max},\, u_0 - L s) =: u_{\text{hist}}^+(s), \qquad \forall s \le 0.$$
Both $u_{\text{hist}}^-$ and $u_{\text{hist}}^+$ belong to $\mathrm{AC}_{\text{loc}}((-\infty, 0])$ and satisfy all physical constraints. Because the integral kernel $-\frac{g E_1}{\tau_1} e^{s/\tau_1} < 0$ is strictly negative everywhere on $(-\infty, 0]$, $c_1$ is maximized uniquely at $u_{\text{hist}}^-$ and minimized uniquely at $u_{\text{hist}}^+$:
$$c_1^{\max} = g E_1 \int_{-u_0/L}^{0} e^{s/\tau_1} L \, ds = g E_1 L \tau_1 \left(1 - e^{-u_0/(L\tau_1)}\right),$$
$$c_1^{\min} = g E_1 \int_{-(F_{\max}-u_0)/L}^{0} e^{s/\tau_1} (-L) \, ds = -g E_1 L \tau_1 \left(1 - e^{-(F_{\max}-u_0)/(L\tau_1)}\right).$$
By convexity of the feasible trajectory set and linearity of the integral functional, every value in $[c_1^{\min}, c_1^{\max}]$ is attained by a convex combination of $u_{\text{hist}}^-$ and $u_{\text{hist}}^+$.

*Part 2 ($M \ge 2$)*:
- *Inner inclusion*: For any $c \in \mathcal{C}_{\text{in}}(u_0)$, extending the finite-window trajectory by $u_{\text{hist}}(s) \equiv u_{\text{hist}}(-T_h)$ for $s \le -T_h$ produces a globally feasible history with $\dot{u}_{\text{hist}}(s) = 0$ on $(-\infty, -T_h)$, hence $r_k^{\text{tail}} = 0$ and $c \in \mathcal{C}_{\text{reach}}(u_0, F_{\max}, L)$.
- *Outer inclusion*: For any $c \in \mathcal{C}_{\text{reach}}(u_0, F_{\max}, L)$ generated by a feasible $u_{\text{hist}}$, applying Part 1 at time $t = -T_h$ with endpoint $u_{-T_h} := u_{\text{hist}}(-T_h)$ gives:
  $$r_k^{\text{tail}} \le g E_k L \tau_k \left(1 - e^{-u_{-T_h}/(L\tau_k)}\right) \le \min\big(g E_k u_{-T_h},\; g E_k L \tau_k\big),$$
  where we used $1 - e^{-x} \le \min(x, 1)$ for $x \ge 0$. Symmetrically,
  $$r_k^{\text{tail}} \ge -g E_k L \tau_k \left(1 - e^{-(F_{\max}-u_{-T_h})/(L\tau_k)}\right) \ge \max\big(g E_k(u_{-T_h} - F_{\max}),\; -g E_k L \tau_k\big).$$
  Thus $c \in \mathcal{C}_{\text{out}}(u_0)$.
- *Hausdorff convergence*: For any $c \in \mathcal{C}_{\text{out}}(u_0)$, setting $r_k^{\text{tail}} = 0$ with the same finite history yields $c' \in \mathcal{C}_{\text{in}}(u_0)$ with $|c_k - c'_k| = e^{-T_h/\tau_k}|r_k^{\text{tail}}| \le g E_k \min(F_{\max}, L\tau_k) e^{-T_h/\tau_k} \le C e^{-T_h/\tau_M}$, establishing $d_H(\mathcal{C}_{\text{in}}, \mathcal{C}_{\text{out}}) = O(e^{-T_h/\tau_M})$. $\blacksquare$

> **Remark on Discrete Outer-Set Vertices & Verified Window Lengths**: In the discrete ZOH LP formulation, an outer-set optimal vertex in $\mathcal{C}_{\text{out}}$ verifies per-mode envelope feasibility and exact forward collision, but is **not** claimed to be jointly generated by a single physical pre-history on $(-\infty, -T_h]$. In the $M=2$ rational benchmark ($\alpha_1 = 1/2, \alpha_2 = 3/4$), inner-set saturation at $R_{\text{abs}}^*(0) = 533/2880$ is rigorously verified via exact rational LP for window lengths $N_h \in \{4, 8, 16\}$ (while $N_h = 2$ yields $41/576$).

---

## 3. Formal Proof of Theorem 2 (T-S2): Multi-Modal Same-Initial-Load Blind Spot

**Theorem 2 (T-S2: Same-Initial-Load Zero-Noise Dynamic Blind Spot).**
Let $M = 2$ with $g, E_\infty, E_1, E_2 > 0$ and $0 < \tau_1 < \tau_2 < \infty$ ($\lambda_1 > \lambda_2 > 0$). Define the characteristic polynomial:
$$P(p) := E_0 p^2 + \big((E_\infty + E_1)\lambda_2 + (E_\infty + E_2)\lambda_1\big) p + E_\infty \lambda_1 \lambda_2.$$
1. $P(p) = 0$ has two distinct strictly negative real roots $-r_1, -r_2$ satisfying the strict interlacing $0 < r_2 < \lambda_2 < r_1 < \lambda_1$.
2. Suppose $(u_A, c_A), (u_B, c_B) \in \mathcal{Z}$ share the **same initial load** $u_A(0) = u_B(0) = u_0 \in (0, F_{\max})$ and satisfy initial modal cancellation $\Delta c_1 := c_{B, 1} - c_{A, 1} = \gamma \neq 0$, $\Delta c_2 := c_{B, 2} - c_{A, 2} = -\gamma$. Then under zero noise ($\delta = 0$) and continuous-time full observation ($\Delta t \to 0$), exact collision $\mathcal{F}_0(u_A, c_A)(t) \equiv \mathcal{F}_0(u_B, c_B)(t)$ for all $t \in [0, T]$ holds if and only if $\Delta u(t) := u_B(t) - u_A(t)$ is given by:
   $$\Delta u(t) = \frac{\gamma(\lambda_1 - \lambda_2)}{g E_0 (r_1 - r_2)} \left(e^{-r_2 t} - e^{-r_1 t}\right), \qquad \forall t \in [0, T].$$
3. For the net unloading task $q_{\text{unload}}(u) := u(0) - u(T)$, there exists $\gamma \neq 0$ such that both worlds remain physically feasible, yielding a sampling-rate-immune minimax risk lower bound for all $\Delta t > 0$ and $\delta \ge 0$:
   $$R_{\text{abs}}^*(\delta) \ge R_{\text{abs}}^*(0) \ge \frac{|\gamma|(\lambda_1 - \lambda_2)}{2 g E_0 (r_1 - r_2)} \left(e^{-r_2 T} - e^{-r_1 T}\right) > 0.$$

**Proof.**
1. *Root Interlacing*: Evaluate $P(p)$ at $0, -\lambda_2, -\lambda_1$:
   - $P(0) = E_\infty \lambda_1 \lambda_2 > 0$;
   - $P(-\lambda_2) = E_0 \lambda_2^2 - (E_\infty + E_1)\lambda_2^2 - (E_\infty + E_2)\lambda_1 \lambda_2 + E_\infty \lambda_1 \lambda_2 = E_2 \lambda_2(\lambda_2 - \lambda_1) < 0$;
   - $P(-\lambda_1) = E_0 \lambda_1^2 - (E_\infty + E_1)\lambda_1\lambda_2 - (E_\infty + E_2)\lambda_1^2 + E_\infty \lambda_1 \lambda_2 = E_1 \lambda_1(\lambda_1 - \lambda_2) > 0$.
   By the Intermediate Value Theorem and $\deg(P) = 2$, $P(p)$ has exactly one root $-r_1 \in (-\lambda_1, -\lambda_2)$ and one root $-r_2 \in (-\lambda_2, 0)$, so $0 < r_2 < \lambda_2 < r_1 < \lambda_1$.

2. *Laplace Transform and Inversion*: Let $\Delta s_k := s_{B,k} - s_{A,k}$ and $\Delta y := \mathcal{F}_0(u_B, c_B) - \mathcal{F}_0(u_A, c_A)$. The difference system satisfies $\Delta u(0) = 0$, $\Delta s_1(0) = \gamma$, $\Delta s_2(0) = -\gamma$, $\dot{\Delta s}_k + \lambda_k \Delta s_k = g E_k \dot{\Delta u}$, and $\Delta y = g E_\infty \Delta u + \Delta s_1 + \Delta s_2$. Extending $\Delta u(t)$ as a bounded function on $[0, \infty)$ so that $\Delta y(t) \equiv 0$ for all $t \ge 0$ and taking the unilateral Laplace transform (with $\Delta u(0)=0$):
   $$\Delta S_k(p) = \frac{g E_k p \Delta U(p) + \Delta s_k(0)}{p + \lambda_k}, \qquad g\left(E_\infty + \frac{E_1 p}{p + \lambda_1} + \frac{E_2 p}{p + \lambda_2}\right)\Delta U(p) + \frac{\gamma}{p + \lambda_1} - \frac{\gamma}{p + \lambda_2} = 0.$$
   Multiplying both sides by $(p + \lambda_1)(p + \lambda_2)$ gives $g P(p) \Delta U(p) = \gamma(\lambda_1 - \lambda_2)$. Since $P(p) = E_0(p + r_1)(p + r_2)$, partial fraction decomposition yields:
   $$\Delta U(p) = \frac{\gamma(\lambda_1 - \lambda_2)}{g E_0 (r_1 - r_2)} \left(\frac{1}{p + r_2} - \frac{1}{p + r_1}\right).$$
   By uniqueness of the Laplace inverse on $[0, T]$, $\Delta u(t) = \frac{\gamma(\lambda_1 - \lambda_2)}{g E_0 (r_1 - r_2)}(e^{-r_2 t} - e^{-r_1 t})$. Conversely, direct substitution into the state equations confirms $\Delta y(t) \equiv 0$ on $[0, T]$.

3. *Reachability and Sampling-Rate Immunity*: Because $e^{s/\tau_1}$ and $e^{s/\tau_2}$ are linearly independent on $(-\infty, 0]$ for $\tau_1 \neq \tau_2$, there exists a smooth compactly supported perturbation $\phi(s)$ on $(-\infty, 0]$ with $\phi(0) = 0$ such that $\int_{-\infty}^0 e^{s/\tau_1}\dot{\phi}(s)\,ds = -\int_{-\infty}^0 e^{s/\tau_2}\dot{\phi}(s)\,ds \neq 0$. Scaling $\phi$ by a sufficiently small factor $\epsilon > 0$ around the constant history $u_A(s) \equiv u_0 \in (0, F_{\max})$ yields a feasible history $u_{B,\text{hist}} = u_0 + \epsilon \phi$ with $\Delta c_1 = -\Delta c_2 = \gamma \neq 0$, while ensuring $u_B(t) = u_0 + \Delta u(t) \in [0, F_{\max}]$ and $|\dot{u}_B(t)| \le L$ on $[0, T]$. Since $\mathcal{F}_0(u_A, c_A)(t) \equiv \mathcal{F}_0(u_B, c_B)(t)$ on the entire continuum $[0, T]$, the two worlds are indistinguishable on any discrete sampling grid $\Delta t > 0$ and for any noise level $\delta \ge 0$. Because $q_{\text{unload}}(u_A) = 0$ and $|q_{\text{unload}}(u_B)| = |\Delta u(T)| > 0$, the Chebyshev radius lower bound $R_{\text{abs}}^*(\delta) \ge \frac{1}{2}|q_{\text{unload}}(u_A) - q_{\text{unload}}(u_B)|$ yields the stated bound. $\blacksquare$

---

## 4. Formal Proof of Theorem 3 (T-S3A): Additive Probing No-Go Theorem

**Theorem 3 (T-S3A: Additive Probing No-Go in Linear Viscoelastic Systems).**
Consider the linear observation operator $\mathcal{F}_0(u, c) = \mathcal{H} u + \mathcal{C} c$ (continuous-time or discrete-time) with $\|e\|_\infty \le \delta$. Let $((u_A, c_A), (u_B, c_B)) \in \mathcal{P}_\delta$ be any passive $\delta$-collision pair ($\|\mathcal{F}_0(u_A, c_A) - \mathcal{F}_0(u_B, c_B)\|_\infty \le 2\delta$). Suppose an additive probing input $p$ is applied, yielding $y = \mathcal{F}_0(u + p, c) + e$, under either:
1. an arbitrary open-loop signal $p$, or
2. a well-posed causal closed-loop policy $p = \pi(y)$ (meaning that for every exogenous signal $y_{\text{exog}}$, the closed-loop equation $y = y_{\text{exog}} + \mathcal{H}\pi(y)$ admits a unique solution $y_{\text{cl}}$; in discrete time, strict causality $p_n = \pi_n(y_0, \dots, y_{n-1})$ automatically guarantees well-posedness).

If the resulting probe $p^*$ preserves feasibility ($u_A + p^*, u_B + p^* \in \mathcal{U}$), then the two worlds remain strictly indistinguishable under active probing, and no estimator can reduce the minimax risk lower bound.

**Proof.**
1. *Open-Loop Case*: By linearity of $\mathcal{H}$, $\mathcal{F}_0(u_A + p, c_A) - \mathcal{F}_0(u_B + p, c_B) = (\mathcal{F}_0(u_A, c_A) + \mathcal{H}p) - (\mathcal{F}_0(u_B, c_B) + \mathcal{H}p) = \mathcal{F}_0(u_A, c_A) - \mathcal{F}_0(u_B, c_B)$. Thus the $2\delta$-collision condition is identically preserved.
2. *Causal Closed-Loop Case*: Define the passive midpoint observation and corresponding adversarial noise realizations:
   $$y_{\text{mid}} := \frac{1}{2}\big(\mathcal{F}_0(u_A, c_A) + \mathcal{F}_0(u_B, c_B)\big), \qquad e_A := y_{\text{mid}} - \mathcal{F}_0(u_A, c_A), \qquad e_B := y_{\text{mid}} - \mathcal{F}_0(u_B, c_B).$$
   By the passive collision hypothesis, $\|e_A\|_\infty = \|e_B\|_\infty = \frac{1}{2}\|\mathcal{F}_0(u_A, c_A) - \mathcal{F}_0(u_B, c_B)\|_\infty \le \delta$, so both $e_A$ and $e_B$ are valid noise signals. By well-posedness of $\pi$, let $y_{\text{cl}}$ be the unique solution to $y_{\text{cl}} = y_{\text{mid}} + \mathcal{H}\pi(y_{\text{cl}})$, and set $p^* := \pi(y_{\text{cl}})$. Substituting $(p^*, e_A)$ into World A and $(p^*, e_B)$ into World B gives:
   $$y_A = \mathcal{F}_0(u_A + p^*, c_A) + e_A = \mathcal{F}_0(u_A, c_A) + \mathcal{H}p^* + \big(y_{\text{mid}} - \mathcal{F}_0(u_A, c_A)\big) = y_{\text{mid}} + \mathcal{H}p^* = y_{\text{cl}},$$
   $$y_B = \mathcal{F}_0(u_B + p^*, c_B) + e_B = \mathcal{F}_0(u_B, c_B) + \mathcal{H}p^* + \big(y_{\text{mid}} - \mathcal{F}_0(u_B, c_B)\big) = y_{\text{mid}} + \mathcal{H}p^* = y_{\text{cl}}.$$
   Because $y_A \equiv y_B \equiv y_{\text{cl}}$ at every time step, the causal policy outputs the identical probe $p_A = \pi(y_A) = \pi(y_B) = p_B = p^*$. Hence the two worlds produce identical observable transcripts $(y_{\text{cl}}, p^*)$ and cannot be separated by any estimator. $\blacksquare$

---

## 5. Formal Proof of Upgraded Theorem 4 (T-S3B + A-S4B): State-Dependent Modulation and Model-Free $2p^*$ Tight Bound

**Theorem 4 (State-Dependent Bilinear Modulation and Model-Free $2p^*$ Tight Bound).**
Consider the discrete-time bilinearly modulated operator $\big(\mathcal{F}_p(u, c)\big)_n := \big(\mathcal{F}_0(u, c)\big)_n + \kappa u_n p_n$ ($\kappa \ge 0$; the thresholds below presuppose $\kappa > 0$, and the degenerate case $\kappa = 0$ is covered by Part 4), safe probe set $\mathcal{P}_{\text{safe}} := \{p \in \mathbb{R}^{N+1} : \|p\|_\infty \le p_{\max}\}$, and terminal pulse probes $p^{(N)} = (0, \dots, 0, p_N)$ with $p_N \in (0, p_{\max}]$. Define the pair-level and gap-level thresholds:
$$p^* := \frac{2\delta}{\kappa \Delta u^*}, \qquad 2p^* := \frac{4\delta}{\kappa \Delta u^*}.$$
Define the minimum probing resource thresholds (as infima) over $\mathcal{Q}_0$ and $\mathcal{Q}_\delta$:
$$B_{\min}^{(0)} := \inf_{p \in \mathcal{P}_{\text{safe}}} \big\{\|p\|_2^2 \;\big|\; D_0(p) > 2\delta\big\}, \qquad B_{\min}^{(\delta)} := \inf_{p \in \mathcal{P}_{\text{safe}}} \big\{\|p\|_2^2 \;\big|\; D_\delta(p) > 2\delta\big\}.$$
Then:
1. **Zero-Residual Collision Set $\mathcal{Q}_0$**: If $\kappa > 0$ and $\mathcal{Q}_0 \neq \emptyset$, then for any terminal pulse $p^{(N)}$ with $p_N > 0$, $D_0(p^{(N)}) \ge \kappa \Delta u^* p_N$. In particular, **$p_N > p^*$** certifies strict separation $D_0(p^{(N)}) > 2\delta$. If $p_{\max} > p^*$, then $B_{\min}^{(0)} \le (p^*)^2$; if $\mathcal{Q}_0$ contains a witness pair $(z_A^*, z_B^*)$ with $\|u_A^* - u_B^*\|_\infty = \Delta u^*$, then $B_{\min}^{(0)} = (p^*)^2$ (attained as an infimum; equality $p_N = p^*$ only hits the decision boundary $D_0(p^{(N)}) = 2\delta$ and does not certify strict separation).
2. **Full $\delta$-Noise Blind Set $\mathcal{Q}_\delta$ (Model-Free $2p^*$ Tight Bound)**: Regardless of the specific passive operator $\mathcal{F}_0$ (hence **completely independent of any viscoelastic model mismatch $E_{\text{model}}$**), for any terminal pulse $p^{(N)}$ with $p_N > 0$:
   $$D_\delta(p^{(N)}) \ge \kappa \Delta u^* p_N - 2\delta.$$
   Consequently, **$p_N > 2p^*$** strictly certifies $D_\delta(p^{(N)}) > 2\delta$, yielding $B_{\min}^{(\delta)} \le (2p^*)^2 = 4(p^*)^2$ whenever $p_{\max} > 2p^*$. Moreover, $2p^*$ is **worst-case tight** over the model-independent passive residual interval $[-2\delta, 2\delta]$: if there exists $(z_A, z_B) \in \mathcal{Q}_\delta$ with $u_{A,N} - u_{B,N} = \Delta u^*$ and adversarial passive residual $\big(\mathcal{F}_0(z_A) - \mathcal{F}_0(z_B)\big)_N = -2\delta$, then $d(p^*) = 0$ (exact collision) and $d(2p^*) = 2\delta$ (boundary contact, no strict separation).
3. **Unconstrained Set $\mathcal{S} \times \mathcal{D}$**: Letting $M_0 := \sup_{(z_A, z_B) \in \mathcal{S} \times \mathcal{D}} |(\mathcal{F}_0(z_A) - \mathcal{F}_0(z_B))_N| < \infty$, any terminal pulse with $p_N > \frac{2\delta + M_0}{\kappa \Delta u^*}$ certifies $D_{\text{all}}(p^{(N)}) > 2\delta$.
4. **Infeasibility Phase Transition** (stated under the premise $\mathcal{Q}_0 \neq \emptyset$; otherwise the claim is vacuous). If $\kappa = 0$, or if $\mathcal{Q}_0$ contains $(z_A^*, z_B^*)$ with $\kappa p_{\max} \|u_A^* - u_B^*\|_\infty \le 2\delta$ (equivalently $p_{\max} \le p^*$ for that witness), then $D_0(p) \le 2\delta$ for all $p \in \mathcal{P}_{\text{safe}}$, whence $B_{\min}^{(0)} = B_{\min}^{(\delta)} = +\infty$. If only $p_{\max} \le 2p^*$ holds, no admissible probe can **guarantee worst-case separation** over $\mathcal{Q}_\delta$ (the strict condition $p_N > 2p^*$ is unattainable); this is a failure of the guarantee, **not** a proof that every individual pair is inseparable.

**Proof.**
1. *On $\mathcal{Q}_0$*: For any $(z_A, z_B) \in \mathcal{Q}_0$, $\mathcal{F}_0(z_A) = \mathcal{F}_0(z_B)$ and $u_{A, N} - u_{B, N} \ge \Delta u^*$. Hence:
   $$\|\mathcal{F}_{p^{(N)}}(z_A) - \mathcal{F}_{p^{(N)}}(z_B)\|_\infty \ge \big|\kappa (u_{A, N} - u_{B, N}) p_N\big| \ge \kappa \Delta u^* p_N.$$
   Taking the infimum over $\mathcal{Q}_0$ gives $D_0(p^{(N)}) \ge \kappa \Delta u^* p_N$. Thus $p_N > p^* = \frac{2\delta}{\kappa \Delta u^*} \implies D_0(p^{(N)}) > 2\delta$. Taking $p_N \downarrow p^*$ yields $B_{\min}^{(0)} \le (p^*)^2$. If $(z_A^*, z_B^*) \in \mathcal{Q}_0$ satisfies $\|u_A^* - u_B^*\|_\infty = \Delta u^*$, then for any $p \in \mathcal{P}_{\text{safe}}$, $D_0(p) \le \kappa \|u_A^* - u_B^*\|_\infty \|p\|_\infty \le \kappa \Delta u^* \|p\|_2$, so $D_0(p) > 2\delta \implies \|p\|_2 > p^*$, giving $B_{\min}^{(0)} = (p^*)^2$.
2. *On $\mathcal{Q}_\delta$*: For any $(z_A, z_B) \in \mathcal{Q}_\delta$, $|(\mathcal{F}_0(z_A) - \mathcal{F}_0(z_B))_N| \le \|\mathcal{F}_0(z_A) - \mathcal{F}_0(z_B)\|_\infty \le 2\delta$. By the reverse triangle inequality:
   $$\|\mathcal{F}_{p^{(N)}}(z_A) - \mathcal{F}_{p^{(N)}}(z_B)\|_\infty \ge \big|(\mathcal{F}_0(z_A) - \mathcal{F}_0(z_B))_N + \kappa (u_{A, N} - u_{B, N}) p_N\big| \ge \kappa \Delta u^* p_N - 2\delta.$$
   Taking the infimum over $\mathcal{Q}_\delta$ gives $D_\delta(p^{(N)}) \ge \kappa \Delta u^* p_N - 2\delta$. Therefore $p_N > 2p^* = \frac{4\delta}{\kappa \Delta u^*} \implies D_\delta(p^{(N)}) > 2\delta$. Notice that $\mathcal{F}_0$ enters only through the bound $|\Delta y_{0, N}| \le 2\delta$, so the guarantee is completely model-free. For tightness, if $\Delta y_{0, N} = -2\delta$ and $u_{A, N} - u_{B, N} = \Delta u^*$, then $d(p_N) = |-2\delta + \kappa \Delta u^* p_N|$, which evaluates to $d(p^*) = 0$ and $d(2p^*) = 2\delta$.
3. *On $\mathcal{S} \times \mathcal{D}$*: Identical to Part 2 with $2\delta$ replaced by $M_0$.
4. *Phase Transition*: For any $p \in \mathcal{P}_{\text{safe}}$, $D_\delta(p) \le D_0(p) \le \kappa \|u_A^* - u_B^*\|_\infty \|p\|_\infty \le \kappa \|u_A^* - u_B^*\|_\infty p_{\max} \le 2\delta$. Thus the feasible set $\{p \in \mathcal{P}_{\text{safe}} : D_0(p) > 2\delta\}$ is empty, so $B_{\min}^{(0)} = B_{\min}^{(\delta)} = +\infty$. $\blacksquare$

---

## 6. Formal Proof of Positive Theorem A (A-S4A): Shared Material Parameter Immunity

**Theorem A (Shared Material Parameter Uncertainty Immunity).**
Let $\Theta \subset (0, 1)^M \times \mathbb{R}_{>0}^M$ be a compact uncertainty set of stable viscoelastic parameters $\theta = (\alpha_1, \dots, \alpha_M, E_1, \dots, E_M)$ that are **globally shared** across both worlds ($\theta_A = \theta_B = \theta$) and all time steps. Assume:
1. The safe set $\mathcal{S}$ and danger set $\mathcal{D}$ are defined by **parameter-independent physical thresholds** ($u_{A, N} \ge u_{\text{safe}}$, $u_{B, N} \le u_{\text{fail}}$, with $\Delta u^* := u_{\text{safe}} - u_{\text{fail}} > 0$);
2. The modulation operator $\kappa u_n p_n$ has a **fixed** coupling $\kappa > 0$.

For each $\theta \in \Theta$, let $\mathcal{Q}_0(\theta) := \{(z_A, z_B) \in \mathcal{S} \times \mathcal{D} : \mathcal{F}_{0, \theta}(z_A) = \mathcal{F}_{0, \theta}(z_B)\}$ and $D_0(p; \theta) := \inf_{(z_A, z_B) \in \mathcal{Q}_0(\theta)} \|\mathcal{F}_{p, \theta}(z_A) - \mathcal{F}_{p, \theta}(z_B)\|_\infty$. Then for any terminal pulse $p^{(N)} = (0, \dots, 0, p_N)$ ($p_N > 0$):
1. **Parameter-Independent Lower Bound**:
   $$D_0(p^{(N)}; \theta) \ge \kappa p_N \Delta u^*, \qquad \forall \theta \in \Theta.$$
2. **Robust Optimal Equality**: If $\Theta$ contains a nominal parameter $\theta^0$ admitting a collision witness $(z_A^0, z_B^0) \in \mathcal{Q}_0(\theta^0)$ with $u_{A, N}^0 - u_{B, N}^0 = \Delta u^*$, then:
   $$\inf_{\theta \in \Theta} D_0(p^{(N)}; \theta) = \kappa p_N \Delta u^*.$$
   Consequently, for any $p_N > p^* = \frac{2\delta}{\kappa \Delta u^*}$, certification holds across **any** compact stable parameter set $\Theta$ (i.e., the tolerable parameter uncertainty radius under these assumptions is $\varepsilon_{\max} = +\infty$).
3. **Modal Degeneracy Emptiness ($M = 2$, Same Initial Load)**: If $M = 2$ and $u_{A, 0} = u_{B, 0} = u_0$ is enforced, then at exact modal degeneracy $\alpha_1 = \alpha_2$, $\mathcal{Q}_0(\theta) = \emptyset$, so $D_0(p^{(N)}; \theta) = +\infty$.

**Proof.**
1. *Lower Bound*: Fix any $\theta \in \Theta$. If $\mathcal{Q}_0(\theta) = \emptyset$, then $D_0(p^{(N)}; \theta) = +\infty \ge \kappa p_N \Delta u^*$ trivially. Otherwise, for every $(z_A, z_B) \in \mathcal{Q}_0(\theta)$, the shared passive viscoelastic responses cancel identically: $\mathcal{F}_{0, \theta}(z_A) - \mathcal{F}_{0, \theta}(z_B) = 0$. Therefore:
   $$\|\mathcal{F}_{p^{(N)}, \theta}(z_A) - \mathcal{F}_{p^{(N)}, \theta}(z_B)\|_\infty = \kappa p_N |u_{A, N} - u_{B, N}| \ge \kappa p_N (u_{\text{safe}} - u_{\text{fail}}) = \kappa p_N \Delta u^*.$$
   Taking the infimum over $\mathcal{Q}_0(\theta)$ yields $D_0(p^{(N)}; \theta) \ge \kappa p_N \Delta u^*$.
2. *Robust Optimal Equality*: Taking the infimum over $\theta \in \Theta$ gives $\inf_{\theta \in \Theta} D_0(p^{(N)}; \theta) \ge \kappa p_N \Delta u^*$. Conversely, evaluating at the nominal witness $(z_A^0, z_B^0) \in \mathcal{Q}_0(\theta^0)$ gives $D_0(p^{(N)}; \theta^0) \le \kappa p_N (u_{A, N}^0 - u_{B, N}^0) = \kappa p_N \Delta u^*$, establishing equality. Since the bound does not depend on the diameter of $\Theta$ within the stable domain $(0, 1)^M \times \mathbb{R}_{>0}^M$, $\varepsilon_{\max} = +\infty$ holds under the stated assumptions.
3. *Modal Degeneracy Emptiness*: When $M = 2$ and $\alpha_1 = \alpha_2 = \alpha$, the two modes collapse into a single effective state $\tilde{s}_n := s_{1, n} + s_{2, n}$ satisfying $\tilde{s}_{n+1} = \alpha \tilde{s}_n + g(E_1 + E_2)(u_{n+1} - u_n)$ and $y_n = g E_\infty u_n + \tilde{s}_n$. If $u_{A, 0} = u_{B, 0}$ and $\Delta y_0 = 0$, then $\Delta \tilde{s}_0 = 0$. By induction on $n$: assuming $\Delta u_n = 0$ and $\Delta \tilde{s}_n = 0$, the condition $\Delta y_{n+1} = g(E_\infty + E_1 + E_2)\Delta u_{n+1} = 0$ forces $\Delta u_{n+1} = 0$ and $\Delta \tilde{s}_{n+1} = 0$. Thus $u_{A, N} = u_{B, N}$, contradicting $u_{A, N} - u_{B, N} \ge \Delta u^* > 0$. Hence $\mathcal{Q}_0(\theta) = \emptyset$ and $D_0(p^{(N)}; \theta) = +\infty$. $\blacksquare$

---

## 7. Formal Proofs of Baseline Envelopes (Theorem 5 & Theorem 6)

*Context*: Theorems 5 and 6 establish valid sufficient safety conditions via uniform triangle-inequality envelopes. They serve as conservative theoretical baselines; numerical audits (A-S4A and A-S4B) demonstrate that in multi-scale viscoelastic systems—specifically under a 12-mode discrete power-law spectrum (a discrete approximation to a continuous relaxation spectrum) and Hertzian contact—these uniform envelopes can become overly conservative compared to the shared-parameter and model-free $2p^*$ bounds in Theorems 4 and A.

### 7.1 Theorem 5 (Uniform Parameter-Error Envelope Baseline)
**Theorem 5.** Let $\theta_0 = (\alpha_k^0, E_k^0) \in \Theta$ be nominal parameters with $\Delta \alpha_k := \max(\alpha_k^0 - \underline{\alpha}_k, \overline{\alpha}_k - \alpha_k^0)$ and $\Delta E_k := \max(E_k^0 - \underline{E}_k, \overline{E}_k - E_k^0)$. Define:
$$\overline{E}_{\text{param}} := g L \Delta t \sum_{k=1}^{M} \left(\frac{\Delta E_k}{1 - \overline{\alpha}_k} + \frac{E_k^0 \Delta \alpha_k}{(1 - \overline{\alpha}_k)(1 - \alpha_k^0)}\right).$$
If $D_{\text{all}}(p; \theta_0) > 2\delta + 2 \overline{E}_{\text{param}}$, then $\inf_{\theta \in \Theta} D_{\text{all}}(p; \theta) > 2\delta$.

**Proof.**
For any $\theta \in \Theta$ and $z \in \mathcal{Z}$, the modulation term $\kappa u_n p_n$ and equilibrium term $g E_\infty u_n$ are independent of $(\alpha_k, E_k)$. Using the infinite-history expansion $s_{k, n}(\theta) = g E_k \sum_{j=0}^{\infty} \alpha_k^j \Delta u_{n-j}$ with $|\Delta u_{n-j}| \le L \Delta t$ and noting that $\alpha_k^j - (\alpha_k^0)^j$ has constant sign for all $j \ge 0$:
$$\big|s_{k, n}(\theta) - s_{k, n}(\theta_0)\big| \le g L \Delta t \sum_{j=0}^{\infty} \Big(|E_k - E_k^0| \alpha_k^j + E_k^0 |\alpha_k^j - (\alpha_k^0)^j|\Big) = g L \Delta t \left(\frac{|E_k - E_k^0|}{1 - \alpha_k} + \frac{E_k^0 |\alpha_k - \alpha_k^0|}{(1 - \alpha_k)(1 - \alpha_k^0)}\right).$$
Bounding $\alpha_k \le \overline{\alpha}_k$ and summing over $k=1,\dots,M$ yields $\sup_{\theta \in \Theta} \sup_{z \in \mathcal{Z}} \|\mathcal{F}_{p, \theta}(z) - \mathcal{F}_{p, \theta_0}(z)\|_\infty \le \overline{E}_{\text{param}}$. For any $(z_A, z_B) \in \mathcal{S} \times \mathcal{D}$, the triangle inequality gives:
$$\|\mathcal{F}_{p, \theta}(z_A) - \mathcal{F}_{p, \theta}(z_B)\|_\infty \ge \|\mathcal{F}_{p, \theta_0}(z_A) - \mathcal{F}_{p, \theta_0}(z_B)\|_\infty - 2\overline{E}_{\text{param}} \ge D_{\text{all}}(p; \theta_0) - 2\overline{E}_{\text{param}} > 2\delta.$$
Taking the infimum over $(z_A, z_B) \in \mathcal{S} \times \mathcal{D}$ and $\theta \in \Theta$ completes the proof. $\blacksquare$

### 7.2 Theorem 6 (Uniform Model-Mismatch Envelope Baseline)
**Theorem 6.** Suppose the true physical operator $\mathcal{F}_{\text{true}, p}$ and nominal $M$-mode operator $\mathcal{F}_{\text{nom}, p}$ satisfy $\sup_{p \in \mathcal{P}_{\text{safe}}} \sup_{z \in \mathcal{Z}} \|\mathcal{F}_{\text{true}, p}(z) - \mathcal{F}_{\text{nom}, p}(z)\|_\infty \le E_{\text{model}} < \infty$. Then:
1. $D_{\text{all}}^{\text{nom}}(p) - 2 E_{\text{model}} \le D_{\text{all}}^{\text{true}}(p) \le D_{\text{all}}^{\text{nom}}(p) + 2 E_{\text{model}}$ for all $p \in \mathcal{P}_{\text{safe}}$.
2. Consequently, $D_{\text{all}}^{\text{nom}}(p) > 2\delta + 2 E_{\text{model}} \implies D_{\text{all}}^{\text{true}}(p) > 2\delta$.

**Proof.**
For any $(z_A, z_B) \in \mathcal{S} \times \mathcal{D}$ and $p \in \mathcal{P}_{\text{safe}}$, applying the triangle inequality twice yields:
$$\big|\|\mathcal{F}_{\text{true}, p}(z_A) - \mathcal{F}_{\text{true}, p}(z_B)\|_\infty - \|\mathcal{F}_{\text{nom}, p}(z_A) - \mathcal{F}_{\text{nom}, p}(z_B)\|_\infty\big| \le \|\mathcal{F}_{\text{true}, p}(z_A) - \mathcal{F}_{\text{nom}, p}(z_A)\|_\infty + \|\mathcal{F}_{\text{true}, p}(z_B) - \mathcal{F}_{\text{nom}, p}(z_B)\|_\infty \le 2 E_{\text{model}}.$$
Taking the infimum over $(z_A, z_B) \in \mathcal{S} \times \mathcal{D}$ establishes the two-sided inequality, from which the sufficient safety condition follows immediately. $\blacksquare$
