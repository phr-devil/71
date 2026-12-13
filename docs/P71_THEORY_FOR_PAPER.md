# P71_THEORY_FOR_PAPER.md：项目 71 完整理论交接文档

**文档版本**：`P71-v1.1-FINAL`（已通过 131 项 `fractions.Fraction` 零容差精确算术验真）  
**代码与实验仓库**：`https://github.com/phr-devil/71`  
**课题名称**：《动态黏弹性交互中的非马尔可夫信息盲区与最优主动激励认证》(*Non-Markovian Information Blind Spots and Certified Optimal Active Probing in Dynamic Viscoelastic Tactile Interaction*)

---

## 1. 核心科学故事线与贡献（供 Abstract / Introduction 使用）

### 1.1 四步递进逻辑闭环
本文针对柔性黏弹性触觉界面在动态抓握中“正常应力松弛蠕变”与“真实接触卸载/滑移前兆”难以区分的根本感知极限，构建了严格的四步理论闭环：

1. **立盲区（多模态同初值黏弹性盲区，T-S1R & 定理 2）**：在严格物理可达历史集 $\mathcal{C}_{\text{reach}}$ 约束下证明：即使初始真实载荷完全已知且相同（$u_A(0) = u_B(0)$）、观测零噪声（$\delta = 0$）、采样率趋于无穷大（$\Delta t \to 0$），只要黏弹性介质存在 $M \ge 2$ 个不同时间尺度的松弛模态，快慢模态的历史残余对冲仍会制造出**采样率免疫的精确动态盲区**。
2. **破直觉（线性加性激励 No-Go，定理 3）**：打破“通过叠加高频微振动或闭环主动激励即可辨识接触状态”的工程直觉，证明在纯线性黏弹性系统中，**任何已知加性主动激励（无论开环波形或适定因果闭环策略）都严格无法打破原始观测碰撞**。
3. **堵死传统路线（朴素参数/模型误差包络真空失效，定理 5 & 定理 6）**：给出两条**保守充分条件**，并在本文审计实例中量化其失效——朴素参数误差包络（$2\overline{E}_{\text{param}}$）在 $p_3=1/5$ 的 Tier 0 闭式临界点 $\varepsilon^* = 0.00264739\%$ 处失效（$p_3=1/3$ 为 $0.00857737\%$，$p_3=1/2$ 为 $0.01598728\%$）；朴素模型失配包络（$2\delta + 2E_{\text{model}}$）在 **12 模态离散幂律谱（连续松弛谱的离散近似）+ 赫兹接触**下覆盖度塌缩至 $0/26$。所陈述的是**该实例中的失效**，不是"任何传统方法普遍不可能"的断言。
4. **无模型破局（共享参数免疫性 + 状态依赖调制 $2p^*$ 精确紧界，正面定理 A & 升级版定理 4）**：本文验证的破局机制是引入**状态依赖的双线性观测算子调制**（如法向载荷调制切向探测刚度 $\kappa u_n p_n$）。在"安全/危险集由**不含材料参数**的末端物理门限定义 + 两世界**共享同一稳定参数** $\theta$ + 调制耦合 $\kappa$ 固定"的前提下，共享参数误差在差分中同源相消：定理 A 给出**与参数无关的下界** $D_0(p^{(N)};\theta) \ge \kappa p_N \Delta u^*$ 与鲁棒最优等式 $\inf_{\theta\in\Theta} D_0 = \kappa p_N \Delta u^*$，故在所述假设域内 $\varepsilon_{\max} = +\infty$。对任意 $\delta$-被动盲对（$\mathcal{Q}_\delta$），探测幅值跨越**无模型精确紧阈值 $2p^* = \frac{4\delta}{\kappa \Delta u_3}$**（最小能量阈值 $4\times$）即可实现完全独立于黏弹性模型失配 $E_{\text{model}}$ 的认证分离。全部严格陈述与证明见 `docs/PROOFS.md` §5–§6。

### 1.2 与现有文献的核心理论增量
* **相较于集合式主动故障诊断（如 Scott 等人的 Active Fault Diagnosis）**：传统主动故障诊断通常假设不同故障模式对应**不同的线性系统矩阵** $(A_i, B_i)$，加性输入 $p$ 通过 $(B_1 - B_2)p$ 产生分离；而本文面对的是**同一物理界面、不同隐状态与轨迹**的辨识问题，系统算子共享导致加性激励在差分中完全抵消（定理 3），必须转向**状态依赖的算子调制**（定理 4）。
* **相较于经典最优恢复理论（Optimal Recovery / Chebyshev 半径）**：经典理论多基于静态算子或独立盒约束；本文通过构建**跨模态共享同一历史轨迹的物理可达集 $\mathcal{C}_{\text{reach}}$**（T-S1R），排除了非物理的独立残余盒，在同初值条件下揭示了纯正的多尺度记忆盲区。
* **相较于区间观测器（Interval Observers）与鲁棒滤波**：传统区间观测器依赖逐时刻传播参数/模型误差包络（对应本文定理 5、6），其一致包络在多尺度连续谱黏弹性材料上会因包裹效应变得过于保守，**在本文审计的两个实例中**降至真空（A-S4A 的 $\varepsilon^*\approx0.0026\%$、A-S4B 的 $0/26$ 覆盖度）。本文的共享参数差分免疫性（正面定理 A）与双线性调制的无模型 $2p^*$ 紧界（升级版定理 4）**在这两个实例上**绕开了 $E_{\text{model}}$；这不是对区间观测器方法族的一般性否定。

---

## 2. 统一符号与物理量定义表（Notation Table）

### 2.1 核心符号表

| 符号 | 数学定义域 | 物理含义 | 单位约定（量纲） |
| :--- | :--- | :--- | :--- |
| $M$ | $\mathbb{Z}_{\ge 1}$ | 广义 Maxwell（Prony 级数）黏弹性松弛模态数 | 无量纲 |
| $g$ | $\mathbb{R}_{>0}$ | 传感前向增益系数 | 传感输出单位 / 力学单位 |
| $E_\infty, E_k$ | $\mathbb{R}_{>0}$ | 平衡模量与第 $k$ 模态松弛模量；瞬时模量 $E_0 := E_\infty + \sum_{k=1}^M E_k$ | 力 / 位移（或模量） |
| $\tau_k, \lambda_k$ | $0 < \tau_1 < \dots < \tau_M < \infty$ | 第 $k$ 模态松弛时间常数；松弛率 $\lambda_k := 1/\tau_k$ | $\text{s}$ / $\text{s}^{-1}$ |
| $\alpha_k$ | $(0, 1)$ | 离散单步衰减因子，$\alpha_k := e^{-\Delta t / \tau_k}$ | 无量纲 |
| $t_n, \Delta t, N$ | $n \in \{0,\dots,N\}$, $\Delta t = T/N$ | 离散采样时刻、采样间隔与观测窗口步数 | $\text{s}$ / 无量纲 |
| $N_h$ | $\mathbb{Z}_{\ge 1}$ | 显式有限历史窗口步数（$n \in \{-N_h, \dots, 0\}$） | 无量纲（显式设计参数） |
| $u(t), u_n$ | $[0, F_{\max}]$ | 潜在接触力学输入（法向载荷或等效接触应变/位移） | $\text{N}$（或 $\text{m}$） |
| $s_{k, n}, c_k$ | $\mathbb{R}$ | 第 $k$ 模态隐状态；初始历史残余 $c_k := s_{k, 0}$ | 传感输出单位 |
| $F_{\max}, L$ | $\mathbb{R}_{>0}$ | 最大合法接触载荷与载荷变化率上限（离散单步上限 $L\Delta t$） | $\text{N}$ / $\text{N}\cdot\text{s}^{-1}$ |
| $\mathcal{C}_{\text{reach}}, \mathcal{C}_{\text{in}}, \mathcal{C}_{\text{out}}$ | $\subset \mathbb{R}^M$ | 精确物理可达历史集、可达内集（证碰撞）与认证外集（证安全） | 传感输出单位 |
| $\delta$ | $\mathbb{R}_{\ge 0}$ | 确定性 $L_\infty$ 观测噪声半径（$\|e\|_\infty \le \delta$） | 传感输出单位 |
| $\kappa$ | $\mathbb{R}_{\ge 0}$ | 状态依赖双线性调制耦合系数（$\kappa u_n p_n$） | 传感输出 / (输入$\cdot$探测) |
| $p_n, p_{\max}$ | $\mathbb{R}, \mathbb{R}_{>0}$ | 主动探测激励序列与安全幅值上限（$\|p\|_\infty \le p_{\max}$） | 探测动作单位 |
| $\mu, F_t$ | $\mathbb{R}_{>0}, \mathbb{R}_{\ge 0}$ | 接触摩擦系数与末端标称切向载荷 | 无量纲 / $\text{N}$ |
| $m(u), m_{\text{safe}}, m_{\text{fail}}$ | $0 \le m_{\text{fail}} < m_{\text{safe}}$ | 末端摩擦安全裕度 $m(u) := \mu u_N - F_t$；安全集 $\mathcal{S}$ 与危险集 $\mathcal{D}$ 门限 | $\text{N}$ |
| $\Delta u_3$（或 $\Delta u_{\text{gap}}$） | $\mathbb{R}_{>0}$ | 末端真实载荷差 $u_{A,N} - u_{B,N}$（或安全—危险集最小载荷间隙） | $\text{N}$ |
| $D(p), D(p;\theta)$ | $\mathbb{R}_{\ge 0} \cup \{+\infty\}$ | 探测 $p$ 下的最小安全—危险观测分离距离 $\inf_{\mathcal{S}\times\mathcal{D}} \|\mathcal{F}_p(z_A)-\mathcal{F}_p(z_B)\|_\infty$ | 传感输出单位 |
| $B_{\min}$ | $\mathbb{R}_{\ge 0} \cup \{+\infty\}$ | 最小探测资源（能量）阈值 $\inf_{p \in \mathcal{P}_{\text{safe}}} \{ \|p\|_2^2 : D(p) > 2\delta \}$ | 探测单位$^2$ |
| $p^*, 2p^*$ | $\mathbb{R}_{>0}$ | 零噪声碰撞对阈值 $p^* := \frac{2\delta}{\kappa \Delta u_3}$；任意 $\delta$-盲对无模型紧阈值 $2p^* := \frac{4\delta}{\kappa \Delta u_3}$ | 探测动作单位 |

### 2.2 术语校准说明
1. **位移 $u$ 与法向力 $F_z$**：在松弛模量表述下，$y = F_z(t)$ 时 $u(t)$ 为压入位移/应变；在蠕变柔量表述下，$u(t)$ 为法向载荷。正文统一称 $u(t)$ 为**潜在接触力学输入**，$y(t)$ 为**黏弹性传感观测**。
2. **$N_h$ 的角色定位**：$N_h$ 不是物理常数，而是构建有限维线性规划（LP）时的**显式历史截断设计参数**。$N_h=2$ 用于展示极小手算见证，而在已验证窗长 $N_h \in \{4,8,16\}$ 上均揭示真实物理可达集的饱和极限。
3. **“非马尔可夫”的严谨措辞**：有限模态 Prony 级数在增广状态空间 $(u, s_1, \dots, s_M)$ 中可精确马尔可夫化（Markovizable）。正文应表述为**“输入—输出层面具有历史依赖的非马尔可夫记忆内核”**或**“历史依赖的部分可观测性”**，而非“不可马尔可夫化系统”。

### 2.3 三个分离距离与严格不等式语义（与 `docs/PROOFS.md` §1.2 严格一致）

论文中**不得混用**以下三个集合与三类距离（定义见 `docs/PROOFS.md` §1.2）：

| 记号 | 定义 | 用途 | 对应阈值 |
| :--- | :--- | :--- | :--- |
| $\mathcal{Q}_0$ / $D_0(p)$ | 安全—危险对中**零残差精确碰撞**（$\mathcal{F}_0(z_A)=\mathcal{F}_0(z_B)$）及其最小分离距离 | $\exists$ 语义：碰撞确实发生时所需探测 | $p_N > p^* = 2\delta/(\kappa\Delta u^*)$ |
| $\mathcal{Q}_\delta$ / $D_\delta(p)$ | 安全—危险对中**被动读数差 $\le 2\delta$** 的全体（含 $\mathcal{Q}_0$）及其最小分离距离 | $\forall$ 语义：对**任意** $\delta$-盲对保证认证 | $p_N > 2p^* = 4\delta/(\kappa\Delta u^*)$ |
| $\mathcal{S}\times\mathcal{D}$ / $D_{\text{all}}(p)$ | 全部安全—危险对 | 无约束上界（含 $M_0$ 项），仅作对照 | $p_N > (2\delta+M_0)/(\kappa\Delta u^*)$ |

三条硬性写法：
1. **集合包含给出距离反向排序**：$D_{\text{all}}(p) \le D_\delta(p) \le D_0(p)$；因此 $2p^*$ 不是 $p^*$ 的"保守取整"，而是**不同集合语义下的精确紧阈值**。
2. **$B_{\min}$ 一律写作 infimum**：$B_{\min}^{(0)} := \inf\{\|p\|_2^2 : D_0(p)>2\delta\}$，$B_{\min}^{(\delta)} := \inf\{\|p\|_2^2 : D_\delta(p)>2\delta\}$；$p_N = p^*$ 或 $p_N = 2p^*$ 只**落在判带边界**（$D=2\delta$），**不构成严格分离**，故写作 $B_{\min}=(p^*)^2$ 时必须注明是 infimum 且 $p_{\max}>p^*$。
3. **严格不等式不可写成 $\ge$**：认证分离的条件是 $D_0(p)>2\delta$（严格），对应 $p_N>p^*$；写作 $p_N \ge p^*$ 会把边界点误判为已认证。

---

## 3. 核心定理汇总（Publication-Ready 格式）

### 3.1 T-S1R：物理可达历史集与内外集嵌套定理
* **数学陈述**：设历史轨迹 $u_{\text{hist}} \in \mathrm{AC}_{\text{loc}}((-\infty, 0]; \mathbb{R})$ 满足 $0 \le u_{\text{hist}}(s) \le F_{\max}$、$|\dot{u}_{\text{hist}}(s)| \le L$（a.e.）且 $u_{\text{hist}}(0) = u_0 \in [0, F_{\max}]$。
  1. **单模态（$M=1$）精确可达区间**：
     $$\mathcal{C}_{\text{reach}}(u_0, F_{\max}, L) = \left[-g E_1 L \tau_1 \left(1 - e^{-(F_{\max}-u_0)/(L\tau_1)}\right),\;\; g E_1 L \tau_1 \left(1 - e^{-u_0/(L\tau_1)}\right)\right].$$
  2. **多模态（$M \ge 2$）共享历史内外嵌套**：取有限历史窗口 $[-T_h, 0]$（$T_h = N_h \Delta t$），令共享历史变量 $u_{-N_h:0}$ 满足幅值与速率约束。固定远端历史为常数（$r_k^{\text{tail}} = 0$）得**可达内集** $\mathcal{C}_{\text{in}}(u_0)$；对远端尾部施加线性包络 $\max(g E_k(u_{-N_h}-F_{\max}), -g E_k L\tau_k) \le r_k^{\text{tail}} \le \min(g E_k u_{-N_h}, g E_k L\tau_k)$ 得**认证外集** $\mathcal{C}_{\text{out}}(u_0)$。则严格成立：
     $$\mathcal{C}_{\text{in}}(u_0) \subseteq \mathcal{C}_{\text{reach}}(u_0, F_{\max}, L) \subseteq \mathcal{C}_{\text{out}}(u_0), \qquad d_H(\mathcal{C}_{\text{in}}, \mathcal{C}_{\text{out}}) = O(e^{-T_h/\tau_M}).$$
* **Proof Sketch**：单模态由分部积分得负核函数 $-\frac{g E_1}{\tau_1}e^{s/\tau_1} < 0$，极值由逐点极大/极小合法轨迹（恒速卸载/加载）唯一达到；多模态通过积分拆分保留共享历史变量 $u_{-N_h:0}$ 的跨模态耦合，确保内集用于证碰撞（零假阳性）、外集用于证安全（零假安全）。

### 3.2 定理 2（T-S2）：双模态同初始载荷零噪声精确动态盲区定理
* **数学陈述**：设 $M = 2$，$g, E_\infty, E_1, E_2 > 0$，$0 < \tau_1 < \tau_2 < \infty$（$\lambda_k := 1/\tau_k$），特征多项式 $P(p) := E_0 p^2 + ((E_\infty+E_1)\lambda_2 + (E_\infty+E_2)\lambda_1)p + E_\infty \lambda_1\lambda_2$。则 $P(p)=0$ 存在两个严格交错的负实根 $-r_1, -r_2$（$0 < r_2 < \lambda_2 < r_1 < \lambda_1$）。若两合法世界具有**相同初始载荷** $u_A(0) = u_B(0) = u_0 \in (0, F_{\max})$，且物理可达历史残余满足 $\Delta c_1 = -\Delta c_2 = \gamma \neq 0$，则在零噪声（$\delta = 0$）与连续时间全观测（$\Delta t \to 0$）下，全时段精确碰撞 $\mathcal{F}(u_A, c_A)(t) \equiv \mathcal{F}(u_B, c_B)(t)$（$\forall t \in [0, T]$）的充要条件是：
  $$\Delta u(t) = u_B(t) - u_A(t) = \frac{\gamma(\lambda_1 - \lambda_2)}{g E_0 (r_1 - r_2)} \left(e^{-r_2 t} - e^{-r_1 t}\right) \neq 0.$$
  对净卸载量任务 $q_{\text{unload}}(u) = u(0) - u(T)$，对任意采样间隔 $\Delta t > 0$ 与 $\delta \ge 0$，存在采样率免疫的严格正 Minimax 风险下界：
  $$R_{\text{abs}}^*(\delta) \ge R_{\text{abs}}^*(0) \ge \frac{|\gamma|(\lambda_1 - \lambda_2)}{2 g E_0 (r_1 - r_2)} \left(e^{-r_2 T} - e^{-r_1 T}\right) > 0.$$
* **Proof Sketch**：检验 $P(0)>0, P(-\lambda_2)<0, P(-\lambda_1)>0$ 得实根交错；对差值系统 $\Delta y \equiv 0$ 取拉普拉斯变换解出 $\Delta U(p) = \frac{\gamma(\lambda_1-\lambda_2)}{g E_0(p+r_1)(p+r_2)}$ 并逆变换；由 $e^{s/\tau_1}, e^{s/\tau_2}$ 线性无关性保证非零 $\gamma$ 物理可达。

### 3.3 定理 3（T-S3A）：线性黏弹性系统加性主动激励 No-Go 定理
* **数学陈述**：在线性系统 $\mathcal{F}(u, c) = \mathcal{H}u + \mathcal{C}c$ 与 $\|e\|_\infty \le \delta$ 下，设 $((u_A, c_A), (u_B, c_B)) \in \mathcal{P}_\delta$ 为被动碰撞对。施加已知加性探测激励 $p$（允许任意开环波形，或满足闭环方程唯一可解的适定因果闭环策略 $p = \pi(y)$）。只要叠加后两世界仍物理可行（$u_A + p^*, u_B + p^* \in \mathcal{U}$），则开环下无噪观测差严格不变（$\Delta y_p \equiv \Delta y_0$），闭环下存在合法噪声对 $(e_A, e_B)$（$\|e_A\|_\infty, \|e_B\|_\infty \le \delta$）使两世界产生完全相同的闭环观测 $y_A \equiv y_B \equiv y_{\text{cl}}$ 与探测序列 $p_A \equiv p_B \equiv p^*$。因此，任何加性主动激励均无法降低原 Minimax 风险下界。
* **Proof Sketch**：开环由线性算子可加性直接消去 $\mathcal{H}p$；闭环构造中点被动观测 $y_{\text{mid}} = \frac{1}{2}(\mathcal{F}(z_A)+\mathcal{F}(z_B))$ 与合法噪声 $e_A = y_{\text{mid}} - \mathcal{F}(z_A), e_B = y_{\text{mid}} - \mathcal{F}(z_B)$，代入闭环方程即得两世界观测与策略输出逐时刻重合。

### 3.4 升级版定理 4（T-S3B + A-S4B 反哺）：状态依赖调制破局与无模型 $2p^*$ 精确紧界定理
* **数学陈述**：考虑双线性状态依赖调制 $\big(\mathcal{F}_p(u,c)\big)_n := \big(\mathcal{F}_0(u,c)\big)_n + \kappa u_n p_n$（$\kappa > 0$），安全探测集 $\mathcal{P}_{\text{safe}} := \{p : \|p\|_\infty \le p_{\max}\}$。设 $(z_A, z_B) \in \mathcal{S} \times \mathcal{D}$ 具有末端载荷差 $\Delta u_N := u_{A,N} - u_{B,N} > 0$，施加末端脉冲探测 $p = (0, \dots, 0, p_N) \in \mathcal{P}_{\text{safe}}$（$p_N > 0$）：
  1. **零噪声碰撞流形语义（$\exists$ / $\Delta y_{0, N} = 0$）**：若两世界被动观测完全重合，则严格分离（$|\Delta y_{p,N}| > 2\delta$）的精确阈值为：
     $$p^* := \frac{2\delta}{\kappa \Delta u_N}, \qquad B_{\min}^{\text{cert}} = (p^*)^2 = \left(\frac{2\delta}{\kappa \Delta u_N}\right)^2.$$
  2. **完整 $\delta$-盲流形语义（$\forall$ / $|\Delta y_{0, N}| \le 2\delta$，无模型精确紧界）**：对**任意**被动不可区分对，保证严格分离（$|\Delta y_{p,N}| > 2\delta$）的**无模型精确紧阈值**为：
     $$2p^* := \frac{4\delta}{\kappa \Delta u_N}, \qquad B_{\min}^{\text{blind}} = (2p^*)^2 = 4 B_{\min}^{\text{cert}} = \left(\frac{4\delta}{\kappa \Delta u_N}\right)^2.$$
     该界**完全独立于黏弹性本构模型与模型失配 $E_{\text{model}}$**。
  3. **不可行相变条件**（在碰撞集非空前提下）：当 $\kappa = 0$，或 $p_{\max} \le p^*$（对 $\delta$-盲流形为 $p_{\max} \le 2p^*$）时，安全探测集内不存在可认证工作点（$B_{\min} = +\infty$）；其中 $p_{\max} \le 2p^*$ 只表示**无法保证最坏情形分离**，不表示每一对都无法分离。
* **Proof Sketch**：由反三角不等式 $|\Delta y_{p,N}| = |\Delta y_{0,N} + \kappa \Delta u_N p_N| \ge \kappa \Delta u_N p_N - |\Delta y_{0,N}|$。当 $|\Delta y_{0,N}| \le 2\delta$ 时，$p_N > 2p^*$ 必有 $|\Delta y_{p,N}| > 2\delta$；当 $\Delta y_{0,N} = -2\delta$ 时取等号，证紧且与 $\mathcal{F}_0$ 无关。

### 3.5 正面定理 A（A-S4A 反哺）：共享材料参数不确定性免疫定理
* **数学陈述**：设未知真实材料参数 $\theta = (\alpha_1,\dots,\alpha_M, E_1,\dots,E_M) \in \Theta$（$\Theta$ 为稳定域 $(0,1)^M\times\mathbb{R}_{>0}^M$ 内的紧集）在双世界与全时段**全局共享**（$\theta_A = \theta_B = \theta$），且调制耦合 $\kappa>0$ **固定**。若安全集 $\mathcal{S}$ 与危险集 $\mathcal{D}$ 由**不含 $\theta$ 的末端物理门限**定义（$u_{A,N} \ge u_{\text{safe}}, \; u_{B,N} \le u_{\text{fail}}$，$\Delta u^* := u_{\text{safe}}-u_{\text{fail}}>0$），则在末端脉冲探测 $p = (0,\dots,0,p_N)$（$p_N>0$）下：
  1. **参数无关下界**：$D_0(p^{(N)};\theta) \ge \kappa p_N \Delta u^*$，对**所有** $\theta \in \Theta$ 成立；
  2. **鲁棒最优等式**：若 $\Theta$ 中存在名义 $\theta^0$ 及碰撞见证 $(z_A^0,z_B^0)\in\mathcal{Q}_0(\theta^0)$ 使 $u_{A,N}^0-u_{B,N}^0=\Delta u^*$，则 $\inf_{\theta\in\Theta} D_0(p^{(N)};\theta) = \kappa p_N \Delta u^*$；
  3. **模态退化空集性**（$M=2$、同初值）：$\alpha_1=\alpha_2$ 时 $\mathcal{Q}_0(\theta)=\emptyset$，故 $D_0(p^{(N)};\theta)=+\infty$。

  因而在"共享参数 + 参数无关门限 + 固定 $\kappa$"的前提下，认证所需的 $p_N>p^*$ 与 $\Theta$ 的直径无关，即可容忍参数不确定性半径写作 $\varepsilon_{\max}=+\infty$。**这不是"任意参数误差下逐点相等"的断言**：逐点等式仅在上式第 2 条的名义见证处成立。
* **Proof Sketch**：末端调制差仅含 $\kappa p_N(u_{A,N} - u_{B,N})$，不显含 $\theta$，故对所有 $\theta$ 同界；当 $\alpha_1 \to \alpha_2$ 时多模态退化为单模态，同初值零噪声盲区消失，危险世界可行集变空。完整证明见 `docs/PROOFS.md` §6。

### 3.6 反面对照基准（定理 5 & 定理 6）：朴素误差包络的真空失效
* **定理 5（朴素参数误差包络）**：$D_0(p) > 2\delta + 2\overline{E}_{\text{param}}$（其中 $\overline{E}_{\text{param}} := g L \Delta t \sum_{k=1}^M \left(\frac{\Delta E_k}{1-\overline{\alpha}_k} + \frac{E_k^0 \Delta \alpha_k}{(1-\overline{\alpha}_k)(1-\alpha_k^0)}\right)$）虽保证零虚假安全，但在 A-S4A 实测中于标定误差 $\varepsilon^*$ 达到 **0.00264739%（$p_3=1/5$）/ 0.00857737%（$p_3=1/3$）/ 0.01598728%（$p_3=1/2$）** 时即告失效。$\varepsilon^*$ **必须与 $p_3$ 绑定引用**，不可写成单一的"$\approx0.0026\%$"。**证明口径**：定理 5 的包络证明基于 $D_{\text{all}}$（无约束全集）；A-S4A 的 Tier 0 却采用 $D_0 \ge D_{\text{all}}$ 这一**更宽松**的数值对照基准，即便如此仍在 $\varepsilon^*\approx0.0026\%$ 处失效——这把负结果**进一步强化**，而非削弱。
* **定理 6（朴素模型失配包络）**：$D_{\text{nom}}(p) > 2\delta + 2E_{\text{model}}$ 虽保证零虚假安全，但在 A-S4B（**12 模态离散幂律谱** + 赫兹接触）审计中，即使关闭非线性，纯线性谱失配（断言 `B3`）仍为 $2.061659$（在所报告精度下与含非线性时一致）；碰撞流形差分失配 $E_{\text{diff}} = 4.6075$ 仅抵消 $2.0\%$，导致覆盖度塌缩至 $0/26$。

---

## 4. 精确手算解析见证

### 4.1 $M=2$ 同初值精确有理数见证（$N_h=2$ 极小手算 vs 已验证窗长 $N_h \in \{4,8,16\}$ 饱和极限）
**基准参数（ZOH 离散模型）**：$g=1, E_\infty=1, E_1=1, E_2=1, \alpha_1 = \frac{1}{2}, \alpha_2 = \frac{3}{4}, F_{\max}=20, L\Delta t=8, u_0=10, \delta=0$。状态方程：$s_{k, n+1} = \alpha_k s_{k, n} + (u_{n+1}-u_n)$，$y_n = u_n + s_{1,n} + s_{2,n}$。

| 阶段 / 步数 $n$ | $u_{A, n}$ | $u_{B, n}$ | $s_{B, 1, n}$ | $s_{B, 2, n}$ | $y_{A, n}$ | $y_{B, n}$ | $\|y_{A, n} - y_{B, n}\|$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 历史 $n = -2$ | $10$ | $7$ | $0$ | $0$ | — | — | — |
| 历史 $n = -1$ | $10$ | $15$ | $8$ | $8$ | — | — | — |
| 观测 $n = 0$ | $10$ | $10$ | $-1$ | $1$ | $10$ | $10$ | $0$ |
| 观测 $n = 1$ | $10$ | $\frac{119}{12}$ | $-\frac{7}{12}$ | $\frac{2}{3}$ | $10$ | $10$ | $0$ |
| 观测 $n = 2$ | $10$ | $\frac{79}{8}$ | $-\frac{1}{3}$ | $\frac{11}{24}$ | $10$ | $10$ | $0$ |
| 观测 $n = 3$ | $10$ | $\frac{2839}{288}$ | $-\frac{53}{288}$ | $\frac{47}{144}$ | $10$ | $10$ | $0$ |

* **$N_h = 2$ 语义**：上表为 $N_h = 2$ 窗口内的 LP 精确最优见证——末端载荷差（直径）$\Delta u_3 = \frac{41}{288}$，净卸载 Minimax 绝对风险 $R_{\text{abs}}^*(0) = \frac{41}{576}$。
* **已验证窗长饱和语义**：在已验证窗长 $N_h \in \{4,8,16\}$ 上，内集精确 LP 最优直径饱和于 $\frac{533}{1440}$，对应 Minimax 绝对风险饱和于 $\frac{533}{2880}$；认证外集间隙严格按快模态收敛：$\text{OPT}_{\text{out}} - \text{OPT}_{\text{in}} = \frac{287}{432} \cdot 2^{-N_h}$。

### 4.2 $2p^*$ 紧性的精确有理数对抗见证
取 $\Delta u_3 = u_{A,3} - u_{B,3} = \frac{41}{288}$，$\kappa = 1$，$\delta = \frac{1}{100}$（$2\delta = \frac{1}{50}$），则 $p^* = \frac{144}{1025}$，$2p^* = \frac{288}{1025}$。
取合法 $\delta$-被动盲对，使其末端被动观测差为对抗性边界 $\Delta y_{0,3} := y_{B,3}^{(0)} - y_{A,3}^{(0)} = +2\delta = \frac{1}{50}$（即 $y_{A,3}^{(0)} - y_{B,3}^{(0)} = -2\delta$）。施加末端调制 $p_3 > 0$ 后，主动观测差为 $d(p_3) := |{-2\delta} + \kappa \Delta u_3 p_3|$：
* $p_3 = p^* = \frac{144}{1025}$ 时：$d(p^*) = \left|-\frac{1}{50} + \frac{1}{50}\right| = 0 \le 2\delta$（完全碰撞，分离失败）；
* $p_3 = 2p^* = \frac{288}{1025}$ 时：$d(2p^*) = \left|-\frac{1}{50} + \frac{2}{50}\right| = \frac{1}{50} = 2\delta$（严格达到临界分离边界，任意 $p_3 > 2p^*$ 必然严格分离）。

---

## 5. 论文写作红线与严禁越界声明（Forbidden Overclaims）

1. **严禁无标注声称“$p^*$ 即可认证分离”**：必须明确区分流形语义——$p^* = \frac{2\delta}{\kappa \Delta u_3}$ 仅适用于**零噪声碰撞流形**（$\exists$ / $\Delta y_0 = 0$）；对**任意 $\delta$-被动盲对**（$\forall$ / $|\Delta y_0| \le 2\delta$），保证认证分离的无模型紧阈值是 **$2p^*$**（最小能量代价为 $4\times$）。
2. **严禁将集合直径 $533/1440$ 误作判决间距 $\Delta u^*$**：$533/1440$ 是无约束全可行集上净卸载量的最大直径（对应 $R_{\text{abs}}^*(0) = 533/2880$），**绝不能**直接作为安全—危险判决间距 $\Delta u^*$ 代入定理 4 计算 $p^*$；代入定理 4 的必须是具体任务定义的末端载荷差 $\Delta u_3$（或 $\Delta u_{\text{gap}}$）。
3. **必须显式声明浅卸载盲区限制**：无模型 $2p^*$ 保证严格依赖逐对末端卸载幅度 $\Delta u_3$；当真实卸载幅度过浅（$\Delta u_3 \le \frac{4\delta}{\kappa p_{\max}}$）时，安全探测集 $\mathcal{P}_{\text{safe}}$ 内不存在可打破盲区的无模型探测动作。
4. **严禁过度解读 A-S5 离线公开数据（GelSight）**：离线公开数据集仅包含被动交互轨迹（$p \equiv 0$），**无法验证反事实主动调制（$p \neq 0$）的破局效果**；此外，基于视触觉图像的接触面积读出存在**切向载荷变形与黏弹性弛豫历史的混杂效应（confounding effects）**，在论文中必须作为局限性与实证边界如实披露。

---

## 6. 正文与附录（Appendix）结构建议及仓库交叉指引

代码与验真资产仓库：`https://github.com/phr-devil/71`

| 论文模块 | 建议放置于 **正文（Main Text）** | 建议放置于 **附录（Supplementary / Appendix）** | GitHub 仓库交叉指引（`phr-devil/71`） |
| :--- | :--- | :--- | :--- |
| **物理建模与可达历史集 (T-S1R)** | 状态空间方程、$\mathcal{C}_{\text{in}} \subseteq \mathcal{C}_{\text{reach}} \subseteq \mathcal{C}_{\text{out}}$ 几何示意、外集按 $\alpha_1^{N_h}$ 指数收敛曲线。 | $M=1$ 极值轨迹分部积分证明、多模态共享历史 LP 矩阵块构造规范。 | `A-S1R` / `A-S2` 共享历史 LP 求解器与外集间隙收敛脚本（`study.py`, `verify.py`） |
| **多模态同初值盲区 (T-S2)** | 定理 2 陈述、快慢模态残余对冲机制图、$M=2, N_h=2$ 手算见证表（$41/576$）与已验证窗长 $N_h \in \{4,8,16\}$ 饱和曲线（$533/2880$）。 | 特征根交错性证明、拉普拉斯变换逆变换推导、连续时间与 ZOH/FOH 离散化对比。 | `A-S2` 精确有理单纯形验真脚本与 $N_h$ 扫描数据表 |
| **加性激励 No-Go (T-S3A)** | 定理 3 陈述与直观证明思路（强调与集合式主动故障诊断的本质区别）。 | 因果闭环策略适定性假设与逐时刻归纳唯一构造的完整证明。 | `A-S3A` 线性加性探测零增益回归验证模块 |
| **调制破局与共享参数免疫性 (T-S3B & A-S4A)** | 升级版定理 4（并列 $p^*$ 与 $2p^*$ 双语义）、正面定理 A（$\varepsilon_{\max}=+\infty$）以及 $2p^*$ 紧性对抗见证。 | 完整双层优化/LP 求解契约、模态退化邻域 $\alpha_1 \approx \alpha_2$ 空集性证明、McCormick B&B 算法伪代码。 | `A-S3B` 相变图脚本与 `A-S4A` 共享参数 B&B 零容差验真脚本 |
| **反面对照与独立审计 (A-S4B & A-S5)** | 定理 5（$p_3=1/5$ 时 $\varepsilon^*=0.00264739\%$）与定理 6（12 模态离散幂律谱 $0/26$ 覆盖度）的失效对比图；A-S5 GelSight 被动盲区与混杂效应分析。 | 定理 5/6 三角不等式推导、12 模态离散幂律谱 + 赫兹接触审计完整参数表、131 项 `Fraction` 零容差验真清单。 | `A-S4B` 非 Prony 连续谱审计脚本与 `A-S5` GelSight 离线数据分析目录；`docs/PROOFS.md` §7 |
