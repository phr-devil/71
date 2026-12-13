# PAPER_WRITING_INDEX.md — 项目 71 论文撰写总控入口（AI 直读版）

> **本文件用途**：论文撰写协作者（人类或 AI）的**唯一入口**。按本文件的阅读顺序与红线，即可在不重跑任何计算、不臆造任何数字的前提下，直接起草一篇零幻觉的高质量论文。
> **状态**：`P71-v1.1-FINAL`（131 项 `fractions.Fraction` 零容差精确断言全绿）。
> **完整性**：`SHA256SUMS.txt` 为唯一清单，`sha256sum -c SHA256SUMS.txt` 应全部 OK。
> **仓库**：`https://github.com/phr-devil/71`
> **配套机器可读资产**：`docs/PROOFS.md`（正式证明）、`CLAIMS_REGISTER.json`（主张—证据等级）、`PAPER_NUMBERS.json`（数字—源字段）。

---

## §1 AI 推荐阅读顺序（Reading Order）

> 严格按顺序读，每一步只解决一类问题；不要跳读后凭印象写数字。

| 步 | 读什么 | 你获得什么 | 何时回查 |
|---|---|---|---|
| **第 1 步（本文件）** | `PAPER_WRITING_INDEX.md` | 全局地图、图表↔数据映射、写作红线、精确数字速查 | 任何跨文档引用前 |
| **第 2 步（理论）** | `docs/P71_THEORY_FOR_PAPER.md` + `docs/PROOFS.md` | 定理陈述与证明思路、统一符号表、三个分离距离语义、$2p^*$ 精确手算见证；**PROOFS 为正式证明的唯一权威** | 写 Method / Theory / Appendix |
| **第 3 步（实验）** | `docs/P71_EXPERIMENTS_FOR_PAPER.md` | 5 张可直接入 LaTeX 的精确数据表、4 张 SVG 图注要点、局限与负结果清单、一键复现 | 写 Results / Experiments / Limitations |
| **第 4 步（按需深查）** | `HANDOFF.md`（§2.4–2.5 锁定决策）、`docs/` 阶段审计报告、`runs/02`–`06` 原始 `CSV/JSON`、`CLAIMS_REGISTER.json`、`PAPER_NUMBERS.json` | 逐条断言的证据、原始字段、精确定义、证据等级 | 审稿人质询任一数字时 |

**规则**：第 2、3 步是**主蓝本**；第 4 步是**证据源**。任何进入论文的数字，若主蓝本与原始 `JSON/CSV` 有出入，以 `runs/` 原始文件为准。

---

## §2 全论文图表—数据资产映射表（Figure & Table Grounding Map）

### 2.0 Fig. 0 — 总体物理机制与研究问题（概念图，**须绘制**）

仓库内没有 Fig. 0 的矢量文件；以下为可直接交给绘图员的**文字蓝本**（内容全部来自理论蓝本，不含新数据）：

1. **左侧（物理场景）**：柔性黏弹性触觉界面 + 刚性压头；标注法向载荷 $F_z$、切向载荷 $F_t$、压入位移 $u$，以及摩擦锥判据 $\mu|F_z|-\|F_{xy}\|\le0$（即 `slip_label`）。
2. **中部（建模）**：$M$ 个 Maxwell 模态并联（弹簧 $gE_k$ 与阻尼 $\tau_k$），加平衡支路 $gE_\infty$；旁注状态方程 $s_{k,n+1}=\alpha_k s_{k,n}+gE_k(u_{n+1}-u_n)$ 与读出 $y_n=gE_\infty u_n+\sum_k s_{k,n}$。
3. **右上（盲区）**：两条不同历史 $c_A\neq c_B$ 但**同一当前载荷** $u_0$ 的轨迹，在 $t\in[0,T]$ 上 $y_A(t)\equiv y_B(t)$；箭头指向"$\Delta u(t)\neq0$ 而 $\Delta y\equiv0$"。
4. **右下（破局）**：把**加性**探测 $p$ 打叉（定理 3 No-Go），把**状态依赖调制** $\kappa u_n p_n$ 打勾；标注 $p^*=2\delta/(\kappa\Delta u^*)$（$\exists$ 语义）与 $2p^*=4\delta/(\kappa\Delta u^*)$（$\forall$ 语义，4× 能量）。
5. **底部条带（证据链）**：T-S2 → T-S3A → T-S3B/A-S4A → A-S4B/A-S5 四段，各标一个代表数字（$41/576$、$533/2880$、$\varepsilon_{\max}=+\infty$、$0/26$ 与 $0/309$）。

> 绘图纪律：图中**不得**出现"已验证主动破局"字样；A-S5 只能标"被动审计"，审计 3 只能标"设计预测"。

### 2.1 主图（Figures）

| 图 | 角色（建议） | 矢量图路径（`.svg`） | 支撑数据（重绘/核对读这里） | 图注必写要点 |
|---|---|---|---|---|
| **Fig. 1** | T-S2 内外集收敛与快模态精确率 | **未生成，须据数据重绘** | `runs/02_t_s2_multimode/gap_curve.csv` | 纵轴 log；画 gap、$\alpha_1^{N_h}$、$\alpha_2^{N_h}$ 三线；标注已验证窗长 $N_h\in\{4,8,16\}$ 的 $287/432$ 渐近常数；**不得**声称该图已存在 |
| **Fig. 2** | A-S3B 相变图谱（"破局是相变而非渐变"） | `runs/03_t_s3b_phase_map/phase_map.svg` | `phase_boundary.csv`, `phase_map.json`, `phase_map.csv` | 实心=可破局（32 格）、空心=不可行（8 格）；虚线边界 $\kappa p_{\max}\Delta u^*/2=\delta$，$\Delta u^*=41/288$；标注"$533/1440$ 直径误用会过度宣称" |
| **Fig. 3** | A-S4A：Tier 0 全线失效 vs 共享参数 B&B 全线通过 | `runs/04_a_s4a_param_robust/param_robust.svg` | `param_robust_audit.csv`, `bnb_nodes.csv`, `param_robust.json` | 行=$p_3$、列=$\varepsilon$；上格 Tier0 全 `T0 no`（0/28）、下格 B&B 全 `SEPARATED (1)`（21/21，节点恒 1）；第 4 行 $p_3=1/10$ 为真实碰撞对照（7/7） |
| **Fig. 4** | A-S4B 非同源 12 模态证伪卡（四检验） | `runs/05_a_s4b_nonprony_audit/falsification_card.svg` | `a_s4b_audit.json`, `model_mismatch.csv`, `probe_phase.csv` | 必保留图头：$M=12$ **离散**幂律谱 + 赫兹接触（$\eta=1/50$）、$\delta=1/100$、$\Delta u^*=41/288$、$N_h=8$、与名义卡**非同源**；四项全 PASS |
| **Fig. 5** | A-S5 GelSight 公开数据三审计 | `runs/06_a_s5_public_slip_audit/public_slip_audit.svg` | `audit1_summary.json`, `audit2_summary.json`, `audit3_design_prediction.json` | 必须写 "test shape = flat, tol = 1%"；$\rho=0.6$ 为主判据（0.4/0.8 为敏感性）；数据集中 $p=0$，审计 3 是**预测**；审计 2 的 76.24% 必须标注为 **353/463**（含 fail–fail），不得写成 237/309 |

> **临时副本警告**：`.workbuddy/scratch/` 下的同名 `.svg` 是开发临时副本，**禁止引用**；唯一权威是 `runs/` 下的版本。

### 2.2 主表（Tables）

| 表 | 内容 | 权威数据文件（改表回读此处，勿二次转抄） |
|---|---|---|
| **Table 1** | T-S2 内外集收敛：$\text{OPT}_{\rm in}/\text{OPT}_{\rm out}$、gap、$287/432$ | `runs/02_t_s2_multimode/gap_curve.csv`（+ `lp_detail.json` 断言 `A2-1…B7`） |
| **Table 2** | A-S3B 全探测族相变边界：$p^*$、$B_{\min}$、首个可破局 $p_{\max}$、40 格统计、单节点增益、6.76× 对比 | `runs/03_t_s3b_phase_map/phase_boundary.csv`, `phase_map.json`, `coordinate_gain.csv` |
| **Table 3** | A-S4A：$\varepsilon^*$（**须与 $p_3$ 绑定**）、B&B 节点计时、$\varepsilon=20\%$ 模态退化空集 | `runs/04_a_s4a_param_robust/param_robust.json`, `tier0_breakeven.csv`, `param_robust_audit.csv`, `theta_census.csv` |
| **Table 4** | A-S4B：$E_{\rm abs}$ 冻结/重拟合、$E_{\rm diff}$、线性谱 $B3$、假安全 11/11、覆盖 0/26、$2p^*$ 反例 | `runs/05_a_s4b_nonprony_audit/a_s4b_audit.json`, `model_mismatch.csv`, `probe_phase.csv`, `blind_pairs.csv` |
| **Table 5** | A-S5：数据集规模与划分、审计 1 盲对率、审计 2（**353/463 = 76.24%** / 237/309 = 76.70% / 0/309）、审计 3（1.12× / 9.24× / 8.25× 双分母）、方案 B 13/13 | `runs/06_a_s5_public_slip_audit/` 下 `dataset_manifest.json`, `audit1_summary.json`, `audit2_summary.json`, `audit3_design_prediction.json`, `readout_b_control.{csv,json}`, `y_extraction_meta.json`, `trial_structure.csv` |

---

## §3 写稿绝对红线（Zero-Hallucination & Forbidden Overclaims）

> 以下 5 条为**硬红线**。任一条被违反，论文核心主张即被判定为夸大或错误。

1. **$p^*$ 与 $2p^*$ 双语义不可混用**。$p^*=\frac{2\delta}{\kappa\Delta u_3}$ **仅**适用于零噪声碰撞流形（$\mathcal{Q}_0$，$\Delta y_0=0$；严格条件 $p_N>p^*$）；对任意 $\delta$-被动盲对（$\mathcal{Q}_\delta$，$|\Delta y_0|\le2\delta$），保证认证分离的无模型紧阈值是 **$2p^*=\frac{4\delta}{\kappa\Delta u_3}$**（严格 $p_N>2p^*$），最小能量代价为 **$4\times$**。不得写"$p^*$ 即可认证分离"，也不得把 $p_N=p^*$（边界）称为认证。该判据以 $\kappa>0$ 且碰撞集非空为前提；$p_{\max}\le 2p^*$ 只表示**无法保证最坏情形分离**，不表示每一对都不可分离。
2. **$533/1440$ 是集合直径，不是判决间距 $\Delta u^*$**。$533/1440$ 是无约束全可行集上净卸载量的最大直径（对应 $R^*_{\rm abs}(0)=533/2880$），**绝不能**当作安全—危险判决间距代入定理 4 算 $p^*$；代入的必须是任务定义的末端载荷差 $\Delta u_3$（此误用会导致 6.76× 预算缩水/过度宣称）。
3. **必须显式声明浅卸载盲区限制**。无模型 $2p^*$ 严格依赖逐对末端卸载幅度 $\Delta u_3$；当真实卸载过浅（$\Delta u_3\le\frac{4\delta}{\kappa p_{\max}}$）时，安全探测集内**不存在**可破局的无模型动作。
4. **定理 5 / 定理 6 是反面对照基准（审计实例中的失效），不是本文方法**。定理 5（朴素参数包络）在 $p_3=1/5$ 时于 $\varepsilon^*=0.00264739\%$ 失效（$1/3$：$0.00857737\%$；$1/2$：$0.01598728\%$）；定理 6（朴素模型失配包络）在 12 模态**离散**幂律谱下覆盖度塌缩至 $0/26$。须写成"传统路线在此实例中失效"，不得写成"我们采用该包络"，也不得推广为"所有传统方法普遍不可能"。
5. **A-S5 离线 GelSight 数据不得过度解读**。数据仅含被动轨迹（$p\equiv0$），**无法**验证反事实主动调制（$p\neq0$）的破局效果；视触觉接触面积读出存在**切向载荷变形与黏弹性弛豫历史的混杂效应**，面积占比与 $F_z$ 相关约 0.745、与 $F_t$ 仅约 0.269，二者在无 marker 数据上不可分离，须作为实证边界如实披露。

> **第 6 条（资产纪律，非科学主张）**：引用完整性时给出唯一清单 `SHA256SUMS.txt`（`sha256sum -c` 全绿）；引用 A-S4A 的 $\varepsilon^*$ 必须带 $p_3$；引用 $353/463$ 必须写"含 fail–fail 对"。

---

## §4 核心精确数字速查表（Single-Source Numbers）

> 全文最常引用的精确数。**只从这里取值，或回读对应 `runs/` 文件**，禁止跨文档记忆转抄。

| # | 量 | 精确值 | 小数 | 出处（字段） |
|---|---|---|---|---|
| 1 | $N_h=2$ Minimax 绝对风险 $R^*_{\rm abs}(0)$ | **$41/576$** | 0.071180556 | `gap_curve.csv` / `lp_detail.json` |
| 2 | 全可行集净卸载最大直径 | **$533/1440$** | 0.370138889 | `phase_map.json`（**非判决间距**） |
| 3 | 饱和 Minimax 绝对风险（$N_h\in\{4,8,16\}$） | **$533/2880$** | 0.185069444 | `gap_curve.csv` |
| 4 | 快模态精确衰减常数（$N_h\in\{4,8,16\}$） | **$287/432$** | 0.664351852 | `gap_curve.csv` `gap_over_alpha1_pow_Nh_dec` |
| 5 | 同式在 $N_h=2$ 的值（**≠287/432**） | **$1435/1368$** | 1.048976608 | `gap_curve.csv`（$>1$，未进渐近区） |
| 6 | 零噪声碰撞流形阈值 $p^*$（$\Delta u_3=41/288$） | **$144/1025$** | 0.140487805 | `probe_phase.csv` / `a_s4b_audit.json` |
| 7 | 任意 $\delta$-盲对无模型紧阈值 $2p^*$ | **$288/1025$** | 0.280975610 | 同上（4× 能量） |
| 8 | 定理 5 临界标定误差 $\varepsilon^*$（**$p_3=1/5$**） | — | **0.00264739%** | `param_robust.json → breakeven["1/5"].eps_star_pct_lo`（字段 `closed_form_pct` 存的是**分数**，勿直用） |
| 8b | 同上，$p_3=1/3$ / $1/2$ | — | **0.00857737%** / **0.01598728%** | `breakeven["1/3"]`, `breakeven["1/2"]` |
| 9 | 冻结名义卡总体失配 $E_{\rm abs}$（测试） | 见字段 | **4.701561** | `a_s4b_audit.json → mismatch.E_abs_frozen` |
| 10 | 指定重拟合协议下测试集最大失配 $E_{\rm abs}$（**非"不可约下限"**） | 见字段 | **0.556276** | `...mismatch.E_abs_refit` |
| 11 | 碰撞流形差分 $E_{\rm diff}$（仅抵消 2.0%） | 见字段 | **4.607500** | `...mismatch.E_diff_coll` |
| 12 | 纯线性谱失配 $B3$ | — | **2.061659** | `a_s4b_audit.json`（断言 `B3`；"逐位相等"须引精确差值） |
| 13 | $p^*$ 处假安全率（A-S4B，$n=26$） | **$11/11$** | **100%** | `...false_safe`（threshold `2delta`） |
| 14 | 定理 6 覆盖度（A-S4B，真空） | **$0/26$** | **0%** | `...false_safe`（`2delta+2E_*`） |
| 15 | A-S5 含失败端占比（$2\hat\delta$ 认证同读） | **$353/463$** | **76.242%** | `audit2_summary.json → band_comparison[0]`（`n_certified_with_a_failing_trial`/`n_certified_identical`） |
| 15b | A-S5 分离覆盖 / 被动盲对率（同一 309 对） | **$237/309$ / $72/309$** | **76.699% / 23.301%** | 同文件 `n_admissible_separated`；`audit1_summary.json`（P99） |
| 16 | A-S5 定理 6 覆盖度（真空） | **$0/309$** | **0%** | `audit2_summary.json → band_comparison[1].coverage`（判带 0.02621946） |
| 17 | A-S5 审计 1（$\rho=0.6$，P99）盲对率 | **$72/309$** | **23.301%**（Max 档 $226/309=73.139\%$） | `audit1_summary.json → rows`（tol 1%，`delta_mode`） |
| 18 | 审计 3 双分母：/前兆中位数；/无模型阈值 | **$1.119\times$ vs $9.237\times$；$1.00\times$ vs $8.253\times$** | — | `audit3_design_prediction.json`（`required_p3_relative_to_precursor`、`band/median`、`extra_factor_vs_no_model`） |
| 19 | 方案 B 全分辨率仍盲（**小样本对照**） | **$13/13$** | **100%** | `readout_b_control.json`（`n_still_blind_under_B`；比值 0.149–0.983） |
| 20 | 累计零容差断言总数 | **131** | — | 21+16+18+21+26+29（**仅前四阶段**，A-S5 不并入） |

> **口径提醒**：第 1–7、13–16 行是**有理数精确值**；第 9–12 行在 `JSON` 中以 `"num/den"` 字符串存储（分子/分母可达 80 位以上），正文引用请用上表小数并注明字段；第 20 行 131 项**不含** A-S5 的统计判别量。
> **审计 3 的解释边界**：1.12× / 9.24× / 8.25× 都是**观测空间判带/改变量**之比；$\kappa$ 未标定，不得解释为物理探测幅值或机械能量。

---

## §5 机器可读资产（给自动化写稿/审稿用）

| 文件 | 内容 | 用法 |
|---|---|---|
| `docs/PROOFS.md` | T-S1R、定理 2/3/4/A/5/6 的完整证明；$\mathcal{Q}_0/\mathcal{Q}_\delta$、$D_0/D_\delta/D_{\rm all}$ 的严格定义 | 写 Appendix 时逐条引用（如 "proof of Theorem 4: `docs/PROOFS.md` §5"） |
| `CLAIMS_REGISTER.json` | 每条核心主张的 `evidence_grade`（`PROVED_THEOREM` / `EXACT_RATIONAL_COMPUTATION` / `EMPIRICAL_PUBLIC_DATA` / `DESIGN_PREDICTION`）、适用假设、证明位置、`forbidden_generalization` | 写 Abstract/Claims 前先核 grade；不得把 `DESIGN_PREDICTION` 写成实证 |
| `PAPER_NUMBERS.json` | 权威数值 + 单位 + 分母 + 源文件 + JSON 字段路径 | 需要新数字时按 `key` 取，勿手抄 |
| `requirements.txt` | 全流程依赖与实测版本 | 写 "Data/Code availability" 时引用 |
