# P71 — 动态黏弹性交互中的非马尔可夫信息盲区与最优主动激励认证

> **For Paper Writers / AI Collaborators —— 从这里开始：**
> **[`PAPER_WRITING_INDEX.md`](PAPER_WRITING_INDEX.md)**（AI 直读总控入口：阅读顺序 · 图表↔数据映射 · 写作红线 · 精确数字速查）
> 　·　理论蓝本 [`docs/P71_THEORY_FOR_PAPER.md`](docs/P71_THEORY_FOR_PAPER.md)
> 　·　正式证明 [`docs/PROOFS.md`](docs/PROOFS.md)
> 　·　实验蓝本 [`docs/P71_EXPERIMENTS_FOR_PAPER.md`](docs/P71_EXPERIMENTS_FOR_PAPER.md)
> 　·　主张登记 [`CLAIMS_REGISTER.json`](CLAIMS_REGISTER.json) ／ 数值登记 [`PAPER_NUMBERS.json`](PAPER_NUMBERS.json)

> 版本：**`P71-v1.1-FINAL`**　·　131 项零容差有理数断言全绿　·　封存后不再新增计算实验。

本项目研究**动态黏弹性交互中由共享历史引起的信息盲区**，以及**用最小主动激励预算破局的最优认证**。
全部核心结论由 `fractions.Fraction` 精确有理数计算得到，零容差、无浮点误差。

---

## 1. 仓库目录树与核心文档入口

```
71/
├── README.md                      # 本文件
├── PAPER_WRITING_INDEX.md         # ★ AI 直读总控入口（阅读顺序 / 图表映射 / 红线 / 数字速查）
├── HANDOFF.md                     # 总交接与锁定决策（§2.4 A-S4A / §2.5 A-S4B）
├── CLAIMS_REGISTER.json           # 主张登记：证据等级 / 适用假设 / 禁止推广
├── PAPER_NUMBERS.json             # 数值登记：值 / 单位 / 分母 / 源文件 / 字段路径
├── requirements.txt               # 全流程依赖与实测版本
├── SHA256SUMS.txt                 # 全仓库唯一校验清单（LF；覆盖全部入库文件）
├── .gitignore                     # 大文件与缓存隔离（原始数据不入库）
├── src/                           # 计算引擎与五个阶段的脚本（6 个）
│   ├── exact_lp.py                # 两相精确有理单纯形（Bland 防循环，HiGHS 1000 例交叉验证 0 失配）
│   ├── t_s2_study.py              # T-S2 内外集 LP 扫描
│   ├── t_s3b_phase_map.py         # T-S3B / A-S3B 相变图谱
│   ├── a_s4a_param_bnb.py         # A-S4A 共享参数 McCormick B&B
│   ├── a_s4b_nonprony_audit.py    # A-S4B 12 模态非 Prony 离散谱独立审计
│   └── a_s5_public_slip_audit.py  # A-S5 公开数据审计（--stage 九档，支持 --out-dir）
├── verify/                        # 严格断言脚本（3 个）
├── tools/                         # 数据下载与校验清单生成（3 个）
├── runs/                          # 全部已落盘产物（CSV / JSON / SVG / 日志）
│   ├── 02_t_s2_multimode/         # 收敛曲线、LP 明细、模型卡验证与诊断探针
│   ├── 03_t_s3b_phase_map/        # 相变边界、坐标增益、对偶证书、相变图 SVG
│   ├── 04_a_s4a_param_robust/     # B&B 节点、临界点、θ census、参数鲁棒图 SVG
│   ├── 05_a_s4b_nonprony_audit/   # 证伪卡、盲对、失配、探测相位与 SVG
│   └── 06_a_s5_public_slip_audit/ # 审计 1/2/3、方案 B 对照、数据 manifest、SVG
├── docs/                          # 阶段报告（5 份）+ 理论/实验蓝本 + 正式证明
│   ├── T_S2_RESULTS.md
│   ├── A_S3B_PHASE_MAP.md
│   ├── A_S4A_PARAM_ROBUST.md
│   ├── A_S4B_NONPRONY_AUDIT.md
│   ├── A_S5_PUBLIC_SLIP_AUDIT.md
│   ├── P71_THEORY_FOR_PAPER.md    # ★ 理论蓝本（定理 / 符号表 / 手算见证）
│   ├── P71_EXPERIMENTS_FOR_PAPER.md  # ★ 实验蓝本（精确数据表 / 图表地图 / 防坑清单）
│   └── PROOFS.md                  # ★ 正式证明附录（T-S1R / 定理 2 / 3 / 4 / A / 5 / 6）
└── data/a_s5_raw/                 # 【不入库】原始 GelSight 数据，见 §4 获取说明
```

> `runs/` 从 `02` 开始，**不存在 `runs/01`**（早期试跑未作为交付物落地）；引用时请写 `runs/02`–`runs/06`。

**撰稿起点**：`docs/P71_EXPERIMENTS_FOR_PAPER.md`（六章：证据总览、可入表数据、图表资产地图、局限与负结果、复现指南、交接核对）。

---

## 2. 一键复现与完整性校验

环境：Python **3.13.14**（本地实测）。项目包含 **131 项零容差有理数断言**；完整运行全部审计脚本需依赖下列第三方包
（如 A-S4B 依赖 NumPy/SciPy，A-S5 依赖 NumPy/Pillow/Matplotlib）。实测版本为 `numpy 2.5.4` / `scipy 1.18.1` /
`Pillow 13.0.0` / `matplotlib 3.11.2`，已固化在 [`requirements.txt`](requirements.txt)（`pip install -r requirements.txt`）。

在仓库根目录执行：

```bash
# 0) 先验证完整性（唯一清单，覆盖全部入库文件）
sha256sum -c SHA256SUMS.txt

# 1) 求解器自检 + 1000 例 HiGHS 交叉验证（可选）
python src/exact_lp.py --crosscheck 1000

# 2) T-S2 / T-S3B / A-S3B（--out-dir 指向新的复现目录，勿覆盖 runs/02–03）
python src/t_s2_study.py --out-dir runs_repro/02_t_s2_multimode
python verify/t_s2_verify.py --json-out runs_repro/02_t_s2_multimode/t_s2_verify.json
python verify/t_s2_consistency_probe.py
python verify/t_s3b_verify.py --json-out runs_repro/02_t_s2_multimode/t_s3b_verify.json
python src/t_s3b_phase_map.py --out-dir runs_repro/03_t_s3b_phase_map

# 3) A-S4A / A-S4B
python src/a_s4a_param_bnb.py --out-dir runs_repro/04_a_s4a_param_robust
python src/a_s4b_nonprony_audit.py --out-dir runs_repro/05_a_s4b_nonprony_audit

# 4) A-S5（需先按 §4 取回原始数据）
python src/a_s5_public_slip_audit.py --stage all \
    --out-dir runs_repro/06_a_s5_public_slip_audit
# 默认输出为 runs/06_a_s5_repro/；指向冻结的 runs/06_... 会被拒绝（除非 --allow-frozen-overwrite）
```

**复现纪律**：验证可复现性时请指定**新的 `--out-dir`** 再与冻结副本逐字节比对，不要覆盖已冻结产物。
`src/a_s5_public_slip_audit.py` 的默认输出目录已改为 `runs/06_a_s5_repro/`，因此**正常调用不会覆盖 `runs/06`**。

### 2.1 完整性校验清单

`SHA256SUMS.txt` 是**唯一**校验清单，覆盖仓库全部入库文件（`src/`、`verify/`、`tools/`、`docs/` 全部报告与蓝本、`runs/02`–`06` 全部产物、根目录文档与机器可读寄存器、`requirements.txt`），仅排除清单自身与 `.gitignore`。

| 清单 | 覆盖范围 | 命令 | 预期 |
|---|---|---|---|
| `SHA256SUMS.txt` | 全部入库文件（逐项即 `git ls-files` 除去清单自身与 `.gitignore`） | `sha256sum -c SHA256SUMS.txt` | **全部 OK，0 FAILED** |

清单以 **LF** 换行写出（CRLF 会使 `sha256sum -c` 全数误判）。文件增删后重新生成：`python tools/make_sha256sums.py`。

---

## 3. 五个验证阶段一览

| 阶段 | 目标 | 断言 |
|---|---|---|
| T-S2 内外集 LP | 共享历史内外集收敛、模型卡 | 21 + 16 |
| T-S3B / A-S3B | 单点破局与最小资源相变图谱 | 18 + 21 |
| A-S4A | 未知材料参数鲁棒认证（Tier 0 + McCormick B&B） | 26 |
| A-S4B | 独立非 Prony 连续谱证伪卡审计 | 29 |
| A-S5 | GelSight 公开滑移数据事后审计（统计判别式，不并入 131） | 审计 1–3 + 方案 B 对照 |

累计 **131 项零容差有理数断言**（21+16+18+21+26+29）覆盖前四阶段；A-S5 为统计证据，口径见 `docs/P71_EXPERIMENTS_FOR_PAPER.md` §1。

---

## 4. A-S5 公开数据集获取说明（合规声明）

- 数据集：`facebook/gelsight-force-estimation`，许可 **CC-BY-NC-4.0**（非商用），
  commit `136db55485b6501605b1d2648ce0fe44740e302e`。
  论文使用须注明非商用限制并引用 Higuera et al., *Sparsh*, CoRL 2024。
- 本仓库**不包含**任何原始数据：`data/a_s5_raw/` 已由 `.gitignore` 整体隔离
  （标签 pkl 约 14 MB + 图像分片与 org shard 约 3.4 GB，其中单个 `org_dataset_*.pkl` 达 1.5 GB，
  超过 GitHub 100 MB 单文件限制）。
- 复现方式：按上述 commit 从 Hugging Face 获取标签与图像分片，或运行
  `python tools/fetch_a_s5_images.py {labels|a|b|all}` 按上游 commit 重取（默认 `a`）；
  逐文件比对 `Content-Length` 与 `runs/06_a_s5_public_slip_audit/dataset_manifest.json → files[].sha256`。
  方案 A 计划 36 个 URL、**实到 35 个**：上游 `flat/batch_2` 只有 `00–02` 三个分片，第 4 个为 404，
  脚本记为 `absent-upstream`（不计失败）；任一真实失败时脚本**返回退出码 1**。
- 上游仓库总规模约 52.8 GB（HF dataset card）；本项目只取标签、方案 A 的 35 个分片与 `flat/batch_1` 的 1 个 org shard（用于方案 B 对照）。
- 数据局限（撰稿必读）：无时间戳（仅能报帧级 $\alpha_k$）；`slip_label` 由摩擦锥公式生成；
  98% 试验以滑移收尾，故采用观测窗末端 $\rho=0.6$；`dataset_gelsight_*.pkl` 是低分辨率 JPEG 而非二值图。
  详见 `docs/A_S5_PUBLIC_SLIP_AUDIT.md` 与 `docs/P71_EXPERIMENTS_FOR_PAPER.md` §4。
