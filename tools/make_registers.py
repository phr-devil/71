"""Generate machine-readable registers for paper writing (deterministic, reads frozen runs/).

Outputs (LF, sorted keys, no timestamps):
  PAPER_NUMBERS.json   -- every citable number with unit / denominator / source file / field path
  CLAIMS_REGISTER.json -- every core claim with evidence grade, assumptions, proof location,
                          and forbidden generalizations

Run:  python tools/make_registers.py
No experiment is executed; only frozen JSON/CSV under runs/ are read.
"""
from __future__ import annotations

import csv
import json
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
R02 = ROOT / "runs" / "02_t_s2_multimode"
R03 = ROOT / "runs" / "03_t_s3b_phase_map"
R04 = ROOT / "runs" / "04_a_s4a_param_robust"
R05 = ROOT / "runs" / "05_a_s4b_nonprony_audit"
R06 = ROOT / "runs" / "06_a_s5_public_slip_audit"


def read_csv(p: Path) -> list[dict]:
    with open(p, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def load(p: Path) -> dict:
    return json.loads(p.read_text(encoding="utf-8"))


def dec(x, nd=12) -> str:
    return f"{float(x):.{nd}f}"


def entry(key, value_exact, value_dec, unit, denominator, source_file, source_field, note=""):
    return {
        "key": key,
        "value_exact": value_exact,
        "value_dec": value_dec,
        "unit": unit,
        "denominator": denominator,
        "source_file": source_file,
        "source_field": source_field,
        "note": note,
    }


def build_numbers() -> dict:
    out: list[dict] = []

    # ---------- T-S2 ----------
    gap = {r["N_h"]: r for r in read_csv(R02 / "gap_curve.csv")}
    for nh in ("2", "4", "8", "16"):
        r = gap[nh]
        out.append(entry(f"t_s2.OPT_in_risk.N{nh}", r["OPT_in_risk"], r["OPT_in_risk_dec"],
                         "risk (area fraction)", "per-pair minimax absolute risk",
                         "runs/02_t_s2_multimode/gap_curve.csv", f"N_h={nh}.OPT_in_risk"))
        out.append(entry(f"t_s2.OPT_out_risk.N{nh}", r["OPT_out_risk"], r["OPT_out_risk_dec"],
                         "risk (area fraction)", "outer-set certified optimum",
                         "runs/02_t_s2_multimode/gap_curve.csv", f"N_h={nh}.OPT_out_risk"))
        out.append(entry(f"t_s2.gap_risk.N{nh}", r["gap_risk"], r["gap_risk_dec"],
                         "risk (area fraction)", "OPT_out - OPT_in",
                         "runs/02_t_s2_multimode/gap_curve.csv", f"N_h={nh}.gap_risk"))
    out.append(entry("t_s2.gap_over_alpha1_pow_Nh.N4plus", "287/432",
                     dec(F(287, 432)), "dimensionless", "gap * alpha_1^{-N_h}",
                     "runs/02_t_s2_multimode/gap_curve.csv",
                     "N_h in {4,8,16}.gap_over_alpha1_pow_Nh_dec",
                     "exact constant only for N_h>=4; N_h=2 gives 1435/1368"))
    out.append(entry("t_s2.gap_over_alpha1_pow_Nh.N2", "1435/1368",
                     dec(F(1435, 1368)), "dimensionless", "gap * alpha_1^{-N_h}",
                     "runs/02_t_s2_multimode/gap_curve.csv", "N_h=2.gap_over_alpha1_pow_Nh_dec",
                     "NOT equal to 287/432"))

    # ---------- A-S3B ----------
    for r in read_csv(R03 / "phase_boundary.csv"):
        out.append(entry(f"a_s3b.p_star.delta_{r['delta'].replace('/', '_')}",
                         r["p_star"], r["p_star_dec"], "probe amplitude", "p* = 2 delta / (kappa du*)",
                         "runs/03_t_s3b_phase_map/phase_boundary.csv", f"delta={r['delta']}.p_star"))
        out.append(entry(f"a_s3b.B_min_lb.delta_{r['delta'].replace('/', '_')}",
                         r["B_min_lb"], r["B_min_lb_dec"], "probe energy (p^2)", "inf over safe probes",
                         "runs/03_t_s3b_phase_map/phase_boundary.csv", f"delta={r['delta']}.B_min_lb"))
    pm = load(R03 / "phase_map.json")
    from collections import Counter
    cnt = Counter(x["status"] for x in pm["grid"])
    out.append(entry("a_s3b.grid.cells", "40", "40", "count", "total grid cells",
                     "runs/03_t_s3b_phase_map/phase_map.json", "grid (len)", "32 breakable + 8 infeasible"))
    out.append(entry("a_s3b.grid.breakable", str(cnt.get("breakable")), str(cnt.get("breakable")),
                     "count", "delta x p_max grid", "runs/03_t_s3b_phase_map/phase_map.json", "grid[].status"))
    out.append(entry("a_s3b.grid.infeasible", str(cnt.get("infeasible")), str(cnt.get("infeasible")),
                     "count", "delta x p_max grid", "runs/03_t_s3b_phase_map/phase_map.json", "grid[].status"))
    for delta in ("1/500", "1/200", "1/100", "1/50"):
        rows = [x for x in pm["grid"] if x["delta"] == delta]
        first = next((x["p_max"] for x in rows if x["status"] == "breakable"), None)
        out.append(entry(f"a_s3b.first_breakable_pmax.delta_{delta.replace('/', '_')}", first, dec(F(first)),
                         "probe amplitude", "minimum p_max in the probe family",
                         "runs/03_t_s3b_phase_map/phase_map.json", f"grid[delta={delta}].p_max"))
    for r in read_csv(R03 / "coordinate_gain.csv"):
        out.append(entry(f"a_s3b.gain.node{r['node']}", r["D"], r["D_dec"], "observation distance",
                         "single-node gain at p_unit=1",
                         "runs/03_t_s3b_phase_map/coordinate_gain.csv", f"node={r['node']}.D",
                         "argmax" if r["is_argmax"] == "1" else ""))
    out.append(entry("a_s3b.diameter.533_1440", "533/1440", dec(F(533, 1440)), "net unloading (input)",
                     "max diameter of the unconstrained feasible set (q)",
                     "runs/02_t_s2_multimode/gap_curve.csv", "N_h in {4,8,16}.OPT_in_q",
                     "NOT a decision gap du*; du* = 41/288; the risk is half of it (533/2880)"))
    out.append(entry("a_s3b.diameter_budget_shrink", "6.76", "6.760000", "ratio",
                     "B_min_if_diameter_used / B_min_lb",
                     "runs/03_t_s3b_phase_map/phase_boundary.csv", "ratio_diameter_bound"))

    # ---------- A-S4A ----------
    pr = load(R04 / "param_robust.json")
    for p3 in ("1/5", "1/3", "1/2"):
        v = pr["breakeven"][p3]
        out.append(entry(f"a_s4a.eps_star_pct.p3_{p3.replace('/', '_')}",
                         dec(v["eps_star_pct_lo"], 14) + "%", dec(v["eps_star_pct_lo"], 14),
                         "percent", "critical calibration error at this p3",
                         "runs/04_a_s4a_param_robust/param_robust.json",
                         f"breakeven[{p3}].eps_star_pct_lo",
                         "closed_form_pct stores a FRACTION (x100 smaller); bracket width 2.57e-34"))
    out.append(entry("a_s4a.timing.p50_ms", str(pr["timing"]["p50_ms"]), dec(pr["timing"]["p50_ms"], 6),
                     "ms", "per B&B solve", "runs/04_a_s4a_param_robust/param_robust.json", "timing.p50_ms"))
    out.append(entry("a_s4a.timing.p99_ms", str(pr["timing"]["p99_ms"]), dec(pr["timing"]["p99_ms"], 6),
                     "ms", "per B&B solve", "runs/04_a_s4a_param_robust/param_robust.json", "timing.p99_ms"))
    out.append(entry("a_s4a.timing.n_solves", str(pr["timing"]["n_solves"]), str(pr["timing"]["n_solves"]),
                     "count", "timed solves", "runs/04_a_s4a_param_robust/param_robust.json", "timing.n_solves"))
    nodes = max(int(r["depth"]) for r in read_csv(R04 / "bnb_nodes.csv")) + 1
    out.append(entry("a_s4a.bnb.max_nodes", str(nodes), str(nodes), "count", "all scanned cells",
                     "runs/04_a_s4a_param_robust/bnb_nodes.csv", "max(depth)+1",
                     "every scanned cell is solved at the root (1 node); gap 0"))

    # ---------- A-S4B ----------
    ab = load(R05 / "a_s4b_audit.json")
    for k, note in (
        ("E_abs_frozen", "frozen nominal card vs true material (test)"),
        ("E_abs_refit", "single-refit protocol, test; NOT an irreducible lower bound"),
        ("E_abs_frozen_train", "frozen card, train"),
        ("E_abs_refit_train", "refit, train"),
        ("E_diff_coll", "collision-manifold differential mismatch"),
    ):
        fr = F(ab["mismatch"][k])
        out.append(entry(f"a_s4b.{k}", ab["mismatch"][k], dec(fr), "observation units (area fraction)",
                         "2 delta = 1/50", "runs/05_a_s4b_nonprony_audit/a_s4b_audit.json", f"mismatch.{k}", note))
    fs = {(r["p3"], r["threshold"]): r for r in ab["false_safe"]}
    r0 = fs[("144/1025", "2delta")]
    out.append(entry("a_s4b.false_safe.p_star", f"{r0['n_bad']}/{r0['n_sep']}",
                     dec(F(r0["n_bad"], r0["n_sep"]) * 100, 3) + "%", "percent", f"n={r0['n']} admissible pairs",
                     "runs/05_a_s4b_nonprony_audit/a_s4b_audit.json", "false_safe[p3=144/1025, 2delta]",
                     "11/11 = 100% false-safe at p*"))
    r1 = fs[("144/1025", "2delta+2E_abs")]
    out.append(entry("a_s4b.coverage.theorem6", f"{r1['n_sep']}/{r1['n']}",
                     dec(F(r1["n_sep"], r1["n"]) * 100, 3) + "%", "percent", f"n={r1['n']}",
                     "runs/05_a_s4b_nonprony_audit/a_s4b_audit.json", "false_safe[p3=144/1025, 2delta+2E_abs]",
                     "vacuum: 0/26"))
    b3 = next(c for c in ab["checks"] if c["id"] == "B3")
    out.append(entry("a_s4b.B3_linear_only", "2.061659", "2.061659", "observation units",
                     "2 delta = 1/50", "runs/05_a_s4b_nonprony_audit/a_s4b_audit.json", "checks[B3].evidence",
                     "identical to the contact case at reported precision; needs p3>=29.10"))

    # ---------- A-S5 ----------
    man = load(R06 / "dataset_manifest.json")
    c = man["counts"]
    out.append(entry("a_s5.n_trials", str(c["n_trials"]), str(c["n_trials"]), "count", "9 batches",
                     "runs/06_a_s5_public_slip_audit/dataset_manifest.json", "counts.n_trials"))
    out.append(entry("a_s5.n_frames_recorded", str(c["n_frames_recorded"]), str(c["n_frames_recorded"]),
                     "frames", "all recorded frames", "runs/06_a_s5_public_slip_audit/dataset_manifest.json",
                     "counts.n_frames_recorded"))
    a1 = load(R06 / "audit1_summary.json")
    row = {(r["rho"], r["u0_tolerance"], r["delta_mode"]): r for r in a1["rows"]}
    for dm in ("p90", "p99", "max"):
        r = row[(0.6, 0.01, dm)]
        out.append(entry(f"a_s5.audit1.n_blind.{dm}", str(r["n_blind_pairs"]),
                         dec(r["blind_rate_of_admissible"] * 100, 3) + "%", "count / percent",
                         f"n_admissible = {r['n_safe_vs_fail_pairs']}",
                         "runs/06_a_s5_public_slip_audit/audit1_summary.json",
                         f"rows[rho=0.6, tol=0.01, mode={dm}]",
                         "rho=0.6 is the primary window; 0.4/0.8 are sensitivity"))
    a2 = load(R06 / "audit2_summary.json")
    b0, b1 = a2["band_comparison"][0], a2["band_comparison"][1]
    out.append(entry("a_s5.audit2.with_failing_over_certified",
                     f"{b0['n_certified_with_a_failing_trial']}/{b0['n_certified_identical']}",
                     dec(b0["false_safe_rate"] * 100, 3) + "%", "percent",
                     f"certified-identical pairs = {b0['n_certified_identical']} (includes fail-fail)",
                     "runs/06_a_s5_public_slip_audit/audit2_summary.json", "band_comparison[0]",
                     "76.24% = 353/463; NOT 237/309 and NOT a classifier false-safe rate"))
    out.append(entry("a_s5.audit2.coverage_2delta", f"{b0['n_admissible_separated']}/{b0['n_admissible_safe_vs_fail']}",
                     dec(b0["coverage"] * 100, 3) + "%", "percent",
                     f"admissible safe-vs-fail pairs = {b0['n_admissible_safe_vs_fail']}",
                     "runs/06_a_s5_public_slip_audit/audit2_summary.json", "band_comparison[0].coverage"))
    out.append(entry("a_s5.audit2.band_theorem6", str(b1["band"]), dec(b1["band"], 8), "observation units",
                     "2 delta = 0.00158854", "runs/06_a_s5_public_slip_audit/audit2_summary.json",
                     "band_comparison[1].band"))
    out.append(entry("a_s5.audit2.coverage_theorem6", f"{b1['n_admissible_separated']}/{b1['n_admissible_safe_vs_fail']}",
                     dec(b1["coverage"] * 100, 3) + "%", "percent",
                     f"admissible safe-vs-fail pairs = {b1['n_admissible_safe_vs_fail']}",
                     "runs/06_a_s5_public_slip_audit/audit2_summary.json", "band_comparison[1].coverage",
                     "vacuum: 0/309"))
    a3 = load(R06 / "audit3_design_prediction.json")
    med = a3["empirical_precursor"]["median_dy"]
    nm = a3["required_modulation_observation_change"]["no_model_2p_star"]
    band = a3["theorem6_comparison"]["band"]
    out.append(entry("a_s5.audit3.precursor_median", str(med), dec(med, 8), "observation units",
                     f"n_pairs = {a3['empirical_precursor']['n_pairs']}",
                     "runs/06_a_s5_public_slip_audit/audit3_design_prediction.json",
                     "empirical_precursor.median_dy", "DESIGN PREDICTION input, not a measurement of probing"))
    out.append(entry("a_s5.audit3.no_model_threshold", str(nm), dec(nm, 8), "observation units",
                     "4 * delta_hat", "runs/06_a_s5_public_slip_audit/audit3_design_prediction.json",
                     "required_modulation_observation_change.no_model_2p_star"))
    out.append(entry("a_s5.audit3.ratio_vs_precursor", "1.119266", "1.119266", "ratio",
                     "no_model_threshold / precursor_median",
                     "runs/06_a_s5_public_slip_audit/audit3_design_prediction.json",
                     "required_modulation_observation_change.required_p3_relative_to_precursor"))
    out.append(entry("a_s5.audit3.theorem6_ratio_vs_precursor", str(round(band / med, 6)),
                     str(round(band / med, 3)), "ratio", "theorem6 band / precursor_median",
                     "runs/06_a_s5_public_slip_audit/audit3_design_prediction.json",
                     "theorem6_comparison.band / empirical_precursor.median_dy",
                     "9.237x on the same denominator; NOT the 8.253x figure"))
    out.append(entry("a_s5.audit3.theorem6_ratio_vs_no_model",
                     str(a3["theorem6_comparison"]["extra_factor_vs_no_model"]), "8.253", "ratio",
                     "theorem6 band / no_model_threshold",
                     "runs/06_a_s5_public_slip_audit/audit3_design_prediction.json",
                     "theorem6_comparison.extra_factor_vs_no_model"))
    rb = load(R06 / "readout_b_control.json")
    out.append(entry("a_s5.schemeB.still_blind", f"{rb['n_still_blind_under_B']}/{rb['n_pairs_checked']}",
                     "100.000%", "count", f"n_pairs_checked = {rb['n_pairs_checked']}",
                     "runs/06_a_s5_public_slip_audit/readout_b_control.json", "n_still_blind_under_B",
                     "small single-shard control only; delta ratio 0.149-0.983"))
    out.append(entry("a_s5.assertions.total", "131", "131", "count", "21+16+18+21+26+29",
                     "HANDOFF.md", "§1 (assertion breakdown)",
                     "covers the four exact stages only; A-S5 is statistical evidence, not counted"))

    return {
        "schema_version": "P71-NUMBERS-1.0",
        "project": "P71",
        "version": "P71-A-v1.1-ALL-FROZEN",
        "generated_by": "tools/make_registers.py (reads frozen runs/ only)",
        "rules": [
            "value_exact is authoritative; value_dec is a rendering of it",
            "denominator is stated for every fraction/percentage; never compare across denominators",
            "if a number is not here, read the source_file/source_field directly",
        ],
        "numbers": out,
    }


def build_claims() -> dict:
    claims = [
        {
            "id": "T1-REACH",
            "statement_zh": "单模态可达历史残余是精确闭区间；多模态下内集 ⊆ 真实可达集 ⊆ 认证外集，Hausdorff 距离 O(e^{-T_h/tau_M})。",
            "evidence_grade": "PROVED_THEOREM",
            "assumptions": ["u_hist 局部绝对连续且 0<=u<=F_max", "|du/dt|<=L a.e.", "有限历史窗 T_h=N_h*dt"],
            "proof_location": "docs/PROOFS.md §2",
            "evidence_files": ["docs/PROOFS.md", "runs/02_t_s2_multimode/lp_detail.json"],
            "forbidden_generalization": "不得宣称外集顶点由单一物理预历史联合生成；只能称其满足逐模态包络可行性与前向碰撞检查。",
            "allowed_wording": "outer-set vertices are per-mode envelope feasible and forward-collision checked, not jointly realized by one physical pre-history",
        },
        {
            "id": "T2-BLIND",
            "statement_zh": "M=2、同初值 u0、残余对消 dc1=-dc2=gamma!=0 时，零噪声连续观测下存在全时段精确碰撞，且净卸载 Minimax 风险有正下界（采样率免疫）。",
            "evidence_grade": "PROVED_THEOREM",
            "assumptions": ["M=2", "u_A(0)=u_B(0)=u0 in (0,F_max)", "dc1=-dc2=gamma!=0", "delta=0", "dt->0"],
            "proof_location": "docs/PROOFS.md §3",
            "evidence_files": ["docs/PROOFS.md", "runs/02_t_s2_multimode/gap_curve.csv"],
            "forbidden_generalization": "不得写成任意两条轨迹的巧合碰撞；碰撞由共享历史构造，需显式 gamma 与可行历史。",
            "allowed_wording": "a same-initial-load, zero-noise exact collision constructed from a shared physical history",
        },
        {
            "id": "T3-NOGO",
            "statement_zh": "纯线性黏弹性系统中，任何已知加性主动激励（开环或适定因果闭环）都不能打破被动碰撞；闭环下存在合法噪声使两世界观测与探测序列完全相同。",
            "evidence_grade": "PROVED_THEOREM",
            "assumptions": ["线性算子 F0 = H u + C c", "|e|_inf <= delta", "叠加后两世界仍物理可行"],
            "proof_location": "docs/PROOFS.md §4",
            "evidence_files": ["docs/PROOFS.md", "verify/t_s3b_verify.py"],
            "forbidden_generalization": "不得推广为任何非线性/参数化/学习方法也无效；结论仅限加性激励 + 线性系统。",
            "allowed_wording": "no additive probing can help in the linear system; the escape requires state-dependent modulation",
        },
        {
            "id": "T4-2PSTAR",
            "statement_zh": "双线性状态依赖调制下：零噪声碰撞流形（Q0）的精确阈值 p*=2delta/(kappa du*)；任意 delta-盲对（Qdelta）的无模型精确紧阈值 2p*=4delta/(kappa du*)，能量 4 倍。",
            "evidence_grade": "PROVED_THEOREM",
            "assumptions": ["F_p = F0 + kappa u_n p_n", "末端脉冲 p=(0,..,0,p_N)", "|p|_inf<=p_max", "du* 为任务定义的末端载荷差"],
            "proof_location": "docs/PROOFS.md §5",
            "evidence_files": ["docs/PROOFS.md", "runs/05_a_s4b_nonprony_audit/probe_phase.csv", "runs/05_a_s4b_nonprony_audit/blind_pairs.csv"],
            "forbidden_generalization": "不得用集合直径 533/1440 替代判决间距 du*；不得把 p* 说成可认证任意 delta-盲对；p_N=p* 或 2p* 只是边界，不构成严格分离。",
            "allowed_wording": "p* certifies only the zero-residual collision manifold; 2p* certifies every delta-blind pair with 4x energy",
        },
        {
            "id": "A-IMMUNITY",
            "statement_zh": "共享参数、参数无关末端门限、固定 kappa 下：D0(p;theta) >= kappa p_N du* 对所有 theta 成立；若 Theta 含名义见证则 inf_theta D0 = kappa p_N du*，故 epsilon_max=+inf 在假设域内成立。",
            "evidence_grade": "PROVED_THEOREM",
            "assumptions": ["theta_A=theta_B=theta", "S/D 由不含 theta 的末端门限定义", "kappa 固定且已知", "Theta 为稳定域内紧集"],
            "proof_location": "docs/PROOFS.md §6",
            "evidence_files": ["docs/PROOFS.md", "runs/04_a_s4a_param_robust/param_robust.json"],
            "forbidden_generalization": "不得宣称逐点等式 D0 in {floor,+inf} 对每个 theta 成立；不得把结论推广到参数相关门限或未知 kappa。",
            "allowed_wording": "a parameter-independent lower bound plus a robust optimal equality at the nominal witness",
        },
        {
            "id": "T5-BASELINE",
            "statement_zh": "朴素参数误差包络 2delta+2E_param 是保守充分条件；在 A-S4A 参数族上临界标定误差 eps*(p3) 分别为 0.00264739%/0.00857737%/0.01598728%（p3=1/5,1/3,1/2）。",
            "evidence_grade": "PROVED_THEOREM+EXACT_RATIONAL_COMPUTATION",
            "assumptions": ["参数盒与名义卡给定", "eps 为相对标定误差", "p3 取值如列"],
            "proof_location": "docs/PROOFS.md §7.1; runs/04_a_s4a_param_robust/param_robust.json",
            "evidence_files": ["docs/PROOFS.md", "runs/04_a_s4a_param_robust/tier0_breakeven.csv", "runs/04_a_s4a_param_robust/param_robust.json"],
            "forbidden_generalization": "不得把 eps* 写成与 p3 无关的单一数字；不得宣称所有传统认证路线普遍不可能。",
            "allowed_wording": "the uniform parameter envelope fails at eps* = 0.00264739% for p3=1/5 (and ... for 1/3, 1/2)",
        },
        {
            "id": "T6-BASELINE",
            "statement_zh": "朴素模型失配包络 2delta+2E_model 是保守充分条件；在 A-S4B 的 12 模态离散幂律谱 + 赫兹接触实例中覆盖度 0/26（真空）。",
            "evidence_grade": "PROVED_THEOREM+EXACT_RATIONAL_COMPUTATION",
            "assumptions": ["存在一致有限 E_model 上界", "A-S4B 真值模型与审计设计如报告"],
            "proof_location": "docs/PROOFS.md §7.2; runs/05_a_s4b_nonprony_audit/a_s4b_audit.json",
            "evidence_files": ["docs/PROOFS.md", "runs/05_a_s4b_nonprony_audit/a_s4b_audit.json", "runs/05_a_s4b_nonprony_audit/model_mismatch.csv"],
            "forbidden_generalization": "E_model 是经验最大值而非概率界；不得写“高概率覆盖”；不得把 0/26 推广为连续谱的普适定理。",
            "allowed_wording": "in this 12-mode discrete power-law instance the uniform envelope certifies nothing (0/26)",
        },
        {
            "id": "S4B-AUDIT",
            "statement_zh": "非同源 12 模态离散谱审计：E_abs(冻结卡)=4.701561，单次重拟合后 0.556276（27.8x 2delta），E_diff=4.607500（仅抵消 2.0%），p* 处假安全 11/11。",
            "evidence_grade": "EXACT_RATIONAL_COMPUTATION",
            "assumptions": ["M_true=12 幂律谱 + 赫兹接触 eta=1/50", "delta=1/100", "du*=41/288", "重拟合为单次 scipy 最小二乘"],
            "proof_location": "runs/05_a_s4b_nonprony_audit/a_s4b_audit.json",
            "evidence_files": ["runs/05_a_s4b_nonprony_audit/a_s4b_audit.json", "runs/05_a_s4b_nonprony_audit/falsification_card.csv", "docs/A_S4B_NONPRONY_AUDIT.md"],
            "forbidden_generalization": "0.556276 不得称为不可约下限；12 模态是连续谱的离散近似，不得宣称连续谱已被证明。",
            "allowed_wording": "the maximum test mismatch under the specified single-refit protocol is 0.556276 (27.8x the 2delta band)",
        },
        {
            "id": "S5-AUDIT1",
            "statement_zh": "GelSight 公开数据上，rho=0.6、hat_delta=P99 时 309 个合法安全-失败对中 72 对（23.301%）被动读数不可区分；Max 档 226/309（73.139%）。",
            "evidence_grade": "EMPIRICAL_PUBLIC_DATA",
            "assumptions": ["test shape = flat", "u0 容差 1%", "slip_label 由摩擦锥公式生成", "面积占比标量读出", "rho=0.6 为分析选择"],
            "proof_location": "runs/06_a_s5_public_slip_audit/audit1_summary.json",
            "evidence_files": ["runs/06_a_s5_public_slip_audit/audit1_summary.json", "runs/06_a_s5_public_slip_audit/passive_blind_pairs.csv"],
            "forbidden_generalization": "不得称独立滑移传感器证实盲区；不得把盲区归因于单一机制（切向不敏感与黏弹性历史混杂，相关 0.745 vs 0.269）；不得跨 rho 挑选最优窗口。",
            "allowed_wording": "the area-fraction readout is insensitive to the friction-cone-defined event under a pre-registered window rho=0.6",
        },
        {
            "id": "S5-AUDIT2",
            "statement_zh": "2delta_hat 判带认证为“读数相同”的 463 对中含失败端 353 对（76.242%，含 fail-fail）；同判带下合法安全-失败对的分离覆盖 237/309（76.699%）；定理 6 包络 0.02621946 覆盖 0/309。",
            "evidence_grade": "EMPIRICAL_PUBLIC_DATA",
            "assumptions": ["train 标定（sphere+sharp）", "flat 为测试", "Prony tau 以帧计", "Fz 作加载代理"],
            "proof_location": "runs/06_a_s5_public_slip_audit/audit2_summary.json",
            "evidence_files": ["runs/06_a_s5_public_slip_audit/audit2_summary.json", "runs/06_a_s5_public_slip_audit/prony_mismatch_test.csv"],
            "forbidden_generalization": "76.24% 不得写成 237 个分离对中的比例，也不得写成分类器 false-safe rate；0/309 是判据失效，不是更安全。",
            "allowed_wording": "353/463 of pairs certified identical contain a failing trial (including fail-fail); separation coverage is 237/309",
        },
        {
            "id": "S5-AUDIT3",
            "statement_zh": "设计预测：无模型 2p* 判据需 0.00317708 的观测改变 = 前兆中位数的 1.119 倍；定理 6 判带为其 9.237 倍（= 无模型阈值的 8.253 倍）。",
            "evidence_grade": "DESIGN_PREDICTION",
            "assumptions": ["基于实测底噪与前兆分布", "kappa 未标定", "数据集 p=0（无主动调制）"],
            "proof_location": "runs/06_a_s5_public_slip_audit/audit3_design_prediction.json",
            "evidence_files": ["runs/06_a_s5_public_slip_audit/audit3_design_prediction.json"],
            "forbidden_generalization": "不得写成实证或“已实现主动破局”；不得把观测空间比值解释为物理探测幅值/能量。",
            "allowed_wording": "if a 2p*-scale modulation were applied, the required observation change would be about 1.12x the natural precursor",
        },
        {
            "id": "S5-SCHEME-B",
            "statement_zh": "方案 B 单 shard 全分辨率对照：13/13 盲对仍盲（比值 0.149–0.983），排除降采样伪影。",
            "evidence_grade": "EMPIRICAL_PUBLIC_DATA",
            "assumptions": ["单 shard flat/batch_1", "delta_hat_B 由该 shard 自身无接触帧标定（label-free）", "13 对子样本"],
            "proof_location": "runs/06_a_s5_public_slip_audit/readout_b_control.json",
            "evidence_files": ["runs/06_a_s5_public_slip_audit/readout_b_control.json", "runs/06_a_s5_public_slip_audit/readout_b_control.csv"],
            "forbidden_generalization": "13/13 不得推广为全库结论；该对照是鲁棒性检查，不是认证。",
            "allowed_wording": "a single-shard full-resolution control (13/13 still blind) rules out a downsampling artifact",
        },
    ]
    return {
        "schema_version": "P71-CLAIMS-1.0",
        "project": "P71",
        "version": "P71-A-v1.1-ALL-FROZEN",
        "generated_by": "tools/make_registers.py",
        "grades": {
            "PROVED_THEOREM": "formal proof in docs/PROOFS.md",
            "EXACT_RATIONAL_COMPUTATION": "exact fractions.Fraction computation on frozen artifacts",
            "EMPIRICAL_PUBLIC_DATA": "statistical evidence from the public GelSight dataset",
            "DESIGN_PREDICTION": "quantified what-if prediction; no active probing was performed",
        },
        "claims": claims,
    }


def main() -> None:
    nums = build_numbers()
    claims = build_claims()
    for name, obj in (("PAPER_NUMBERS.json", nums), ("CLAIMS_REGISTER.json", claims)):
        p = ROOT / name
        p.write_text(json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=False) + "\n",
                     encoding="utf-8", newline="\n")
        print(f"wrote {name} ({p.stat().st_size} B)")


if __name__ == "__main__":
    main()
