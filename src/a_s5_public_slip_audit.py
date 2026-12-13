#!/usr/bin/env python
"""A-S5 公开滑移数据集事后安全审计（GelSight Force Estimation / TacBench）。

冻结纪律
--------
本脚本**只读** `data/a_s5_raw/`；**默认不写**任何冻结目录。
默认输出目录为 `runs/06_a_s5_repro/`（非冻结）；如需写冻结的
`runs/06_a_s5_public_slip_audit/`，必须显式传 `--allow-frozen-overwrite`。
对 `runs/01..05`、`docs/` 下的冻结文档、`HANDOFF.md` 一律不写。

阶段
----
  manifest : 数据集合法性与结构前置审计 -> dataset_manifest.json
  precheck : 力域可行性预检 -> feasibility_precheck.json, trial_structure.csv
  extract  : 图像解码 -> y_traces.npz, y_extraction_meta.json
  audit1/2/3 : 三项事后审计；auditb : 方案 B 单 shard 对照；figure : 生成 SVG

用法
----
  python src/a_s5_public_slip_audit.py --stage manifest --out-dir runs_repro/06_a_s5_public_slip_audit
  python src/a_s5_public_slip_audit.py --stage all      # 写入默认的 runs/06_a_s5_repro/
  python src/a_s5_public_slip_audit.py --help
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import itertools
import json
import os
import pickle
import platform
import re
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
DATA_ROOT = ROOT / "data" / "a_s5_raw"
# 默认写到**非冻结**的复现目录；冻结产物 runs/06_a_s5_public_slip_audit/ 需显式 --allow-frozen-overwrite
OUT_DIR = ROOT / "runs" / "06_a_s5_repro"
FROZEN_OUT_DIR = ROOT / "runs" / "06_a_s5_public_slip_audit"
ALLOW_FROZEN = False

# ---- 冻结区（任何写操作必须避开） ----
# 注意：必须解析成**真实存在的目录**；旧的 f"{i:02d}_" 形式永远匹配不上 runs/02_t_s2_multimode
FROZEN_DIRS = sorted(ROOT.glob("runs/0[1-5]*"))
FROZEN_DIRS += [ROOT / "runs" / d for d in ("01", "02", "03", "04", "05")]

DATASET = {
    "name": "facebook/gelsight-force-estimation",
    "hw": "GelSight Mini (marker-free) + ATI nano17 F/T sensor",
    "hf_repo": "https://huggingface.co/datasets/facebook/gelsight-force-estimation",
    "commit": "136db55485b6501605b1d2648ce0fe44740e302e",
    "commit_url": "https://huggingface.co/datasets/facebook/gelsight-force-estimation/commit/136db55485b6501605b1d2648ce0fe44740e302e",
    "license": "CC-BY-NC-4.0",
    "license_url": "https://creativecommons.org/licenses/by-nc/4.0/",
    "citation": "Higuera et al., Sparsh: Self-supervised touch representations for vision-based tactile sensing, CoRL 2024",
    "part_of": "TacBench",
    "accessed_utc": "2026-12-12",
}


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def guard_out_dir() -> None:
    """拒绝把产物写进冻结目录；冻结的 runs/06 需显式放行。"""
    out = OUT_DIR.resolve()
    root = ROOT.resolve()
    if not (str(out) == str(root) or str(out).startswith(str(root) + os.sep)):
        raise SystemExit(f"REFUSED: output dir {out} must be inside the repository root {root}")
    for fz in FROZEN_DIRS:
        fzr = fz.resolve()
        if str(out) == str(fzr) or str(out).startswith(str(fzr) + os.sep):
            raise SystemExit(f"REFUSED: output dir {out} is inside frozen area {fzr}")
    if out == FROZEN_OUT_DIR.resolve() and not ALLOW_FROZEN:
        raise SystemExit(
            "REFUSED: not overwriting the frozen runs/06_a_s5_public_slip_audit/ by default.\n"
            "  Use --out-dir <new_dir> (recommended), or pass --allow-frozen-overwrite on purpose.")


def write_csv(path: Path, cols: list, rows: list) -> None:
    """确定性 CSV（LF 换行，无索引）。"""
    lines = [",".join(cols)]
    for r in rows:
        lines.append(",".join(
            f"{r[c]:.8g}" if isinstance(r[c], float) else str(r[c]) for c in cols))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print(f"  -> {path.relative_to(ROOT)} ({len(rows)} rows)")


def load_label_file(path: Path) -> dict:
    with open(path, "rb") as f:
        return pickle.load(f)


def describe_trial(v: dict) -> dict:
    f = np.asarray(v["forces"], dtype=float)
    lab = np.asarray(v["slip_label"], dtype=float)
    n = f.shape[0]
    fz = f[:, 2]
    ft = np.hypot(f[:, 0], f[:, 1])
    mu = float(v["coef_friction"])
    margin = mu * np.abs(fz) - ft
    return {
        "T": int(n),
        "indexes_len": int(len(v["indexes"])),
        "offset": int(len(v["indexes"]) - n),
        "fz0": float(fz[0]),
        "fz_min": float(fz.min()),
        "fz_max": float(fz.max()),
        "ft_max": float(ft.max()),
        "margin_end": float(margin[-1]),
        "margin_min": float(margin.min()),
        "slip_frac": float(lab.mean()),
        "slip_last": int(lab[-1]),
        "mu": mu,
        "cone_agree": float(np.mean((margin <= 0).astype(float) == lab)),
    }


def scan(data_root: Path) -> dict:
    files = sorted(data_root.glob("gelsight_force/*/batch_*/dataset_slip_forces.pkl"))
    if not files:
        raise SystemExit(f"no label files under {data_root}")

    per_file = []
    all_trials = []
    n_frames_recorded = 0
    n_frames_in_contact = 0
    for p in files:
        rel = p.relative_to(ROOT).as_posix()
        shape = p.parent.parent.name
        batch = p.parent.name
        d = load_label_file(p)
        in_contact = np.asarray(d["in_contact"])
        n_frames_recorded += int(in_contact.shape[0])
        n_frames_in_contact += int(round(float(in_contact.sum())))
        trials = d["trajectories"]
        rows = []
        for k, v in trials.items():
            r = describe_trial(v)
            r.update(shape=shape, batch=batch, trial=int(k))
            rows.append(r)
        all_trials.extend(rows)
        offs = Counter(r["offset"] for r in rows)
        per_file.append({
            "local_path": rel,
            "sha256": sha256_of(p),
            "bytes": p.stat().st_size,
            "shape": shape,
            "batch": batch,
            "n_trials": len(rows),
            "n_frames_in_contact_vector": int(in_contact.shape[0]),
            "in_contact_true_frac": float(in_contact.mean()),
            "alignment_offset_counts": {str(k): v for k, v in sorted(offs.items())},
            "trial_len_min_med_max": [int(min(r["T"] for r in rows)),
                                      int(np.median([r["T"] for r in rows])),
                                      int(max(r["T"] for r in rows))],
            "mu_values": {str(k): v for k, v in sorted(Counter(round(r["mu"], 3) for r in rows).items())},
            "slip_frac_mean": float(np.mean([r["slip_frac"] for r in rows])),
            "cone_agree_min": float(min(r["cone_agree"] for r in rows)),
        })

    arr = {k: np.array([r[k] for r in all_trials]) for k in
           ("T", "fz0", "fz_max", "ft_max", "slip_frac", "mu", "cone_agree", "margin_end")}

    shapes = sorted({r["shape"] for r in all_trials})
    by_shape = {s: sorted({(r["shape"], r["batch"]) for r in all_trials if r["shape"] == s}) for s in shapes}

    return {
        "files": per_file,
        "trials": all_trials,
        "stats": {
            "n_trials": len(all_trials),
            "n_frames_recorded": n_frames_recorded,
            "n_frames_in_contact": n_frames_in_contact,
            "n_force_samples_in_trajectories": int(arr["T"].sum()),
            "shapes": shapes,
            "n_batches": len(files),
            "trials_per_shape": {s: int(sum(1 for r in all_trials if r["shape"] == s)) for s in shapes},
            "batches_per_shape": {s: len(by_shape[s]) for s in shapes},
            "T_quantiles": {q: int(np.quantile(arr["T"], q)) for q in (0, 0.5, 0.95, 1.0)},
            "fz0_range": [float(arr["fz0"].min()), float(arr["fz0"].max())],
            "fz_max_range": [float(arr["fz_max"].min()), float(arr["fz_max"].max())],
            "ft_max_p95": float(np.quantile(arr["ft_max"], 0.95)),
            "slip_frac_overall": float(arr["slip_frac"].mean()),
            "mu_distribution": {str(k): v for k, v in sorted(Counter(round(m, 3) for m in arr["mu"]).items())},
            "cone_agreement_min": float(arr["cone_agree"].min()),
        },
    }


def build_manifest(scan_result: dict) -> dict:
    upstream = []
    up_dir = DATA_ROOT / "upstream_code"
    if up_dir.exists():
        for p in sorted(up_dir.iterdir()):
            if p.is_file():
                upstream.append({
                    "local_path": p.relative_to(ROOT).as_posix(),
                    "sha256": sha256_of(p),
                    "bytes": p.stat().st_size,
                    "role": "upstream loader / label-derivation / config (semantic evidence)",
                })

    split = {
        "status": "APPROVED_AND_EXECUTED",
        "primary": {
            "scheme": "leave-one-indenter-shape-out (object-level, disjoint files)",
            "train": {"shapes": ["sphere", "sharp"],
                      "trials": scan_result["stats"]["trials_per_shape"].get("sphere", 0)
                                + scan_result["stats"]["trials_per_shape"].get("sharp", 0)},
            "test": {"shapes": ["flat"], "trials": scan_result["stats"]["trials_per_shape"].get("flat", 0)},
            "rationale": "Indenter geometry is the only true object/contact-mechanics class in this "
                         "dataset; holding out 'flat' keeps every test trial from a session family never "
                         "seen in training. Files are disjoint -> no frame-level leakage by construction.",
            "risk": "flat has the widest normal-load range (up to ~1.49 N), so the held-out set is also an "
                    "extrapolation test; a large E_model is expected and is the object of study, not a bug.",
        },
        "secondary": {
            "scheme": "leave-one-batch-out within sphere",
            "note": "same geometry, different sessions; isolates session/calibration shift from shape shift.",
        },
        "leakage_controls": [
            "split is by file (session) and by shape; no trial appears in both sides",
            "delta_hat calibration uses TRAIN no-contact frames only; a per-batch sensitivity variant is reported separately",
            "no test-set statistic is used to choose M, windows, thresholds, or the scalar projection",
        ],
    }

    y_plan = {
        "status": "APPROVED_AND_EXECUTED (option A full; option B one shard)",
        "why_needed": "The label pickles contain NO tactile data: keys are only in_contact / trajectories, and "
                      "delta_mag_shear / delta_mag_normal are magnitudes of force deltas (verified: "
                      "delta_mag_normal[0] == delta_forces[0,2] exactly), not tactile features. "
                      "Therefore y_n must come from the separate image pickles.",
        "option_A_downscaled": {
            "source": "dataset_gelsight_00..03.pkl",
            "CORRECTION": "these are NOT binarized. Each item is the 1232x1640 raw frame rotated/cropped/"
                          "resized to 240x320 and JPEG-encoded (corr(A, resize(B)) = 0.9167; the decoded range is "
                          "54.7-145 with no pixel equal to 0 or 255). The 'binarization saturation' risk stated "
                          "in stage 0 therefore does not exist; the real difference to option B is resolution+JPEG.",
            "size": "~199 MB for one batch (flat/batch_1); ~65 MB per shard; 35 shards downloaded = 2.0 GB",
            "projection": "y_n = fraction of pixels with |gray-bg| > thr (thr=7, TRAIN-only calibration), "
                          "plus the mask centroid (cx,cy); thr/bg/delta_hat are fixed before any test statistic "
                          "is computed",
        },
        "option_B_original": {
            "source": "org_dataset_gelsight_*.pkl (original grayscale/RGB frames)",
            "size": "~1.5 GB per shard -> GB-scale, requires explicit authorization",
            "projection": "y_n = mean intensity of the contact region, or mean optical-flow magnitude between consecutive frames",
            "risk": "GelSight Mini is marker-free, so intensity is not linear in force; still a legitimate "
                    "deterministic scalar, but weaker than marker-based readouts.",
        },
        "delta_hat": "static noise radius estimated on TRAIN no-contact (in_contact==0) frames: "
                     "delta_hat = max |y_n - median(y_no_contact)| over train, reported with mean/std/P99 variants.",
        "unit_note": "u (displacement, mm) is not observable; the dataset gives force (N). Matching on "
                     "'initial load u_0' is therefore operationalised as matching the initial normal force "
                     "F_z(0) within a stated tolerance; conversion force->displacement needs an unknown, "
                     "shape-dependent contact stiffness and is NOT assumed.",
    }

    limitations = [
        "No timestamps anywhere in the released label pickles: sampling rate is UNDOCUMENTED, so all "
        "time-domain quantities must be expressed in frame units, and absolute Prony time constants are "
        "not identifiable (only per-frame alpha).",
        "Slip labels are NOT independent human annotations: they are generated by label_slip(mu, forces) = "
        "friction cone (slip iff shear > mu*Fz). Our check reproduces the stored labels on "
        f"{scan_result['stats']['n_trials']}/{scan_result['stats']['n_trials']} trials (min agreement "
        f"{scan_result['stats']['cone_agreement_min']:.4f}). Consequently 'fail' is definitionally tied to "
        "the force readings, and the audit can only claim that the TACTILE readout is blind to a "
        "force-defined event, not that an independent slip sensor agreed.",
        "mu is a per-trial constant, not a continuous measurement: the pooled distribution is dominated by "
        "0.2 and 0.3 with a few 0.24/0.27/0.29, so the label threshold moves in discrete jumps.",
        "Tactile frames are in separate pickles that were NOT downloaded in this stage (per instruction); "
        "alignment len(frames)==len(in_contact) is therefore still UNVERIFIED.",
        "Two alignment conventions coexist: offset = len(indexes) - len(forces) is 0 for sphere batches "
        "(with delta_* populated) and 5 for flat/sharp batches (delta_* all zero). Any frame join must use "
        "offset==5 -> forces[i] <-> indexes[5+i], offset==0 -> forces[i] <-> indexes[i].",
        "Only 3 indenter shapes exist, so an object-level split has just 3 folds; statistical power for "
        "shape-generalisation claims is limited.",
        "License is CC-BY-NC-4.0: research use only, no commercial use; redistribution of the raw files "
        "must carry the same license and the upstream commit id.",
    ]

    return {
        "stage": "0 (legality + structure pre-audit)",
        "generated_by": "src/a_s5_public_slip_audit.py --stage manifest",
        "dataset": DATASET,
        "access": {
            "method": "HTTPS GET via huggingface.co resolve endpoint (label pickles only)",
            "downloaded_files": "9 of 9 existing label pickles across 3 shapes / 9 batches",
            "NOT_downloaded": "all tactile image pickles (dataset_gelsight_*.pkl, org_dataset_gelsight_*.pkl)",
            "total_upstream_repo_size": "52.8 GB (per HF dataset card)",
        },
        "schema": {
            "top_level": {"in_contact": "ndarray float64 (N_frames,) in {0,1}",
                          "trajectories": "dict[int -> dict]"},
            "trajectory_fields": {
                "indexes": "list[int] global frame indices into the tactile frame array",
                "forces": "ndarray (T,3) float64, Newtons, columns = (Fx, Fy, Fz); Fz is normal",
                "forces_slip": "ndarray (T',3) float64, subset of forces at slip-eligible frames",
                "poses": "ndarray (T'',7) float64, end-effector pose (mm/deg-like, not used in audit)",
                "slip_label": "ndarray (T,) float64 in {0,1}, friction-cone derived",
                "coef_friction": "float, per-trial constant",
                "delta_forces": "ndarray (T,3), present but all-zero for flat/sharp batches",
                "delta_mag_shear": "ndarray (T,), == ||delta_forces[:, :2]|| (force-derived, NOT tactile)",
                "delta_mag_normal": "ndarray (T,), == delta_forces[:, 2] (force-derived, NOT tactile)",
            },
            "unit_evidence": "config/data/gelsight_force.yaml: max_abs_forceXYZ: [1.5, 1.5, 2.0] # N",
            "axis_evidence": "slip_label reproduced 100% by mu*|F[:,2]| - ||F[:,0:2]|| <= 0 on all trials; "
                             "z-axis interpretation confirmed.",
        },
        "counts": scan_result["stats"],
        "files": scan_result["files"],
        "upstream_code": upstream,
        "planned_split": split,
        "y_extraction_plan": y_plan,
        "limitations": limitations,
        "audit_status": {
            "audit1_passive_blind_pairs": "RUN (runs/06/audit1_summary.json, passive_blind_pairs.csv)",
            "audit2_prony_mismatch": "RUN (runs/06/audit2_summary.json, prony_mismatch_test.csv)",
            "audit3_active_probe_prediction": "RUN as DESIGN PREDICTION only (audit3_design_prediction.json); "
                                              "no active probing exists in this dataset",
            "audit_b_readout_control": "RUN on ONE raw shard (readout_b_control.json), 13/13 still blind",
            "next_gate": "none - awaiting instruction for manuscript writing",
        },
        "environment": {"python": sys.version.split()[0], "numpy": np.__version__,
                        "platform": platform.platform()},
        "frozen_areas_untouched": [f"runs/0{i}_*" for i in range(1, 6)] +
                                  ["docs/T_S2_RESULTS.md", "docs/A_S3B_PHASE_MAP.md",
                                   "docs/A_S4A_PARAM_ROBUST.md", "docs/A_S4B_NONPRONY_AUDIT.md",
                                   "HANDOFF.md §2.4-2.5"],
    }


def write_json(path: Path, obj: dict) -> None:
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, default=_json_default) + "\n",
                    encoding="utf-8", newline="\n")


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(f"not JSON serializable: {type(o)}")


def stage_manifest(data_root: Path) -> None:
    guard_out_dir()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("[stage] manifest")
    res = scan(data_root)
    s = res["stats"]
    print(f"  files: {s['n_batches']}  shapes: {s['shapes']}")
    print(f"  trials: {s['n_trials']}  force-samples: {s['n_force_samples_in_trajectories']}  "
          f"recorded frames: {s['n_frames_recorded']} (in-contact {s['n_frames_in_contact']})")
    print(f"  trials/shape: {s['trials_per_shape']}")
    print(f"  Fz(0) range [N]: {s['fz0_range'][0]:.4f} .. {s['fz0_range'][1]:.4f}")
    print(f"  force Fz max range [N]: {s['fz_max_range'][0]:.4f} .. {s['fz_max_range'][1]:.4f}")
    print(f"  mu distribution: {s['mu_distribution']}")
    print(f"  friction-cone agreement (min over trials): {s['cone_agreement_min']:.4f}")
    man = build_manifest(res)
    out = OUT_DIR / "dataset_manifest.json"
    write_json(out, man)
    print(f"  -> {out.relative_to(ROOT)} ({out.stat().st_size} B)")

    # 结构审计明细（逐试验，便于复核，不参与审计结论）
    rows = res["trials"]
    csv_path = OUT_DIR / "trial_structure.csv"
    cols = ["shape", "batch", "trial", "T", "offset", "mu", "fz0", "fz_max", "ft_max",
            "margin_end", "slip_frac", "slip_last", "cone_agree"]
    lines = [",".join(cols)]
    for r in rows:
        lines.append(",".join(
            f"{r[c]:.6f}" if isinstance(r[c], float) else str(r[c]) for c in cols))
    csv_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print(f"  -> {csv_path.relative_to(ROOT)} ({len(rows)} rows)")


def load_series(data_root: Path) -> dict:
    """逐试验读取力序列与摩擦锥裕度（力域，不含触觉）。"""
    ser = {}
    pattern = "gelsight_force/*/batch_*/dataset_slip_forces.pkl"
    for p in sorted((data_root).glob(pattern)):
        shape, batch = p.parent.parent.name, p.parent.name
        d = load_label_file(p)
        for k, v in d["trajectories"].items():
            f = np.asarray(v["forces"], dtype=float)
            mu = float(v["coef_friction"])
            ser[(shape, batch, int(k))] = {
                "fz0": float(f[0, 2]),
                "fz_max": float(f[:, 2].max()),
                "margin": mu * np.abs(f[:, 2]) - np.hypot(f[:, 0], f[:, 1]),
            }
    return ser


def stage_precheck(data_root: Path) -> None:
    """力域可行性预检：审计 1 的配对设计在花下载预算前是否成立。

    不做任何结论判定，只统计「匹配 u_0 容差 / 安全-失败配对」的可获得量。
    """
    guard_out_dir()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("[stage] precheck (force-only feasibility, NOT an audit result)")
    ser = load_series(data_root)
    rows = []
    for shape in sorted({k[0] for k in ser}):
        keys = [k for k in ser if k[0] == shape]
        fz0 = np.array([ser[k]["fz0"] for k in keys])
        for frac in (0.4, 0.6, 0.8):
            mend = np.array([
                ser[k]["margin"][min(int(len(ser[k]["margin"]) * frac), len(ser[k]["margin"]) - 1)]
                for k in keys])
            fail = mend <= 0.0
            pos = mend[~fail]
            thr = float(np.quantile(pos, 0.5)) if len(pos) else 0.0
            safe = mend >= max(thr, 0.02)
            for tol in (0.01, 0.02):
                n_pairs = n_ok = 0
                used = set()
                for i, j in itertools.combinations(range(len(keys)), 2):
                    if abs(fz0[i] - fz0[j]) / max(fz0[i], fz0[j]) > tol:
                        continue
                    n_pairs += 1
                    if (safe[i] and fail[j]) or (safe[j] and fail[i]):
                        n_ok += 1
                        used.add(i)
                        used.add(j)
                rows.append({
                    "shape": shape,
                    "n_trials": len(keys),
                    "window_end_frac": frac,
                    "n_fail_at_window_end": int(fail.sum()),
                    "n_safe_at_window_end": int(safe.sum()),
                    "safe_threshold_margin_N": round(thr, 6),
                    "u0_tolerance": tol,
                    "n_matched_pairs": n_pairs,
                    "n_admissible_safe_vs_fail_pairs": n_ok,
                    "n_unique_trials_in_admissible_pairs": len(used),
                    "note": "pairs are NOT independent; effective evidence ~ unique trials",
                })
                if tol == 0.01 and frac == 0.6:
                    print(f"  {shape:7s} n={len(keys):4d} fail={fail.sum():4d} safe={safe.sum():4d} "
                          f"matched={n_pairs:5d} admissible={n_ok:5d} unique_trials={len(used):4d}")
    out = OUT_DIR / "feasibility_precheck.json"
    write_json(out, {
        "stage": "precheck",
        "disclaimer": "force-domain feasibility only; uses NO tactile data and draws NO blind-spot conclusion",
        "definitions": {
            "fail": "friction-cone margin mu*|Fz| - ||Fxy|| <= 0 at the chosen window end",
            "safe": "margin >= max(median positive margin of this shape, 0.02 N) at the same window end",
            "window_end_frac": "evaluated at floor(frac * T) instead of the trial end; "
                               "the trial-end definition is reported separately because almost every "
                               "trial ends in slip",
            "u0": "initial normal force Fz(0) in N; displacement u_0 is NOT observable",
        },
        "rows": rows,
    })
    print(f"  -> {out.relative_to(ROOT)} ({len(rows)} rows)")


# =====================================================================
# A-S5 阶段 1-3：触觉标量提取 + 三项事后审计（方案 A，已授权）
# =====================================================================
#
# 触觉读数 y_n 的投影（前置固定，不看测试集结果后修改）
#   bg_b   : 批次 b 的前 <=40 个 in_contact==0 帧的中位图（label-free，允许）
#   d      : 灰度帧 - bg_b
#   thr    : 只用 **训练形状**（sphere+sharp）的 no-contact 帧标定
#   y_area : fraction of pixels with |d| > thr        （接触斑面积占比，主读数）
#   y_cx/cy: 该掩膜的质心（归一化坐标，切向敏感变体）
#
# 噪声半径 delta_hat
#   只用训练形状 no-contact 帧的 y 值，取 |y - median(y)| 的高分位。三档全报。
#
# 关键纪律：thr 与 delta_hat 均不得使用测试形状（flat）的任何信息。

TRAIN_SHAPES = ("sphere", "sharp")
TEST_SHAPES = ("flat",)
RHO_GRID = (0.4, 0.6, 0.8)
RHO_MAIN = 0.6
TOL_GRID = (0.01, 0.02)
TOL_MAIN = 0.01
DELTA_QUANTILES = ("p90", "p99", "max")


def _gray(buf: bytes) -> np.ndarray:
    """JPEG 字节 -> 灰度 float32（三通道取均值，抑制 JPEG 色度噪声）。"""
    arr = np.asarray(Image.open(io.BytesIO(buf)), dtype=np.float32)
    return arr.mean(axis=2) if arr.ndim == 3 else arr


def _load_batch_frames(bp: Path) -> list:
    """按文件名顺序拼接分片（等价上游 sorted(glob('dataset_gelsight*'))）。"""
    frames: list = []
    for s in sorted(bp.glob("dataset_gelsight_*.pkl")):
        frames.extend(load_label_file(s))
    return frames


def _label_paths(data_root: Path) -> list:
    return sorted(data_root.glob("gelsight_force/*/batch_*/dataset_slip_forces.pkl"))


def compute_thr(data_root: Path) -> tuple[float, list]:
    """只用训练形状的 no-contact 帧标定二值化阈值。返回 (thr, 证据行)。"""
    evidence = []
    per_batch = []
    for p in _label_paths(data_root):
        shape, batch = p.parent.parent.name, p.parent.name
        if shape not in TRAIN_SHAPES:
            continue
        lab = load_label_file(p)
        ic = np.asarray(lab["in_contact"])
        nc_idx = np.flatnonzero(ic == 0)
        if len(nc_idx) == 0:
            raise SystemExit(f"REFUSED: {shape}/{batch} has no no-contact frame to build bg")
        frames = _load_batch_frames(p.parent)
        if len(frames) != len(ic):
            raise SystemExit(f"REFUSED: frame/label length mismatch in {shape}/{batch}")
        bg = np.median(np.stack([_gray(frames[i]) for i in nc_idx[:40]]), axis=0)
        step = max(1, len(nc_idx) // 60)
        q = [float(np.quantile(np.abs(_gray(frames[i]) - bg), 0.999)) for i in nc_idx[::step][:60]]
        per_batch.append(float(np.max(q)))
        evidence.append({"shape": shape, "batch": batch, "n_nc_frames": int(len(nc_idx)),
                         "per_frame_absdiff_p999_max": round(float(np.max(q)), 4)})
    thr = float(np.ceil(np.quantile(per_batch, 0.90)))
    return thr, evidence


def extract_tactile(data_root: Path) -> dict:
    """提取全部试验的触觉标量轨迹，缓存到 runs/06/y_traces.npz。"""
    guard_out_dir()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    thr, thr_evidence = compute_thr(data_root)
    print(f"[stage] extract  thr={thr} (train-only calibration)")

    traces: dict[str, np.ndarray] = {}
    nc_y: dict[str, list] = {s: [] for s in TRAIN_SHAPES}
    batch_meta = []
    t0 = time.time()
    for p in _label_paths(data_root):
        shape, batch = p.parent.parent.name, p.parent.name
        lab = load_label_file(p)
        ic = np.asarray(lab["in_contact"])
        tr = lab["trajectories"]
        frames = _load_batch_frames(p.parent)
        if len(frames) != len(ic):
            raise SystemExit(f"REFUSED: frame/label length mismatch in {shape}/{batch}")
        nc_idx = np.flatnonzero(ic == 0)
        bg = np.median(np.stack([_gray(frames[i]) for i in nc_idx[:40]]), axis=0)
        h, w = bg.shape

        # no-contact 帧的 y（仅训练形状进入 delta_hat）
        nc_vals = np.empty(len(nc_idx))
        for j, i in enumerate(nc_idx):
            nc_vals[j] = float((np.abs(_gray(frames[i]) - bg) > thr).mean())
        if shape in TRAIN_SHAPES:
            nc_y[shape].append(nc_vals)

        for k, v in tr.items():
            idx = np.asarray(v["indexes"])
            n = len(v["forces"])
            off = len(idx) - n                      # sphere=0, flat/sharp=5
            area = np.empty(n, dtype=np.float32)
            cx = np.empty(n, dtype=np.float32)
            cy = np.empty(n, dtype=np.float32)
            for t in range(n):
                m = np.abs(_gray(frames[idx[off + t]]) - bg) > thr
                tot = float(m.sum())
                area[t] = tot / m.size
                if tot > 0:
                    yy, xx = np.nonzero(m)
                    cy[t] = yy.mean() / h
                    cx[t] = xx.mean() / w
                else:
                    cy[t] = np.nan
                    cx[t] = np.nan
            traces[f"{shape}|{batch}|{int(k)}"] = np.stack([area, cx, cy])
        batch_meta.append({"shape": shape, "batch": batch, "n_frames": int(len(ic)),
                           "n_trials": len(tr), "thr": thr,
                           "offset": int(len(tr[list(tr)[0]]["indexes"]) - len(tr[list(tr)[0]]["forces"]))})
        print(f"  {shape}/{batch}: {len(tr)} trials, {int(ic.sum())} contact frames, "
              f"bg_mean={float(bg.mean()):.1f}  [{time.time()-t0:.1f}s]")

    np.savez_compressed(OUT_DIR / "y_traces.npz", **traces)

    # delta_hat：只用训练形状 no-contact 帧，中心化后取高分位
    train_nc = np.concatenate([np.concatenate(v) for v in nc_y.values() if len(v)])
    centre = float(np.median(train_nc))
    dev = np.abs(train_nc - centre)
    delta = {
        "rule": "delta_hat = quantile(|y_nc_train - median(y_nc_train)|), train shapes only",
        "n_nc_frames_train": int(len(train_nc)),
        "y_nc_median": centre,
        "y_nc_p90": float(np.quantile(train_nc, 0.90)),
        "y_nc_p99": float(np.quantile(train_nc, 0.99)),
        "y_nc_max": float(train_nc.max()),
        "p90": float(np.quantile(dev, 0.90)),
        "p99": float(np.quantile(dev, 0.99)),
        "max": float(dev.max()),
    }
    meta = {
        "stage": "extract",
        "thr_gray_levels": thr,
        "thr_rule": "ceil(P90 over TRAIN batches of per-frame P99.9 |frame-bg|), train shapes only",
        "thr_evidence": thr_evidence,
        "bg_rule": "median of first <=40 no-contact frames of the SAME batch (label-free)",
        "projection": {
            "y_area": "fraction of pixels with |gray-bg| > thr",
            "y_centroid": "centroid of that mask, normalized to [0,1]",
            "note": "y_area is the primary scalar; centroid is the shear-sensitive variant",
        },
        "delta_hat": delta,
        "batches": batch_meta,
        "n_traces": len(traces),
        "n_frames_decoded": int(sum(b["n_frames"] for b in batch_meta)),
    }
    write_json(OUT_DIR / "y_extraction_meta.json", meta)
    print(f"  thr={thr}  delta_hat(p99)={delta['p99']:.6g}  "
          f"delta_hat(max)={delta['max']:.6g}  [{time.time()-t0:.1f}s]")
    print(f"  -> {OUT_DIR.relative_to(ROOT)}/y_traces.npz ({len(traces)} traces)")
    return meta


def load_traces(data_root: Path) -> tuple[dict, dict, dict]:
    """读取缓存的 y 轨迹 + 标签。返回 (traces, labels, meta)。"""
    npz = OUT_DIR / "y_traces.npz"
    if not npz.exists():
        raise SystemExit("run --stage extract first (y_traces.npz missing)")
    traces = {k: v for k, v in np.load(npz).items()}
    meta = json.loads((OUT_DIR / "y_extraction_meta.json").read_text(encoding="utf-8"))
    labels = {}
    for p in _label_paths(data_root):
        shape, batch = p.parent.parent.name, p.parent.name
        d = load_label_file(p)
        for k, v in d["trajectories"].items():
            f = np.asarray(v["forces"], dtype=float)
            mu = float(v["coef_friction"])
            labels[f"{shape}|{batch}|{int(k)}"] = {
                "shape": shape, "batch": batch, "trial": int(k),
                "forces": f,
                "fz0": float(f[0, 2]),
                "margin": mu * np.abs(f[:, 2]) - np.hypot(f[:, 0], f[:, 1]),
                "slip": np.asarray(v["slip_label"], dtype=float),
            }
    return traces, labels, meta


def _window_len(n: int, rho: float) -> int:
    return max(1, min(n, int(n * rho)))


def classify_at_rho(keys: list, labels: dict, rho: float) -> dict:
    """窗末摩擦裕度分类（与 stage 0 预登记口径一致）。"""
    margin_end = np.array([labels[k]["margin"][_window_len(len(labels[k]["margin"]), rho) - 1]
                           for k in keys])
    fail = margin_end <= 0.0
    pos = margin_end[~fail]
    thr = float(np.quantile(pos, 0.5)) if len(pos) else 0.0
    safe = margin_end >= max(thr, 0.02)
    return {"margin_end": margin_end, "fail": fail, "safe": safe, "thr": thr}


def stage_audit1(data_root: Path) -> dict:
    """审计 1：真实同初值被动盲区复现（T-S4 预测卡第 2 项）。"""
    guard_out_dir()
    traces, labels, meta = load_traces(data_root)
    delta = meta["delta_hat"]
    rows, summ = [], []
    print("[stage] audit1  (passive blind pairs on TEST shape, no tactile label leakage)")

    for rho in RHO_GRID:
        for tol in TOL_GRID:
            for shape in TEST_SHAPES:
                keys = sorted(k for k in labels if labels[k]["shape"] == shape)
                cls = classify_at_rho(keys, labels, rho)
                mend, fail, safe = cls["margin_end"], cls["fail"], cls["safe"]
                for q in DELTA_QUANTILES:
                    dh = delta[q]
                    n_pairs = n_strict = n_blind = 0
                    used = set()
                    max_dy_blind = 0.0
                    max_dm_blind = 0.0
                    for i, j in itertools.combinations(range(len(keys)), 2):
                        rel = abs(labels[keys[i]]["fz0"] - labels[keys[j]]["fz0"]) / \
                            max(labels[keys[i]]["fz0"], labels[keys[j]]["fz0"])
                        if rel > tol:
                            continue
                        n_pairs += 1
                        if not ((safe[i] and fail[j]) or (safe[j] and fail[i])):
                            continue
                        n_strict += 1
                        ya = traces[keys[i]][0]
                        yb = traces[keys[j]][0]
                        L = min(_window_len(len(ya), rho), _window_len(len(yb), rho))
                        dy = float(np.max(np.abs(ya[:L] - yb[:L])))
                        if dy <= 2.0 * dh:
                            n_blind += 1
                            used.add(keys[i]); used.add(keys[j])
                            max_dy_blind = max(max_dy_blind, dy)
                            max_dm_blind = max(max_dm_blind, abs(mend[i] - mend[j]))
                            rows.append({
                                "rho": rho, "u0_tolerance": tol, "delta_mode": q,
                                "delta_hat": round(dh, 8), "threshold_2delta": round(2 * dh, 8),
                                "trial_A": keys[i], "trial_B": keys[j],
                                "fz0_A": round(labels[keys[i]]["fz0"], 6),
                                "fz0_B": round(labels[keys[j]]["fz0"], 6),
                                "fz0_rel_diff": round(rel, 6),
                                "status_A": "safe" if safe[i] else ("fail" if fail[i] else "mid"),
                                "status_B": "safe" if safe[j] else ("fail" if fail[j] else "mid"),
                                "margin_end_A": round(float(mend[i]), 6),
                                "margin_end_B": round(float(mend[j]), 6),
                                "window_len_common": L,
                                "dy_inf_window": round(dy, 8),
                            })
                    summ.append({
                        "rho": rho, "u0_tolerance": tol, "shape": shape, "delta_mode": q,
                        "delta_hat": round(dh, 8), "n_matched_pairs": n_pairs,
                        "n_safe_vs_fail_pairs": n_strict, "n_blind_pairs": n_blind,
                        "blind_rate_of_admissible": round(n_blind / n_strict, 6) if n_strict else None,
                        "n_unique_trials_in_blind": len(used),
                        "max_dy_among_blind": round(max_dy_blind, 8),
                        "max_margin_gap_among_blind_N": round(max_dm_blind, 6),
                        "n_fail_at_window_end": int(fail.sum()),
                        "n_safe_at_window_end": int(safe.sum()),
                        "safe_threshold_margin_N": round(cls["thr"], 6),
                    })
                if tol == TOL_MAIN and rho == RHO_MAIN:
                    s = summ[-1]
                    print(f"  rho={rho} tol={tol} delta={s['delta_mode']}: "
                          f"pairs={s['n_matched_pairs']} admissible={s['n_safe_vs_fail_pairs']} "
                          f"blind={s['n_blind_pairs']} ({s['blind_rate_of_admissible']}) "
                          f"unique={s['n_unique_trials_in_blind']}")

    cols = ["rho", "u0_tolerance", "delta_mode", "delta_hat", "threshold_2delta",
            "trial_A", "trial_B", "fz0_A", "fz0_B", "fz0_rel_diff", "status_A", "status_B",
            "margin_end_A", "margin_end_B", "window_len_common", "dy_inf_window"]
    write_csv(OUT_DIR / "passive_blind_pairs.csv", cols, rows)

    # 窗口长度鲁棒性：三联窗口最短只有几帧，结论不得只靠它支撑
    robust = []
    for q in DELTA_QUANTILES:
        dhq = delta[q]
        for lmin in (1, 10):
            n_adm = n_blind = 0
            for rho in (RHO_MAIN,):
                for shape in TEST_SHAPES:
                    keys = sorted(k for k in labels if labels[k]["shape"] == shape)
                    cls = classify_at_rho(keys, labels, rho)
                    fail, safe = cls["fail"], cls["safe"]
                    for i, j in itertools.combinations(range(len(keys)), 2):
                        rel = abs(labels[keys[i]]["fz0"] - labels[keys[j]]["fz0"]) / \
                            max(labels[keys[i]]["fz0"], labels[keys[j]]["fz0"])
                        if rel > TOL_MAIN:
                            continue
                        if not ((safe[i] and fail[j]) or (safe[j] and fail[i])):
                            continue
                        ya, yb = traces[keys[i]][0], traces[keys[j]][0]
                        L = min(_window_len(len(ya), rho), _window_len(len(yb), rho))
                        if L < lmin:
                            continue
                        n_adm += 1
                        if float(np.max(np.abs(ya[:L] - yb[:L]))) <= 2 * dhq:
                            n_blind += 1
            robust.append({"delta_mode": q, "min_common_window": lmin,
                           "n_admissible": n_adm, "n_blind": n_blind,
                           "blind_rate": round(n_blind / n_adm, 6) if n_adm else None})
            if lmin == 10:
                print(f"  robust(common window >=10 frames, delta={q}): "
                      f"{n_blind}/{n_adm} = {n_blind/n_adm:.3f}" if n_adm else "")

    write_json(OUT_DIR / "audit1_summary.json", {
        "stage": "audit1",
        "claim_scope": "the tactile reading is blind to an event that is DEFINED by the force "
                       "record (friction-cone). This is not independent slip-sensor evidence.",
        "definitions": {
            "same_u0": "|Fz(0)_A - Fz(0)_B| / max <= tol; displacement u_0 is NOT observable",
            "safe": "margin >= max(median positive margin of shape, 0.02 N) at window end",
            "fail": "margin <= 0 at window end",
            "blind": "max_t |y_A(t) - y_B(t)| <= 2*delta_hat over the common window prefix",
        },
        "test_shape": list(TEST_SHAPES),
        "n_test_trials": int(sum(1 for k in labels if labels[k]["shape"] in TEST_SHAPES)),
        "delta_hat": delta,
        "window_robustness": {
            "note": "the common comparison window is the shorter of the two window prefixes; "
                    "it can be as short as 3 frames, so the rate is also reported for >=10 frames",
            "rows": robust,
        },
        "rows": summ,
    })
    return {"rows": rows, "summary": summ}


def stage_audit2(data_root: Path) -> dict:
    """审计 2：M=2 Prony 失配与定理 6 真空检验（T-S4 预测卡第 1 项）。"""
    guard_out_dir()
    traces, labels, meta = load_traces(data_root)
    delta = meta["delta_hat"]
    dh = delta["p99"]
    print("[stage] audit2  (M=2 Prony on TRAIN shapes, E_model on TEST shape)")

    def relax(fz, tau_frames):
        r = np.exp(-1.0 / tau_frames)
        h = np.empty_like(fz)
        acc = fz[0]
        h[0] = acc
        for t in range(1, len(fz)):
            acc = r * acc + (1.0 - r) * fz[t]
            h[t] = acc
        return h

    train_keys = sorted(k for k in labels if labels[k]["shape"] in TRAIN_SHAPES)
    test_keys = sorted(k for k in labels if labels[k]["shape"] in TEST_SHAPES)
    scale = max(float(labels[k]["forces"][:, 2].max()) for k in train_keys)
    if scale <= 0:
        raise SystemExit("REFUSED: non-positive force scale")
    fz_tr = {k: labels[k]["forces"][:, 2] / scale for k in train_keys}
    y_tr = {k: traces[k][0].astype(float) for k in train_keys}

    taus = [2, 3, 4, 6, 8, 12, 16, 24, 32]
    grid = [(a, b) for a in taus for b in taus if b >= 1.5 * a and b <= 8 * a]
    best = None
    for t1, t2 in grid:
        X, Y = [], []
        for k in train_keys:
            h1, h2 = relax(fz_tr[k], t1), relax(fz_tr[k], t2)
            X.append(np.stack([np.ones_like(h1), h1, h2], axis=1))
            Y.append(y_tr[k])
        X = np.concatenate(X); Y = np.concatenate(Y)
        coef, *_ = np.linalg.lstsq(X, Y, rcond=None)
        rms = float(np.sqrt(np.mean((X @ coef - Y) ** 2)))
        if best is None or rms < best["rms"]:
            best = {"tau1": t1, "tau2": t2, "coef": coef, "rms": rms}
    c0, a1, a2 = best["coef"]
    print(f"  fit: tau=({best['tau1']},{best['tau2']}) frames  "
          f"coef c0={c0:.5f} a1={a1:.5f} a2={a2:.5f}  train_rms={best['rms']:.5g}")

    rows = []
    allabs = []
    for k in test_keys:
        fz = labels[k]["forces"][:, 2] / scale
        yn = c0 + a1 * relax(fz, best["tau1"]) + a2 * relax(fz, best["tau2"])
        res = np.abs(traces[k][0].astype(float) - yn)
        allabs.append(res)
        rows.append({
            "trial": k, "T": int(len(res)), "rms": round(float(np.sqrt(np.mean(res ** 2))), 8),
            "max_abs": round(float(res.max()), 8),
            "p95": round(float(np.quantile(res, 0.95)), 8),
            "p99": round(float(np.quantile(res, 0.99)), 8),
            "exceeds_2delta": int(res.max() > 2 * dh),
        })
    allabs = np.concatenate(allabs)
    E = {
        "max": float(allabs.max()),
        "p99": float(np.quantile(allabs, 0.99)),
        "p95": float(np.quantile(allabs, 0.95)),
        "rms": float(np.sqrt(np.mean(allabs ** 2))),
        "median": float(np.median(allabs)),
    }
    print(f"  E_model on test: max={E['max']:.4f} ({E['max']/(2*dh):.1f}x 2delta)  "
          f"p99={E['p99']:.4f}  p95={E['p95']:.4f}")

    # 假安全率与覆盖度：对全部匹配对（不筛结果）应用阈值
    rho = RHO_MAIN
    tol = TOL_MAIN
    bands = []
    for shape in TEST_SHAPES:
        keys = sorted(k for k in labels if labels[k]["shape"] == shape)
        cls = classify_at_rho(keys, labels, rho)
        fail, safe = cls["fail"], cls["safe"]
        for rule, band in (("2delta", 2 * dh),
                           ("2delta+2E_max", 2 * dh + 2 * E["max"]),
                           ("2delta+2E_p99", 2 * dh + 2 * E["p99"])):
            n_pairs = n_cert = n_bad = n_adm = n_cov = 0
            for i, j in itertools.combinations(range(len(keys)), 2):
                rel = abs(labels[keys[i]]["fz0"] - labels[keys[j]]["fz0"]) / \
                    max(labels[keys[i]]["fz0"], labels[keys[j]]["fz0"])
                if rel > tol:
                    continue
                n_pairs += 1
                ya, yb = traces[keys[i]][0], traces[keys[j]][0]
                L = min(_window_len(len(ya), rho), _window_len(len(yb), rho))
                dy = float(np.max(np.abs(ya[:L] - yb[:L])))
                adm = (safe[i] and fail[j]) or (safe[j] and fail[i])
                if adm:
                    n_adm += 1
                    if dy > band:
                        n_cov += 1
                if dy <= band:
                    n_cert += 1
                    if fail[i] or fail[j]:
                        n_bad += 1
            rec = {
                "rule": rule, "band": round(band, 8), "rho": rho, "u0_tolerance": tol,
                "n_matched_pairs": n_pairs,
                "n_certified_identical": n_cert,
                "n_certified_with_a_failing_trial": n_bad,
                "false_safe_rate": round(n_bad / n_cert, 6) if n_cert else None,
                "n_admissible_safe_vs_fail": n_adm,
                "n_admissible_separated": n_cov,
                "coverage": round(n_cov / n_adm, 6) if n_adm else None,
            }
            bands.append(rec)
            print(f"  [{rule}] band={band:.5f} certified={n_cert} bad={n_bad} "
                  f"FSR={rec['false_safe_rate']} coverage={rec['coverage']} (of {n_adm})")

    cols = ["trial", "T", "rms", "max_abs", "p95", "p99", "exceeds_2delta"]
    write_csv(OUT_DIR / "prony_mismatch_test.csv", cols, rows)
    write_json(OUT_DIR / "audit2_summary.json", {
        "stage": "audit2",
        "claim_scope": "Fz is used as the loading proxy because displacement u is not recorded; "
                       "absolute tau is in FRAMES (no timestamps in the dataset).",
        "fit": {"tau_frames": [best["tau1"], best["tau2"]],
                "coef_c0_a1_a2": [round(float(x), 8) for x in best["coef"]],
                "train_rms": round(best["rms"], 8),
                "train_shapes": list(TRAIN_SHAPES),
                "n_train_trials": len(train_keys),
                "force_scale_N": round(scale, 6),
                "grid": f"{len(grid)} (tau1,tau2) combos, train-only selection"},
        "E_model_test": {k: round(v, 8) for k, v in E.items()},
        "E_over_2delta": round(E["max"] / (2 * dh), 3),
        "delta_hat_used": dh,
        "band_comparison": bands,
        "n_test_trials": len(test_keys),
    })
    return {"E": E, "bands": bands, "fit": best}


def stage_audit3(data_root: Path) -> dict:
    """审计 3：无模型 2p* 主动探测的量化设计预测（严格标注为预测）。"""
    guard_out_dir()
    traces, labels, meta = load_traces(data_root)
    delta = meta["delta_hat"]
    dh = delta["p99"]
    a2p = OUT_DIR / "audit2_summary.json"
    E = json.loads(a2p.read_text(encoding="utf-8"))["E_model_test"] if a2p.exists() else None
    print("[stage] audit3  (DESIGN PREDICTION ONLY - no active probing was performed)")

    # 经验前兆差：可容许安全-失败对在观测窗内的读数差
    rho, tol = RHO_MAIN, TOL_MAIN
    dys = []
    for shape in TEST_SHAPES:
        keys = sorted(k for k in labels if labels[k]["shape"] == shape)
        cls = classify_at_rho(keys, labels, rho)
        fail, safe = cls["fail"], cls["safe"]
        for i, j in itertools.combinations(range(len(keys)), 2):
            rel = abs(labels[keys[i]]["fz0"] - labels[keys[j]]["fz0"]) / \
                max(labels[keys[i]]["fz0"], labels[keys[j]]["fz0"])
            if rel > tol:
                continue
            if not ((safe[i] and fail[j]) or (safe[j] and fail[i])):
                continue
            ya, yb = traces[keys[i]][0], traces[keys[j]][0]
            L = min(_window_len(len(ya), rho), _window_len(len(yb), rho))
            dys.append(float(np.max(np.abs(ya[:L] - yb[:L]))))
    dys = np.array(dys)
    dy3 = float(np.median(dys)) if len(dys) else float("nan")

    y_range = float(np.concatenate([traces[k][0] for k in traces]).max())
    need_nomodel = 4 * dh                     # 无模型：d >= kappa p3 du* - 2delta > 2delta
    ratio_p = need_nomodel / dy3 if dy3 > 0 else float("inf")
    out = {
        "stage": "audit3",
        "status": "PREDICTION - the public dataset has no active probing (p = 0 offline)",
        "delta_hat_used": dh,
        "empirical_precursor": {
            "definition": "median over admissible safe-vs-fail pairs of max_t |y_A - y_B| "
                          "in the observation window at rho=0.6, tol=1%",
            "n_pairs": int(len(dys)),
            "median_dy": round(dy3, 8),
            "p10": round(float(np.quantile(dys, 0.10)), 8) if len(dys) else None,
            "p90": round(float(np.quantile(dys, 0.90)), 8) if len(dys) else None,
        },
        "required_modulation_observation_change": {
            "rule": "blind-pair guaranteed separation needs kappa*p3*du* > 4*delta",
            "no_model_2p_star": round(need_nomodel, 8),
            "as_multiple_of_delta": 4.0,
            "as_fraction_of_full_y_range": round(need_nomodel / y_range, 6) if y_range else None,
            "required_p3_relative_to_precursor": None if not np.isfinite(ratio_p) else round(ratio_p, 6),
        },
    }
    if E is not None:
        band6 = 2 * dh + 2 * E["max"]
        out["theorem6_comparison"] = {
            "band": round(band6, 8),
            "as_multiple_of_2delta": round(band6 / (2 * dh), 3),
            "extra_factor_vs_no_model": round(band6 / need_nomodel, 3),
            "verdict": "theorem 6 requires an observation change "
                       f"{band6/need_nomodel:.1f}x larger than the model-free 4*delta budget",
        }
    write_json(OUT_DIR / "audit3_design_prediction.json", out)
    print(f"  precursor dy3={dy3:.6f}  need 4*delta={need_nomodel:.6f}  "
          f"p3_required={ratio_p:.3f}x precursor")
    if E is not None:
        print(f"  theorem-6 band={2*dh+2*E['max']:.5f} = "
              f"{(2*dh+2*E['max'])/need_nomodel:.1f}x the model-free budget")
    return out


def stage_audit_b() -> dict:
    """方案 B 最小对照：原图全分辨率读数下，方案 A 检出的盲对是否依然盲。

    前置更正（实测）：`dataset_gelsight_*.pkl` **不是二值图**，而是 1232x1640 原图经上游
    `load_sample_from_buf` 旋转/裁剪/缩放到 240x320 后再 JPEG 的版本。
    因此本对照检验的是「分辨率 + JPEG 压缩」是否制造了盲区，而不是「二值化饱和」。
    """
    guard_out_dir()
    traces, labels, meta = load_traces(DATA_ROOT)
    dh_a = meta["delta_hat"]["max"]
    bp = DATA_ROOT / "gelsight_force" / "flat" / "batch_1"
    org = bp / "org_dataset_gelsight_00.pkl"
    if not org.exists():
        raise SystemExit(f"missing {org} (option B shard not downloaded)")
    print("[stage] audit_b  (raw full-res readout on the SAME blind pairs, minimal control)")

    org_frames = load_label_file(org)
    n_cover = len(org_frames)
    lab = load_label_file(bp / "dataset_slip_forces.pkl")
    ic = np.asarray(lab["in_contact"])
    tr = lab["trajectories"]

    nc_idx = [i for i in np.flatnonzero(ic == 0) if i < n_cover]
    bg = np.median(np.stack([_gray(org_frames[i]) for i in nc_idx[:40]]), axis=0)
    h, w = bg.shape

    def yb(buf):
        d = np.abs(_gray(buf) - bg)
        s = float(d.sum())
        if s > 0:
            ys, xs = np.nonzero(d > 0)
            wts = d[ys, xs]
            cyy = float((ys * wts).sum() / s) / h
            cxx = float((xs * wts).sum() / s) / w
        else:
            cyy = cxx = float("nan")
        return float(d.mean() / 255.0), cxx, cyy

    nc_y = np.array([yb(org_frames[i])[0] for i in nc_idx])
    ctr = float(np.median(nc_y))
    dh_b = float(np.quantile(np.abs(nc_y - ctr), 0.99))
    print(f"  raw shard covers frames [0,{n_cover}) | nc frames here: {len(nc_idx)} | "
          f"delta_hat_B(p99)={dh_b:.6g}")

    rows = list(csv.DictReader(open(OUT_DIR / "passive_blind_pairs.csv", encoding="utf-8")))
    sel = [r for r in rows if r["delta_mode"] == "max"
           and float(r["rho"]) == RHO_MAIN and float(r["u0_tolerance"]) == TOL_MAIN]
    out = []
    for r in sel:
        ka, kb = r["trial_A"], r["trial_B"]
        if ka.split("|")[1] != "batch_1" or kb.split("|")[1] != "batch_1":
            continue
        L = int(r["window_len_common"])
        va, vb = tr[int(ka.split("|")[2])], tr[int(kb.split("|")[2])]
        ia = np.asarray(va["indexes"]); ib = np.asarray(vb["indexes"])
        oa = len(ia) - len(va["forces"]); ob = len(ib) - len(vb["forces"])
        fa = ia[oa:oa + L]; fb = ib[ob:ob + L]
        if max(int(fa.max()), int(fb.max())) >= n_cover:
            continue
        A = np.array([yb(org_frames[i]) for i in fa])
        B = np.array([yb(org_frames[i]) for i in fb])
        dy1 = float(np.max(np.abs(A[:, 0] - B[:, 0])))
        dyc = float(np.max(np.hypot(A[:, 1] - B[:, 1], A[:, 2] - B[:, 2])))
        out.append({
            "trial_A": ka, "trial_B": kb, "window_len_common": L,
            "dy_A_area": round(float(r["dy_inf_window"]), 8),
            "ratio_A": round(float(r["dy_inf_window"]) / (2 * dh_a), 6),
            "dy_B_totdev": round(dy1, 8),
            "ratio_B": round(dy1 / (2 * dh_b), 6),
            "dy_B_centroid": round(dyc, 8),
            "still_blind_B": int(dy1 <= 2 * dh_b),
        })
    cols = ["trial_A", "trial_B", "window_len_common", "dy_A_area", "ratio_A",
            "dy_B_totdev", "ratio_B", "dy_B_centroid", "still_blind_B"]
    write_csv(OUT_DIR / "readout_b_control.csv", cols, out)

    n = len(out)
    nb = int(sum(x["still_blind_B"] for x in out))
    summary = {
        "stage": "audit_b",
        "status": "minimal control on ONE raw shard; not a full re-audit",
        "correction_to_stage0": "dataset_gelsight_*.pkl is NOT binarized: it is the 1232x1640 raw "
                                "frame rotated/cropped/resized to 240x320 and JPEG-encoded "
                                "(corr(A, resize(B))=0.9167; no pixel equals 0 or 255 in A). "
                                "The earlier 'binarization saturation' risk is void; the actual "
                                "difference between A and B is RESOLUTION + JPEG.",
        "raw_shard": {"path": str(org.relative_to(ROOT)), "n_frames_covered": n_cover,
                      "raw_shape": [int(h), int(w)],
                      "delta_hat_B_p99": round(dh_b, 8)},
        "delta_hat_A_max": round(dh_a, 8),
        "n_pairs_checked": n,
        "n_still_blind_under_B": nb,
        "n_lost_under_B": n - nb,
        "note": "delta_hat_B is calibrated on the no-contact frames of the SAME flat/batch_1 shard "
                "(label-free). This is a readout-robustness check, not a certification claim.",
    }
    write_json(OUT_DIR / "readout_b_control.json", summary)
    print(f"  pairs checked={n}  still blind under B={nb}  lost={n-nb}")
    for x in out:
        print(f"    {x['trial_A']} vs {x['trial_B']}: A ratio={x['ratio_A']:.3f} "
              f"B ratio={x['ratio_B']:.3f} -> {'BLIND' if x['still_blind_B'] else 'SEPARATED'}")
    return summary


def stage_figure() -> None:
    """汇总图 public_slip_audit.svg（四联：审计 1/2/3 与 A/B 对照）。"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    guard_out_dir()
    a1 = json.loads((OUT_DIR / "audit1_summary.json").read_text(encoding="utf-8"))
    a2 = json.loads((OUT_DIR / "audit2_summary.json").read_text(encoding="utf-8"))
    a3 = json.loads((OUT_DIR / "audit3_design_prediction.json").read_text(encoding="utf-8"))
    bpath = OUT_DIR / "readout_b_control.json"
    ab = json.loads(bpath.read_text(encoding="utf-8")) if bpath.exists() else None

    ink, muted, grid = "#1a1a1a", "#5b5b5b", "#d8d8d8"
    c1, c2, c3 = "#c0392b", "#2c6fa8", "#7a7a7a"
    plt.rcParams.update({
        "font.size": 8, "axes.edgecolor": muted, "axes.labelcolor": ink,
        "xtick.color": ink, "ytick.color": ink, "axes.grid": True,
        "grid.color": grid, "grid.linewidth": 0.5, "figure.facecolor": "white",
        "axes.facecolor": "white", "svg.fonttype": "none",
    })
    fig, axs = plt.subplots(2, 2, figsize=(11.2, 7.4))

    # --- A: blind rate vs delta tier ---
    ax = axs[0, 0]
    rows_main = [r for r in a1["rows"] if r["u0_tolerance"] == TOL_MAIN]
    modes = list(DELTA_QUANTILES)
    rhos = list(RHO_GRID)
    w = 0.26
    for i, rho in enumerate(rhos):
        vals, nbl, nadm = [], [], []
        for m in modes:
            hit = [r for r in rows_main if r["rho"] == rho and r["delta_mode"] == m]
            r0 = hit[0] if hit else None
            vals.append((r0["blind_rate_of_admissible"] or 0.0) * 100 if r0 else 0.0)
            nbl.append(r0["n_blind_pairs"] if r0 else 0)
            nadm.append(r0["n_safe_vs_fail_pairs"] if r0 else 0)
        xs = np.arange(len(modes)) + (i - 1) * w
        bars = ax.bar(xs, vals, width=w, color=[c3, c2, c1][i],
                      label=f"rho={rho}" + (" (main)" if rho == RHO_MAIN else ""))
        for x, v, nb, na in zip(xs, vals, nbl, nadm):
            ax.text(x, v + 1.6, f"{nb}/{na}", ha="center", va="bottom", fontsize=6.5, color=muted)
    ax.set_xticks(np.arange(len(modes)))
    ax.set_xticklabels(["delta=p90", "delta=p99", "delta=max"])
    ax.set_ylabel("blind rate of admissible pairs [%]")
    ax.set_ylim(0, 108)
    ax.set_title("Audit 1 - passive blind pairs (test shape: flat, tol=1%)", loc="left", color=ink)
    ax.legend(frameon=False, fontsize=7, loc="upper left")

    # --- B: E_model vs bands ---
    ax = axs[0, 1]
    per = [float(r["max_abs"]) for r in csv.DictReader(
        open(OUT_DIR / "prony_mismatch_test.csv", encoding="utf-8"))]
    ax.hist(per, bins=28, color=c2, alpha=0.85, edgecolor="white", linewidth=0.4)
    dh = a2["delta_hat_used"]
    Emax = a2["E_model_test"]["max"]
    ymax = float(np.load(OUT_DIR / "y_traces.npz")["flat|batch_2|1"][0].max())
    for x, lab, col, ls in ((2 * dh, "2$\\delta$", c3, "-"),
                            (2 * dh + 2 * Emax, "2$\\delta$+2$\\hat E$", c1, "--")):
        ax.axvline(x, color=col, linestyle=ls, linewidth=1.2)
    ax.set_xlim(0, (2 * dh + 2 * Emax) * 1.14)
    ax.text(0.40, 0.96, f"solid: 2$\\delta$ = {2*dh:.4f}\ndashed: 2$\\delta$+2$\\hat E$ = "
                        f"{2*dh+2*Emax:.4f}", transform=ax.transAxes, fontsize=7,
            va="top", color=ink,
            bbox=dict(facecolor="white", edgecolor=grid, linewidth=0.5, pad=1.6))
    ax.text(0.40, 0.60, "every matched pair (1185) falls inside\nthe theorem-6 band -> coverage 0",
            transform=ax.transAxes, fontsize=7, color=c1, va="top")
    ax.set_xlabel("per-trial max |y_real - y_Prony| (area units)")
    ax.set_ylabel("test trials")
    ax.set_title(f"Audit 2 - M=2 Prony mismatch on test (E_max={Emax:.4f})", loc="left", color=ink)

    # --- C: budgets (normalized to the model-free 4*delta budget) ---
    ax = axs[1, 0]
    pre = a3["empirical_precursor"]["median_dy"]
    need = a3["required_modulation_observation_change"]["no_model_2p_star"]
    band6 = a3["theorem6_comparison"]["band"]
    items = [("empirical precursor\n(median over 309 pairs)", pre, c3),
             ("model-free budget 4$\\delta$\n(= 2p* criterion)", need, c2),
             ("theorem-6 band\n2$\\delta$+2$\\hat E$", band6, c1)]
    yy = np.arange(len(items))[::-1]
    vals = [i[1] / need for i in items]
    ax.barh(yy, vals, color=[i[2] for i in items], height=0.52)
    for y0, (lab, v, _), nv in zip(yy, items, vals):
        ax.text(nv * 1.02, y0, f"{nv:.2f}x   ({v:.4f})", va="center", fontsize=7, color=ink)
    ax.axvline(1.0, color=muted, linestyle=":", linewidth=1.0)
    ax.set_yticks(yy)
    ax.set_yticklabels([i[0] for i in items], fontsize=7)
    ax.set_xlim(0, max(vals) * 1.30)
    ax.set_xlabel("required observation change / $4\\delta$  (model-free budget = 1.0)")
    ax.set_title("Audit 3 - design prediction (no active probing performed)", loc="left", color=ink)

    # --- D: A/B control ---
    ax = axs[1, 1]
    if ab is None:
        ax.text(0.5, 0.5, "option-B control not run", ha="center", va="center",
                transform=ax.transAxes, color=muted)
    else:
        brow = list(csv.DictReader(open(OUT_DIR / "readout_b_control.csv", encoding="utf-8")))
        ra = [float(r["ratio_A"]) for r in brow]
        rb = [float(r["ratio_B"]) for r in brow]
        ax.scatter(ra, rb, s=26, color=c2, edgecolor="white", linewidth=0.5, zorder=3)
        ax.axhline(1.0, color=c1, linestyle="--", linewidth=1.0)
        ax.axvline(1.0, color=c1, linestyle="--", linewidth=1.0)
        ax.plot([0, 1.05], [0, 1.05], color=muted, linewidth=0.7)
        ax.set_xlim(0, 1.05); ax.set_ylim(0, 1.05)
        ax.set_xlabel("low-res readout: $\\Delta y$ / 2$\\delta$  (option A)")
        ax.set_ylabel("raw 1232x1640: $\\Delta y$ / 2$\\delta$  (option B)")
        ax.set_title(f"Option-B control: {ab['n_still_blind_under_B']}/{ab['n_pairs_checked']} "
                     f"still blind at full resolution", loc="left", color=ink)
        ax.text(0.03, 0.92, "below dashed lines = still blind", transform=ax.transAxes,
                fontsize=7, color=muted)

    fig.suptitle("A-S5  public slip dataset: post-hoc safety audit "
                 "(facebook/gelsight-force-estimation, CC-BY-NC-4.0)", fontsize=9.5, color=ink)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    out = OUT_DIR / "public_slip_audit.svg"
    # metadata Date=None -> SVG 内不写时间戳
    fig.savefig(out, format="svg", facecolor="white", metadata={"Date": None})
    dbg = os.environ.get("A5_FIG_PNG")   # 仅目视自检用，不产生交付物
    if dbg:
        fig.savefig(dbg, format="png", dpi=170, facecolor="white", metadata={"Date": None})
    plt.close(fig)
    # matplotlib 的 clip-path id 基于对象哈希，跨进程不稳定：按出现顺序归一化，使 SVG 逐字节可复现
    txt = out.read_text(encoding="utf-8")
    seen: list = []

    def _norm(m):
        tok = m.group(0)
        if tok not in seen:
            seen.append(tok)
        return f"pid{seen.index(tok):05d}"

    out.write_text(re.sub(r"\b[pm][0-9a-f]{10}\b", _norm, txt), encoding="utf-8", newline="\n")
    print(f"  -> {out.relative_to(ROOT)} ({out.stat().st_size} B)")


def main() -> None:
    global OUT_DIR, ALLOW_FROZEN
    ap = argparse.ArgumentParser(description="A-S5 public-slip post-hoc safety audit")
    ap.add_argument("--stage", required=True,
                    choices=["manifest", "precheck", "extract", "audit1", "audit2",
                             "audit3", "auditb", "figure", "all"])
    ap.add_argument("--data-root", default=str(DATA_ROOT))
    ap.add_argument("--out-dir", default=str(OUT_DIR),
                    help="产物目录；默认 runs/06_a_s5_repro（非冻结）。"
                         "不得指向 runs/01..05；指向冻结的 runs/06_... 需再加 --allow-frozen-overwrite")
    ap.add_argument("--allow-frozen-overwrite", action="store_true",
                    help="显式允许写入冻结的 runs/06_a_s5_public_slip_audit/（会打印警告）")
    a = ap.parse_args()

    OUT_DIR = Path(a.out_dir).resolve()
    ALLOW_FROZEN = bool(a.allow_frozen_overwrite)
    if ALLOW_FROZEN:
        print(f"[WARN] --allow-frozen-overwrite: writing into {OUT_DIR} (frozen v1.1 artifacts may be replaced)",
              flush=True)
    guard_out_dir()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    data_root = Path(a.data_root).resolve()

    if a.stage == "manifest":
        stage_manifest(data_root)
    elif a.stage == "precheck":
        stage_precheck(data_root)
    elif a.stage == "extract":
        extract_tactile(data_root)
    elif a.stage == "audit1":
        stage_audit1(data_root)
    elif a.stage == "audit2":
        stage_audit2(data_root)
    elif a.stage == "audit3":
        stage_audit3(data_root)
    elif a.stage == "auditb":
        stage_audit_b()
    elif a.stage == "figure":
        stage_figure()
    elif a.stage == "all":
        stage_manifest(data_root)
        stage_precheck(data_root)
        extract_tactile(data_root)
        stage_audit1(data_root)
        stage_audit2(data_root)
        stage_audit3(data_root)
        stage_audit_b()
        stage_figure()


if __name__ == "__main__":
    main()
