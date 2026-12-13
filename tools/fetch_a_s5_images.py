"""A-S5 数据集下载器（标准库 urllib，4 线程，支持断点续传）。

三种目标
--------
  a      : 方案 A 的 `dataset_gelsight_00..03.pkl` 分片（9 批 × 4 = 36 个 URL；**实到 35 个**）
  labels : 9 个批次的 `dataset_slip_forces.pkl` 标签（约 14 MB）
  b      : 方案 B 的 `org_dataset_gelsight_*.pkl` 原始图（默认只取 flat/batch_1 的 00 号，约 1.5 GB）

为什么是 35 而不是 36
---------------------
上游 `flat/batch_2` 只有 `00..02` 三个 `dataset_gelsight_*.pkl`，第 4 个分片**不存在**（404）。
这属于数据集的真实结构，不是下载失败；脚本把它记为 `absent-upstream`，不计入失败。

退出码
------
  0 : 全部成功（含 absent-upstream 的已记录项）
  1 : 至少一个文件 FAIL（网络/大小校验失败）；便于 CI 与审稿人判断
  2 : 参数错误

用法
----
  python tools/fetch_a_s5_images.py            # 方案 A（默认）
  python tools/fetch_a_s5_images.py labels     # 只取标签 pkl
  python tools/fetch_a_s5_images.py b          # 方案 B 的单个 org shard
  python tools/fetch_a_s5_images.py all        # 标签 + 方案 A + 方案 B
"""
from __future__ import annotations

import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

REPO = "facebook/gelsight-force-estimation"
REV = "136db55485b6501605b1d2648ce0fe44740e302e"
BASE = f"https://huggingface.co/datasets/{REPO}/resolve/{REV}"
ROOT = Path("data/a_s5_raw/gelsight_force")

SHAPES = (("flat", (1, 2)), ("sphere", (1, 2, 3, 4, 5)), ("sharp", (1, 2)))

# (kind, shape, batch, shard_index)
TARGETS_A = [("a", shape, b, s) for shape, batches in SHAPES for b in batches for s in range(4)]
TARGETS_LABELS = [("labels", shape, b, 0) for shape, batches in SHAPES for b in batches]
TARGETS_B = [("b", "flat", 1, 0)]          # 方案 B 最小对照：单 shard
EXPECTED_MISSING = {("a", "flat", 2, 3)}   # 上游确实缺这一个分片


def url_of(kind: str, shape: str, b: int, s: int) -> str:
    if kind == "labels":
        name = "dataset_slip_forces.pkl"
    elif kind == "b":
        name = f"org_dataset_gelsight_{s:02d}.pkl"
    else:
        name = f"dataset_gelsight_{s:02d}.pkl"
    return f"{BASE}/{shape}/batch_{b}/{name}"


def dest_of(kind: str, shape: str, b: int, s: int) -> Path:
    return ROOT / shape / f"batch_{b}" / url_of(kind, shape, b, s).rsplit("/", 1)[-1]


def head_size(url: str) -> int:
    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req, timeout=30) as r:
        return int(r.headers.get("Content-Length") or 0)


def fetch(item):
    kind, shape, b, s = item
    dest = dest_of(kind, shape, b, s)
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = url_of(kind, shape, b, s)
    try:
        want = head_size(url)
    except Exception:
        want = 0
    if want == 0 and item in EXPECTED_MISSING:
        return f"absent  {dest}  (upstream 404, documented)"
    have = dest.stat().st_size if dest.exists() else 0
    if want and have == want:
        return f"cached  {dest}  {have/1e6:.1f} MB"
    tmp = dest.with_suffix(dest.suffix + ".part")
    last = ""
    for attempt in range(5):
        try:
            if tmp.exists():
                tmp.unlink()
            req = urllib.request.Request(url)
            with urllib.request.urlopen(req, timeout=180) as r, open(tmp, "wb") as f:
                while True:
                    chunk = r.read(1 << 20)
                    if not chunk:
                        break
                    f.write(chunk)
            sz = tmp.stat().st_size
            if want and sz != want:
                raise RuntimeError(f"size mismatch {sz} != {want}")
            tmp.replace(dest)
            return f"ok      {dest}  {sz/1e6:.1f} MB"
        except Exception as e:  # noqa: BLE001
            last = str(e)
            time.sleep(1 + 2 * attempt)
    return f"FAIL    {dest}  ({last})"


MODES = {
    "a": TARGETS_A,
    "labels": TARGETS_LABELS,
    "b": TARGETS_B,
    "all": TARGETS_LABELS + TARGETS_A + TARGETS_B,
}


def main() -> int:
    mode = sys.argv[1] if len(sys.argv) > 1 else "a"
    if mode not in MODES:
        print(f"usage: {sys.argv[0]} [{'|'.join(MODES)}]", file=sys.stderr)
        return 2
    items = MODES[mode]
    print(f"[plan] mode={mode}, {len(items)} files", flush=True)
    t0 = time.time()
    ok = 0
    failed = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(fetch, it): it for it in items}
        for i, fu in enumerate(as_completed(futs), 1):
            line = fu.result()
            if line.startswith(("ok", "cached", "absent")):
                ok += 1
            else:
                failed.append(line)
            print(f"[{i}/{len(items)}] {line}", flush=True)
    print(f"[done] {ok}/{len(items)} ok in {time.time()-t0:.1f}s", flush=True)
    if failed:
        print(f"[error] {len(failed)} file(s) failed:", file=sys.stderr)
        for line in failed:
            print("  " + line, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
