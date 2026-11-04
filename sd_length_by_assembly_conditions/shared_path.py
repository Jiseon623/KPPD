#!/usr/bin/env python3
# mamba activate sd_diff
"""
shared_path.py — sd_diff.py 가 이미 만들어 둔 hap 상태 BED(hapstate/<T>.<sample>.<cond>.hapstate.bed)만 읽어서,
"조건별 hap 상태가 지정한 패턴과 정확히 일치하는 염기" 를 샘플마다 찾고, 그 위치가 몇 샘플에서 공통인지 센다.
SD 입력을 다시 읽지 않으므로 몇 초 안에 끝난다 (sd_diff.py 재실행 불필요).

패턴 예 (기본):  30x=1 30x_hic=2 40x=2 40x_hic=2 50x=2 50x_hic=2
   = 30x 에서 한 hap 만 SD 였다가, 나머지 다섯 조건 모두에서 두 hap 모두 SD 인 염기 (개체 안에서 일관된 1->2).
상태 정의는 sd_diff.py 와 동일 (replicate >= k_call 합의; 0 = BED 에 없음, 1 / 2 = BED 4열).
상태 자리에 '12' 처럼 여러 값을 적으면 "그중 하나" (예: 40x=12 → 40x 에서 SD 이기만 하면 됨).

샘플 간 공통: 각 샘플의 패턴 영역을 겹쳐(기본 slop 0) support 를 세고, --min-samples 이상인 영역을 표로.
  --share-slop N 을 주면 각 샘플 영역을 N bp 넓힌 뒤 겹침 (경계 차이 흡수; 사슬 묶임 없음). bp_exact 는 slop 0 기준.

사용:
  python shared_path.py --outdir sd_diff_intra --prefix intra \\
      --pattern 30x=1 30x_hic=2 40x=2 40x_hic=2 50x=2 50x_hic=2 --min-samples 2 [--share-slop 5000] [--genome chm13.sizes]
출력 (outdir/shared_path/<T>.<tag>/ 폴더 하나에 모두; 재실행 시 이 폴더만 통째로 교체, 다른 tag 는 건드리지 않음):
  <sample>.bed              샘플별 패턴 영역 (길이 필터 뒤)
  ge{k}.bed                 k 샘플 이상 공통 (slop 0),  slop<N>.ge{k}.bed (slop 적용 시)
  shared_path_ranked.tsv    >= min-samples 영역 (support 가 바뀌는 좌표에서 쪼갬; n_samples 는 행 전체에서 성립; 공유 없어도 헤더 유지)
  shared_path_summary.tsv   샘플별 패턴 bp, k 샘플 이상 공통 bp
  <tag> = 패턴을 파일명용으로 줄인 것 (예: 30x1_30xhic2_40x2_40xhic2_50x2_50xhic2), --tag 로 지정 가능 (경로 구분자 불가)
  * 입력(hapstate BED)을 전부 확인한 뒤에만 출력을 건드린다.
"""
import argparse
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sd_diff import (SupportMap, clean_callset, intersect_callsets, merge_intervals, pad_callset, split_by_support,  # noqa: E402
                     subtract_callsets, total_bp, union_many, write_bed, chrom_key)


def load_hapstate_bed(path: Path) -> dict:
    """hapstate.bed (chrom start end state) → {"1": callset, "2": callset, "any": callset}"""
    st = {"1": {}, "2": {}}
    acc = {"1": {}, "2": {}}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or f[3] not in acc:
                continue
            acc[f[3]].setdefault(f[0], []).append((int(f[1]), int(f[2])))
    for k in acc:
        st[k] = {c: merge_intervals(np.array(v, dtype=np.int64)) for c, v in acc[k].items()}
    st["any"] = union_many([st["1"], st["2"]]) if (st["1"] or st["2"]) else {}
    return st


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", type=Path, required=True, help="sd_diff.py 의 --out 디렉토리")
    ap.add_argument("--prefix", required=True, help="sd_diff.py 의 --prefix (예: intra)")
    ap.add_argument("--samples", nargs="+", default=["KPPD129", "KPPD130", "KPPD131", "KPPD132"])
    ap.add_argument("--pattern", nargs="+", default=["30x=1", "30x_hic=2", "40x=2", "40x_hic=2", "50x=2", "50x_hic=2"],
                    help="조건=상태 (상태 0/1/2, 여러 값 허용 예 12)")
    ap.add_argument("--min-samples", type=int, default=2)
    ap.add_argument("--share-slop", type=int, default=0, help="샘플 영역을 넓혀서 겹칠 bp (기본 0 = 정확히 같은 염기)")
    ap.add_argument("--merge-gap", type=int, default=1000, help="sd_diff.py 와 같은 길이 필터 (묶음 거리)")
    ap.add_argument("--min-len", type=int, default=1000, help="sd_diff.py 와 같은 길이 필터 (묶음 bp 합 최소)")
    ap.add_argument("--genome", type=Path, default=None, help="chrom.sizes (slop 을 줄 때 염색체 끝 넘지 않도록; 없으면 무시)")
    ap.add_argument("--tag", default=None, help="출력 폴더 이름 태그 shared_path/<prefix>.<tag>/ (기본: 패턴에서 생성; / \\ 불가)")
    ap.add_argument("--allow-missing", action="store_true", help="hapstate BED 가 없는 샘플은 건너뜀 (기본: 중단)")
    args = ap.parse_args()

    P = f"{args.prefix}." if args.prefix else ""
    pat = []
    for tok in args.pattern:
        if "=" not in tok:
            sys.exit(f"--pattern 항목은 조건=상태 형식이어야 합니다: {tok}")
        cond, st = tok.split("=", 1)
        if not st or any(ch not in "012" for ch in st):
            sys.exit(f"상태는 0/1/2 의 조합이어야 합니다: {tok}")
        pat.append((cond, set(st)))
    tag = args.tag or "_".join(re.sub(r"[^0-9a-zA-Z]", "", c) + "".join(sorted(s)) for c, s in pat)
    for name, val in (("--tag", tag), ("--prefix", args.prefix)):
        if not val or val in (".", "..") or re.search(r"[/\\\0]", val) or val.startswith("."):
            sys.exit(f"{name} 에는 경로 구분자(/ \\)나 '.', '..' 로 시작하는 값을 쓸 수 없습니다: {val!r}")
    genome = {}
    if args.genome:
        for line in open(args.genome):
            f = line.split()
            if len(f) >= 2:
                genome[f[0]] = int(f[1])

    # ---- 0. 입력을 전부 먼저 확인 (출력은 아직 건드리지 않음) -------------------------
    inputs, skipped = {}, []
    for s in args.samples:
        files = {cond: args.outdir / "hapstate" / f"{P}{s}.{cond}.hapstate.bed" for cond, _ in pat}
        missing = [str(f) for f in files.values() if not f.is_file()]
        if missing:
            msg = f"[{s}] hapstate BED 없음: " + ", ".join(missing)
            if args.allow_missing:
                print("[warn] " + msg + " -> 건너뜀", file=sys.stderr)
                skipped.append(s)
                continue
            sys.exit(msg + "\n(sd_diff.py 를 해당 조건 포함해서 먼저 실행하거나 --allow-missing). 출력 폴더는 변경하지 않았습니다.")
        inputs[s] = files
    if not inputs:
        sys.exit("패턴 영역을 계산할 샘플이 없습니다. 출력 폴더는 변경하지 않았습니다.")

    # ---- 1. 샘플별 패턴 영역 (메모리에서만) ---------------------------------------------
    per_sample, summary_rows = {}, []
    for s, files in inputs.items():
        states = {cond: load_hapstate_bed(f) for cond, f in files.items()}
        # 패턴의 첫 조건에서 시작해 차례로 교집합. 상태 0 = 그 조건의 any 에 없음 → 보편 집합이 필요하므로
        # "어느 조건에서든 SD 인 염기" 를 보편 집합으로 둔다 (모든 조건에서 0 인 염기는 애초에 관심 밖).
        universe = union_many([st["any"] for st in states.values() if st["any"]])
        cur = universe
        for cond, want in pat:
            st = states[cond]
            parts = []
            if "1" in want and st["1"]:
                parts.append(st["1"])
            if "2" in want and st["2"]:
                parts.append(st["2"])
            if "0" in want:
                parts.append(subtract_callsets(universe, st["any"]) if st["any"] else universe)
            sel = union_many(parts) if parts else {}
            cur = intersect_callsets(cur, sel) if (cur and sel) else {}
            if not cur:
                break
        raw_bp = total_bp(cur) if cur else 0
        cur = clean_callset(cur, args.merge_gap, args.min_len) if cur else {}
        per_sample[s] = cur
        summary_rows.append(dict(sample=s, pattern=" ".join(args.pattern), bp_raw=raw_bp, bp_filtered=total_bp(cur) if cur else 0,
                                 n_regions=sum(len(v) for v in cur.values()) if cur else 0))

    # ---- 1b. 출력은 prefix/tag 전용 폴더 하나에 모으고, 그 폴더만 통째로 교체 ----
    #   (glob 삭제는 'run' 이 'run_slop' 까지 지우는 식으로 다른 tag 를 건드릴 수 있어 쓰지 않음)
    root = (args.outdir / "shared_path").resolve()
    od = root / f"{P}{tag}"
    if od.resolve().parent != root or od.resolve() == root:        # 삭제 대상이 정확히 <outdir>/shared_path/<T>.<tag> 인지 확인
        sys.exit(f"출력 폴더 경로가 예상 위치를 벗어납니다 (삭제하지 않음): {od}")
    if od.exists():
        shutil.rmtree(od)
    od.mkdir(parents=True)
    for s, cur in per_sample.items():
        write_bed(cur, od / f"{s}.bed")

    # ---- 2. 샘플 간 공통 ---------------------------------------------------------
    ss = list(per_sample)
    n = len(ss)
    sm_exact = SupportMap.from_callsets([per_sample[s] for s in ss])
    sm_slop = SupportMap.from_callsets([pad_callset(per_sample[s], args.share_slop, genome) for s in ss]) \
        if args.share_slop > 0 else sm_exact
    for k in range(2, n + 1):
        ge_exact = sm_exact.select_all(lambda v, k=k: v >= k)
        write_bed(ge_exact, od / f"ge{k}.bed")
        if args.share_slop > 0:
            write_bed(sm_slop.select_all(lambda v, k=k: v >= k), od / f"slop{args.share_slop}.ge{k}.bed")
        summary_rows.append(dict(sample=f">={k} samples", pattern=" ".join(args.pattern), bp_raw="",
                                 bp_filtered=total_bp(ge_exact) if ge_exact else 0,
                                 n_regions=sum(len(v) for v in ge_exact.values()) if ge_exact else 0))
    pd.DataFrame(summary_rows).to_csv(od / "shared_path_summary.tsv", sep="\t", index=False)

    kmin = args.min_samples
    exact_k = sm_exact.select_all(lambda v: v >= kmin)
    rows = []
    for c, iv in sm_slop.select_all(lambda v: v >= kmin).items():
        for a0, b0 in iv:
            a0, b0 = int(a0), int(b0)
            for a, b in split_by_support([sm_slop], c, a0, b0):
                sub = {c: np.array([[a, b]])}
                sup = [s for s in ss if c in per_sample[s] and
                       ((per_sample[s][c][:, 0] - args.share_slop < b) & (per_sample[s][c][:, 1] + args.share_slop > a)).any()]
                row = dict(chrom=c, start=a, end=b, bp=b - a,
                           bp_exact=total_bp(intersect_callsets(sub, exact_k)) if exact_k else 0,
                           n_samples=len(sup), block=f"{c}:{a0}-{b0}", samples=",".join(sup))
                for s in ss:                       # 샘플별로 이 행과 겹치는 패턴 bp (slop 0)
                    row[f"{s}_bp"] = total_bp(intersect_callsets(sub, per_sample[s])) if per_sample[s] else 0
                rows.append(row)
    cols = ["chrom", "start", "end", "bp", "bp_exact", "n_samples", "block", "samples"] + [f"{s}_bp" for s in ss]
    ranked = pd.DataFrame(rows, columns=cols)
    if len(ranked):
        ranked = ranked.sort_values(["n_samples", "bp_exact", "bp"], ascending=False)
    ranked.to_csv(od / "shared_path_ranked.tsv", sep="\t", index=False)

    print(f"pattern : {' '.join(args.pattern)}")
    print(pd.DataFrame(summary_rows).to_string(index=False))
    print(f"\n>= {kmin} samples (slop {args.share_slop}): {len(ranked)} rows, "
          f"{int(ranked.bp.sum()) if len(ranked) else 0} bp (bp_exact {int(ranked.bp_exact.sum()) if len(ranked) else 0})")
    print(f"-> {od}/  (shared_path_ranked.tsv, shared_path_summary.tsv, <sample>.bed, ge*.bed)")


if __name__ == "__main__":
    main()
