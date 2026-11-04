#!/usr/bin/env python3
# mamba activate sd_diff
"""
sd_diff.py — sequencing depth 증가 / HiC 추가로 "새로 찾아지는(gained)" 또는
"사라지는(lost)" SD 영역을 CHM13-T2T 좌표에서 찾고, 그 위치가 재현되는지(정해져 있는지)
샘플 간 / 조건 간 / permutation 으로 평가한다.

------------------------------------------------------------------------------
입력
------------------------------------------------------------------------------
* --nohic-dir : 30x / 40x / 50x   assembly 의 SD 위치(BED) 가 있는 디렉토리
* --hic-dir   : 30x_hic / 40x_hic / 50x_hic 의 SD 위치(BED) 가 있는 디렉토리
* 파일 이름은 assembly 이름으로 시작해야 함 (glob "<assembly>*")
      KPPD132.hifi40x_seed100_hic.hap1[.anything]
      KPPD132.hifi30x_seed100.hap2[.anything]
  --pattern 으로 바꿀 수 있음 (예: "{name}.sd.bed").
* 파일 내용: 탭/공백 구분, 앞 3열 = chrom start end (0-based half-open, BED 규약).
  '#', 'track', 'browser' 로 시작하는 줄과 헤더('chrom'/'chr' 문자열이 start 자리에 오는 줄)는 무시.
* --genome : CHM13 chrom sizes (fai 의 앞 2열: chrom  length). permutation 과 karyoploteR 에 필요.
             없으면 데이터에서 본 최대 좌표로 추정 (경고 출력).

------------------------------------------------------------------------------
처리 단계 (각 단계가 함수 하나)
------------------------------------------------------------------------------
[1] load_callset()      BED 하나 → chrom 별 정렬·merge 된 interval 배열
[2] replicate_callset() 한 (sample, condition, seed) 의 hap1/hap2 처리 (--hap-mode)
      union     : hap1 ∪ hap2  (기본값. hap 라벨은 실행마다 임의 배정되므로 hap 단위 비교는 무의미)
      intersect : hap1 ∩ hap2  (두 haplotype 모두에서 SD 인 영역만)
      separate  : hap1, hap2 를 각각 별개 replicate 로 (n = 6)
[3] SupportMap          replicate callset 들을 겹쳐서 bp 마다 "몇 개 replicate 가 SD 라고 했나"
                        (0..n) 를 갖는 구간 지도. sweep-line 으로 계산.
[4] compare()           control(30x) SupportMap 과 comparison(예: 40x_hic) SupportMap 을 같은 좌표계에
                        겹쳐서 (s_ctrl, s_cmp) 쌍을 갖는 구간 표를 만들고,
                          gained : s_cmp >= k_cmp  and  s_ctrl <= max_ctrl   (기본 >=2/3 and 0/3)
                          lost   : s_ctrl >= k_cmp and  s_cmp  <= max_ctrl
                        를 뽑아 --merge-gap 으로 이어 붙이고 --min-len 미만은 버림.
[5] 샘플 간 공통       각 comparison 마다 4 샘플의 gained/lost BED 를 다시 SupportMap 으로 겹쳐
                        ">= N 샘플에서 공통" 영역을 뽑음. --permutations 로 우연 대비 유의성 검정.
[6] 조건 간 비교       샘플별 gained 영역이 어느 comparison 조합에서 나오는지 (membership 조합표) 와
                        comparison 간 Jaccard.
[7] 그림 + 표 저장

------------------------------------------------------------------------------
출력 (--out 디렉토리, 접두어 <sd-type>.)
------------------------------------------------------------------------------
  support/<sample>.<cond>.support.bed        chrom start end n_replicates   (조건별 재현성 원자료)
  diff/<sample>.<ctrl>_vs_<cmp>.joint.tsv   chrom start end s_ctrl s_cmp   (비교의 원자료; 재정의 가능)
  diff/<sample>.<ctrl>_vs_<cmp>.gained.bed  / .lost.bed
  hapstate/<sample>.<cond>.hapstate.bed      chrom start end state   (1 = 한쪽 hap 에만 SD, 2 = 두 hap 모두)
  hapstate/<sample>.<ctrl>_vs_<cmp>.transition.bed   chrom start end 전이(1->2, 0->2, ...)
  tables/hap_transition.tsv     샘플×comparison 별 전이 bp   ← "한쪽 hap → 두 hap" 이 주 효과인지 확인
  shared/<ctrl>_vs_<cmp>.gained.nsamples.bed   chrom start end n_samples   (+ .ge2.bed / .all.bed)
  tables/reproducibility.tsv    조건별 support 1/2/3 bp
  tables/diff_summary.tsv       샘플×comparison 별 gained/lost bp, 개수
  tables/shared_summary.tsv     comparison 별 >=2/>=3/4 샘플 공통 bp + permutation p
  tables/condition_jaccard.<dir>.tsv, condition_combos.<dir>.tsv
  figures/*.pdf
  report.txt                    위 표들을 사람이 읽기 좋게 정리

------------------------------------------------------------------------------
사용 예
------------------------------------------------------------------------------
python sd_diff.py --sd-type intra \
   --nohic-dir .../03-1_.../SD_intra_map_filter1_filter2_merge \
   --hic-dir   .../03-2_.../SD_intra_map_filter1_filter2_merge \
   --genome chm13v2.0.chrom.sizes --out sd_diff_intra \
   --control 30x --compare 30x_hic 40x 40x_hic 50x 50x_hic

기본값: --hap-mode union --max-ctrl 1 --min-len 1000 --merge-gap 1000 (묶음 판정) --permutations 0
  → gained = CHM13 좌표에서 비교군이 새로 SD 로 부르는 영역 (seed 마다 hap1∪hap2, >=2/3 seed).
    gained_strict (30x 0/3) 와 gained_weak (30x 1/3) 로 나뉘어 저장됨 — '새로 검출' 은 strict 만.
  → haplotype 완성(1->2) 은 hapstate/ 와 tables/hap_transition* 에서 모드와 무관하게 계산.
  → 샘플 간 공통(gained / gained_strict / lost, >=N 샘플 + permutation) 은 --permutations N 으로;
    필요 없으면 --no-shared.  seed/hap 파일이 빠지면 중단 (--allow-missing).

최종적으로 비교군을 줄이려면 --compare 40x_hic 처럼 목록만 줄이면 된다.
"""

import argparse
import glob
import itertools
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SAMPLES_DEFAULT = ["KPPD129", "KPPD130", "KPPD131", "KPPD132"]
ALLOW_MISSING = False   # --allow-missing 으로 바뀜
BACKGROUND = None       # permutation 배경 callset (--null sd)
SEEDS_DEFAULT = [100, 200, 300]
COND_RE = re.compile(r"^(?P<cov>\d+)x(?P<hic>_hic)?$")


# ============================================================================
# [1] BED 읽기 / interval 유틸
# ============================================================================
def merge_intervals(iv: np.ndarray) -> np.ndarray:
    """(n,2) start/end 배열을 정렬하고 겹치거나 맞닿는 구간을 합친다."""
    if len(iv) == 0:
        return iv.reshape(0, 2)
    iv = iv[np.argsort(iv[:, 0], kind="stable")]
    out = [iv[0].copy()]
    for s, e in iv[1:]:
        if s <= out[-1][1]:            # 겹치거나 맞닿음 → 끝점만 늘림
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return np.asarray(out, dtype=np.int64)


def load_callset(path: Path) -> dict:
    """BED → {chrom: merged (n,2) int64 array}. 앞 3열만 사용."""
    per_chrom = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line[0] == "#" or line.startswith(("track", "browser")):
                continue
            f = line.split()
            if len(f) < 3:
                continue
            try:
                s, e = int(f[1]), int(f[2])
            except ValueError:          # 헤더 줄 (chrom start end ...)
                continue
            if e > s:
                per_chrom[f[0]].append((s, e))
    return {c: merge_intervals(np.asarray(v, dtype=np.int64)) for c, v in per_chrom.items()}


def total_bp(cs: dict) -> int:
    return int(sum((iv[:, 1] - iv[:, 0]).sum() for iv in cs.values()))


def n_intervals(cs: dict) -> int:
    return int(sum(len(iv) for iv in cs.values()))


def write_bed(cs: dict, path: Path, extra=None):
    """{chrom: (n,2)} → BED. extra = {chrom: 1-d array} 이면 4번째 열로 같이 씀."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for c in sorted(cs, key=chrom_key):
            iv = cs[c]
            ex = extra[c] if extra is not None else None
            for i, (s, e) in enumerate(iv):
                fh.write(f"{c}\t{s}\t{e}" + (f"\t{ex[i]}" if ex is not None else "") + "\n")


def chrom_key(c: str):
    """chr1, chr2, ..., chr10, chrX 순서로 정렬하기 위한 키."""
    m = re.match(r"^(chr)?(\d+|[XYM]\w*)$", c)
    if not m:
        return (2, c)
    v = m.group(2)
    return (0, int(v)) if v.isdigit() else (1, v)


def intersect_two(a: dict, b: dict) -> dict:
    """두 callset 의 교집합 (hap-mode intersect 용)."""
    out = {}
    for c in a.keys() & b.keys():
        sm = SupportMap.from_callsets([{c: a[c]}, {c: b[c]}])
        sel = sm.select(c, lambda n: n >= 2)
        if len(sel):
            out[c] = sel
    return out


def intersect_callsets(a: dict, b: dict) -> dict:
    """a ∩ b (bp 단위)."""
    sm = SupportMap.from_callsets([a, b])
    return sm.select_all(lambda n: n >= 2)


def subtract_callsets(a: dict, b: dict) -> dict:
    """a − b (bp 단위): a 에 있고 b 에 없는 구간."""
    out = {}
    for c, iv in a.items():
        if c not in b:
            out[c] = iv
            continue
        sb = SupportMap.from_callsets([{c: b[c]}])
        pos = np.unique(np.concatenate([iv.ravel(), sb.pos[c]]))
        st, en = pos[:-1], pos[1:]
        in_a = SupportMap.from_callsets([{c: iv}]).value_at(c, st) > 0
        in_b = sb.value_at(c, st) > 0
        keep = in_a & ~in_b
        if keep.any():
            out[c] = merge_intervals(np.stack([st[keep], en[keep]], axis=1))
    return out


def union_many(css: list) -> dict:
    out = defaultdict(list)
    for cs in css:
        for c, iv in cs.items():
            out[c].append(iv)
    return {c: merge_intervals(np.vstack(v)) for c, v in out.items()}


# ============================================================================
# [3] SupportMap : bp 단위 "몇 개 callset 이 이 위치를 포함하나" 지도
# ============================================================================
class SupportMap:
    """
    chrom 마다 breakpoint 배열 pos (길이 m) 와 구간값 cnt (길이 m-1) 를 가진다.
    [pos[i], pos[i+1]) 구간에서 support 는 cnt[i]. pos 바깥은 0.
    """

    def __init__(self):
        self.pos, self.cnt = {}, {}

    @classmethod
    def from_callsets(cls, callsets: list):
        """callset 들(각각 merge 되어 있어야 함) 을 sweep-line 으로 겹친다."""
        sm = cls()
        chroms = set().union(*(cs.keys() for cs in callsets))
        for c in chroms:
            starts = np.concatenate([cs[c][:, 0] for cs in callsets if c in cs])
            ends = np.concatenate([cs[c][:, 1] for cs in callsets if c in cs])
            pos = np.unique(np.concatenate([starts, ends]))
            delta = np.zeros(len(pos), dtype=np.int64)
            np.add.at(delta, np.searchsorted(pos, starts), 1)    # 구간 시작에서 +1
            np.add.at(delta, np.searchsorted(pos, ends), -1)     # 구간 끝에서 -1
            sm.pos[c] = pos
            sm.cnt[c] = np.cumsum(delta)[:-1]                    # 마지막 breakpoint 이후는 항상 0
        return sm

    def value_at(self, c: str, x: np.ndarray) -> np.ndarray:
        """좌표 x (구간의 시작점들) 에서의 support. pos 밖이면 0."""
        if c not in self.pos:
            return np.zeros(len(x), dtype=np.int64)
        pos, cnt = self.pos[c], self.cnt[c]
        idx = np.searchsorted(pos, x, side="right") - 1
        ok = (idx >= 0) & (idx < len(cnt))
        out = np.zeros(len(x), dtype=np.int64)
        out[ok] = cnt[idx[ok]]
        return out

    def select(self, c: str, pred) -> np.ndarray:
        """pred(cnt) 가 True 인 구간을 (n,2) 로 반환 (인접 구간은 merge)."""
        if c not in self.pos:
            return np.zeros((0, 2), dtype=np.int64)
        m = pred(self.cnt[c])
        if not m.any():
            return np.zeros((0, 2), dtype=np.int64)
        iv = np.stack([self.pos[c][:-1][m], self.pos[c][1:][m]], axis=1)
        return merge_intervals(iv)

    def select_all(self, pred) -> dict:
        out = {}
        for c in self.pos:
            iv = self.select(c, pred)
            if len(iv):
                out[c] = iv
        return out

    def bp_by_level(self, max_level: int) -> dict:
        """support 값별 bp 합 {1: bp, 2: bp, ...}."""
        acc = defaultdict(int)
        for c in self.pos:
            w = self.pos[c][1:] - self.pos[c][:-1]
            for lv in range(1, max_level + 1):
                acc[lv] += int(w[self.cnt[c] == lv].sum())
        return dict(acc)

    def to_bed(self, path: Path):
        cs, ex = {}, {}
        for c in self.pos:
            m = self.cnt[c] > 0
            cs[c] = np.stack([self.pos[c][:-1][m], self.pos[c][1:][m]], axis=1)
            ex[c] = self.cnt[c][m]
        write_bed(cs, path, ex)


def joint_table(a: SupportMap, b: SupportMap) -> pd.DataFrame:
    """두 SupportMap 을 같은 breakpoint 로 자른 뒤 (chrom, start, end, s_a, s_b) 표로 만든다."""
    rows = []
    for c in sorted(a.pos.keys() | b.pos.keys(), key=chrom_key):
        pos = np.unique(np.concatenate([a.pos.get(c, []), b.pos.get(c, [])]).astype(np.int64))
        if len(pos) < 2:
            continue
        st, en = pos[:-1], pos[1:]
        sa, sb = a.value_at(c, st), b.value_at(c, st)
        keep = (sa > 0) | (sb > 0)
        rows.append(pd.DataFrame(dict(chrom=c, start=st[keep], end=en[keep], s_ctrl=sa[keep], s_cmp=sb[keep])))
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(
        columns=["chrom", "start", "end", "s_ctrl", "s_cmp"])


def df_to_callset(df: pd.DataFrame, merge_gap: int, min_len: int) -> dict:
    """
    joint 표에서 고른 행 → callset.
    길이 필터: 서로 merge_gap 이내에 있는 조각들을 한 묶음(cluster)으로 보고, 묶음 안 조각들의 bp 합이
    min_len 이상이면 그 조각들을 **원래 모양 그대로** 남긴다. 묶음 사이의 중간 염기는 BED 에 넣지 않는다.
      - SD 경계 jitter 로 1.5 kb 영역이 800 + 600 bp 로 쪼개져도 묶음 합 1.4 kb 로 살아남음
      - 차이로 판정되지 않은 중간 염기가 bp 에 더해지지 않음
    merge_gap = 0 이면 조각 하나하나를 따로 판정 (= 묶음 없음).
    """
    out = {}
    for c, g in df.groupby("chrom"):
        iv = merge_intervals(g[["start", "end"]].to_numpy(dtype=np.int64))
        if not len(iv):
            continue
        gaps = iv[1:, 0] - iv[:-1, 1]                              # 인접 조각 사이 거리
        cluster = np.concatenate([[0], np.cumsum(gaps > merge_gap)])  # 거리 > merge_gap 이면 새 묶음
        length = iv[:, 1] - iv[:, 0]
        cluster_bp = np.bincount(cluster, weights=length)            # 묶음별 bp 합
        keep = iv[cluster_bp[cluster] >= min_len]
        if len(keep):
            out[c] = keep
    return out


# ============================================================================
# [2] 파일 찾기 / replicate 단위 callset
# ============================================================================
def assembly_name(sample: str, cond: str, seed: int, hap: int) -> str:
    m = COND_RE.match(cond)
    if not m:
        sys.exit(f"condition '{cond}' must look like 30x or 30x_hic")
    return f"{sample}.hifi{m['cov']}x_seed{seed}{m['hic'] or ''}.hap{hap}"


def find_file(dirs: dict, cond: str, name: str, pattern: str) -> Path | None:
    """
    pattern 이 기본값("auto") 이면: 정확히 <name> 인 파일을 먼저 찾고, 없으면 <name>.* 를 찾는다
    (원본 없이 보조 파일만 있을 때 그것을 읽는 일을 막음). 사용자가 --pattern 을 주면 그 glob 만 쓴다.
    """
    d = dirs["hic"] if cond.endswith("_hic") else dirs["nohic"]
    if pattern == "auto":
        # 정확히 <name> 인 일반 파일, 없으면 <name>.bed 만. (<name>.idx 같은 보조 파일을 읽지 않도록 확장자를 제한)
        for cand in (d / name, d / f"{name}.bed"):
            if cand.is_file():
                return cand
        return None
    hits = [h for h in sorted(glob.glob(str(d / pattern.format(name=name)))) if Path(h).is_file()]
    if not hits:
        return None
    if len(hits) > 1:
        sys.exit(f"{name}: {len(hits)} files match pattern '{pattern}' in {d}: {[Path(h).name for h in hits]}\n"
                 f"  -> give an exact --pattern (e.g. '{{name}}' or '{{name}}.bed')")
    return Path(hits[0])


def load_replicates(sample, cond, seeds, haps, dirs, pattern, log) -> list:
    """한 (sample, cond) 의 seed 별 {hap: callset} 목록 (파일은 여기서 한 번만 읽음)."""
    out = []
    for seed in seeds:
        per_hap = {}
        for h in haps:
            name = assembly_name(sample, cond, seed, h)
            f = find_file(dirs, cond, name, pattern)
            if f is None:
                log.append(f"[warn] missing file for {name}")
                if not ALLOW_MISSING:
                    sys.exit(f"missing file for {name} (use --allow-missing to continue; "
                             f"note that support thresholds then apply to fewer replicates)")
                continue
            per_hap[h] = load_callset(f)
        if per_hap:
            out.append((seed, per_hap))
    return out


def combine_haps(per_seed: list, hap_mode: str, sample, cond, log) -> list:
    """seed 별 {hap: callset} → hap_mode 에 따라 replicate callset 목록 (seed 당 1개, separate 는 2개)."""
    reps = []
    for seed, per_hap in per_seed:
        if hap_mode == "separate":
            reps.extend(per_hap.values())
        elif hap_mode == "intersect":
            if len(per_hap) == 2:
                reps.append(intersect_two(*per_hap.values()))
            else:
                log.append(f"[warn] {sample} {cond} seed{seed}: only one hap → skipped (intersect mode)")
        else:  # union
            reps.append(union_many(list(per_hap.values())))
    return reps


# ============================================================================
# [4b] hap 상태 (0 / 1 / 2 hap) 와 그 전이
# ============================================================================
TRANSITIONS = ["1->2", "0->2", "0->1", "2->1", "1->0", "2->0", "1->2_strict"]


def write_hapstate_bed(hs: dict, path: Path):
    """chrom start end state(1|2)"""
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for state in ("1", "2"):
        for c, iv in hs[state].items():
            for a, b in iv:
                rows.append((c, int(a), int(b), state))
    rows.sort(key=lambda r: (chrom_key(r[0]), r[1]))
    with open(path, "w") as fh:
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")


def clean_callset(cs: dict, merge_gap: int, min_len: int) -> dict:
    """callset 에 merge_gap / min_len 정리 적용."""
    rows = [pd.DataFrame(dict(chrom=c, start=iv[:, 0], end=iv[:, 1])) for c, iv in cs.items() if len(iv)]
    if not rows:
        return {}
    return df_to_callset(pd.concat(rows, ignore_index=True), merge_gap, min_len)


def hap_trajectories(hapstate, args, out, P) -> pd.DataFrame:
    """
    **기준 조건에서 특정 hap 상태인 염기만** 골라(기본 `--trajectory-anchor 30x=1`: 30x 에서 한 hap 만 SD),
    그 염기들이 다른 조건들을 순서대로 거치며 어떤 상태(0/1/2) 경로를 갖는지 bp 로 센다.
      기본 경로 1) 40x,50x            → 상태 "2/2" (둘 다 완성), "2/1" (40x 만), "1/2" (50x 만), "1/1" (그대로), "0/x" (SD 사라짐) …
      기본 경로 2) 30x_hic,40x_hic,50x_hic → "2/2/2", "2/2/1", "1/2/2", …
    상태 정의는 hap_transitions 와 동일 (replicate >= k_call 합의: hapstate["2"], ["1"]; 0 = 어느 hap 에서도 >= k_call 아님).
    기준 상태를 안 두려면 `--trajectory-anchor none` (기준 = 경로 조건들 중 하나라도 SD 인 염기).
    * 입력이 모두 있는 샘플은 **가능한 모든 조합(3^k 개)** 을 bp=0 까지 포함해 출력 → 샘플 합 = 기준 염기 합, pct 합 = 100.
    * 입력(조건)이 빠진 샘플은 bp 를 0 으로 채우지 않고 status=missing_condition 한 줄로 따로 표시.
    * summary 평균은 유효 샘플 전체(0 포함)로 내고, 양수인 샘플 수는 n_positive 로 따로 적는다.
    `n_segments` = 그 경로 상태가 연속으로 이어지는 염기 덩어리 수 (SD 호출 수가 아님; 참고용).
    출력: tables/<P>hap_trajectory.tsv          (sample, anchor, trajectory, state, status, bp, n_segments, pct = bp / 기준 염기 합)
          tables/<P>hap_trajectory_summary.tsv  (경로 × 상태: n_samples(유효), n_positive, mean_bp ± sd, mean_pct)
    """
    anchor = getattr(args, "trajectory_anchor", "30x=1")
    a_cond, a_state = (None, None) if anchor in ("none", "", None) else anchor.split("=")
    rows = []
    for traj in args.trajectories:
        conds = [c.strip() for c in traj.split(",") if c.strip()]
        for s in args.samples:
            need = conds + ([a_cond] if a_cond else [])
            missing = [c for c in need if c not in hapstate.get(s, {})]
            if missing:
                rows.append(dict(sample=s, anchor=anchor, trajectory=traj, state="", status="missing_condition:" + ",".join(missing),
                                 bp="", n_segments="", pct=""))
                continue
            if a_cond:
                hs0 = hapstate[s][a_cond]
                universe = hs0[a_state] if a_state in ("1", "2") else subtract_callsets(
                    union_many([hapstate[s][c]["any"] for c in conds if hapstate[s][c]["any"]]), hs0["any"])
            else:
                universe = union_many([hapstate[s][c]["any"] for c in conds if hapstate[s][c]["any"]])
            base_bp = total_bp(universe) if universe else 0
            per_cond = []
            for c in conds:
                hs = hapstate[s][c]
                per_cond.append({"2": hs["2"], "1": hs["1"],
                                 "0": (subtract_callsets(universe, hs["any"]) if hs["any"] else universe) if universe else {}})
            found = {}

            def recurse(i, cur, path):
                if i == len(conds):
                    found["/".join(path)] = cur
                    return
                for st in ("0", "1", "2"):
                    nxt = intersect_callsets(cur, per_cond[i][st]) if (cur and per_cond[i][st]) else {}
                    if nxt and total_bp(nxt) > 0:
                        recurse(i + 1, nxt, path + [st])
            if universe:
                recurse(0, universe, [])
            for combo in itertools.product("012", repeat=len(conds)):   # 모든 조합을 0 포함해 출력
                st = "/".join(combo)
                if not a_cond and st.count("0") == len(conds):
                    continue
                cs = found.get(st, {})
                bp = total_bp(cs) if cs else 0
                rows.append(dict(sample=s, anchor=anchor, trajectory=traj, state=st, status="ok", bp=bp,
                                 n_segments=n_intervals(cs) if cs else 0, pct=100 * bp / base_bp if base_bp else np.nan))
    df = pd.DataFrame(rows, columns=["sample", "anchor", "trajectory", "state", "status", "bp", "n_segments", "pct"])
    if len(df):
        df = df.sort_values(["trajectory", "sample", "state"])
    df.to_csv(out / "tables" / f"{P}hap_trajectory.tsv", sep="\t", index=False, float_format="%.3f")
    ok = df[df.status == "ok"].copy() if len(df) else df
    if len(ok):
        ok["bp"] = ok["bp"].astype(float); ok["pct"] = ok["pct"].astype(float)
        summ = (ok.groupby(["anchor", "trajectory", "state"])
                  .agg(n_samples=("sample", "nunique"), n_positive=("bp", lambda v: int((v > 0).sum())),
                       mean_bp=("bp", "mean"), sd_bp=("bp", "std"), mean_pct=("pct", "mean"))
                  .reset_index().sort_values(["trajectory", "mean_bp"], ascending=[True, False]))
        summ.to_csv(out / "tables" / f"{P}hap_trajectory_summary.tsv", sep="\t", index=False, float_format="%.4g")
    return df


def hap_transitions(hapstate, args, out, P) -> pd.DataFrame:
    """
    샘플·comparison 마다 30x 의 hap 상태 (0/1/2) 와 비교군의 hap 상태를 bp 단위로 대응시켜
    전이별 BED (hapstate/<sample>.<ctrl>_vs_<cmp>.transition.bed, 4열 = 전이 이름) 와 bp 표를 만든다.
      상태 정의 (replicate support 기준의 합의 상태; seed 마다 일관되게 한 hap 이라는 뜻은 아님):
        2 = 두 hap 모두 SD 인 seed >= k_call,  1 = 어느 hap 이든 SD 인 seed >= k_call 이면서 2 가 아님,  0 = 그 외
      1->2 : 한쪽 hap 에만 SD 였다가 두 hap 모두 SD      ← "haplotype 완성" 효과
      1->2_strict (보조) : 30x 에서 '정확히 한 hap 에서만 SD' 인 seed >= k_call 이고 두 hap 모두인 seed = 0 인 영역이
                           비교군에서 2 가 된 것. 그림/표의 1->2 는 완화 정의, 이 열은 엄격 정의
      0->2 / 0->1 : 30x 에서 '불리지 않던' 자리 (0 = 30x support < k_call, 즉 0/3 또는 1/3)
                    ← 엄격한 '30x 0/3 신규 위치' 는 diff/*.gained_strict.bed 를 쓸 것
      2->1 / 1->0 / 2->0 : 반대 방향
    """
    rows = []
    for s, per_cond in hapstate.items():
        if args.control not in per_cond:
            continue
        c0 = per_cond[args.control]
        for cmp_ in args.compare:
            if cmp_ not in per_cond:
                continue
            c1 = per_cond[cmp_]
            tr = {
                "1->2": intersect_callsets(c0["1"], c1["2"]),
                "0->2": subtract_callsets(c1["2"], c0["any"]),
                "0->1": subtract_callsets(c1["1"], c0["any"]),
                "2->1": intersect_callsets(c0["2"], c1["1"]),
                "1->0": subtract_callsets(c0["1"], c1["any"]),
                "2->0": subtract_callsets(c0["2"], c1["any"]),
                # 보조(엄격): 30x 에서 '정확히 한 hap' 인 seed >= k_call 이고 두 hap 모두인 seed 가 0 → 비교군에서 2-hap
                "1->2_strict": intersect_callsets(c0["1_strict"], c1["2"]),
            }
            tr = {k: clean_callset(v, args.merge_gap, args.min_len) for k, v in tr.items()}
            path = out / "hapstate" / f"{P}{s}.{args.control}_vs_{cmp_}.transition.bed"
            recs = [(c, int(a), int(b), k) for k, cs in tr.items() for c, iv in cs.items() for a, b in iv]
            recs.sort(key=lambda r: (chrom_key(r[0]), r[1]))
            with open(path, "w") as fh:
                for r in recs:
                    fh.write("\t".join(map(str, r)) + "\n")
            row = dict(sample=s, comparison=cmp_,
                       ctrl_1hap_bp=total_bp(c0["1"]), ctrl_2hap_bp=total_bp(c0["2"]),
                       cmp_1hap_bp=total_bp(c1["1"]), cmp_2hap_bp=total_bp(c1["2"]))
            for k in TRANSITIONS:
                row[f"{k}_bp"] = total_bp(tr[k])
            rows.append(row)
    return pd.DataFrame(rows)


def region_seed_frac(sm: SupportMap, n_rep: int, c: str, a: int, b: int) -> float:
    """영역 [a,b) 의 bp x replicate 중 SD 인 비율 = (sum over bp of support) / (bp * n_rep)."""
    if n_rep == 0 or b <= a or c not in sm.pos:
        return 0.0
    pos, cnt = sm.pos[c], sm.cnt[c]
    i0 = max(np.searchsorted(pos, a, side="right") - 1, 0)
    i1 = np.searchsorted(pos, b, side="left")
    tot = 0
    for i in range(i0, min(i1, len(cnt))):
        lo, hi = max(pos[i], a), min(pos[i + 1], b)
        if hi > lo:
            tot += int(cnt[i]) * (hi - lo)
    return tot / ((b - a) * n_rep)


def pad_callset(cs: dict, pad: int, genome: dict) -> dict:
    """각 구간을 양쪽으로 pad 만큼 넓힘 (염색체 범위 안에서). 경계 차이를 흡수하기 위한 용도."""
    if pad <= 0:
        return cs
    out = {}
    for c, iv in cs.items():
        L = genome.get(c, None)
        a = np.maximum(iv[:, 0] - pad, 0)
        b = iv[:, 1] + pad if L is None else np.minimum(iv[:, 1] + pad, L)
        out[c] = merge_intervals(np.stack([a, b], axis=1))
    return out


def max_support_in(sm: SupportMap, c: str, a: int, b: int) -> int:
    """SupportMap 에서 [a,b) 와 실제로 겹치는 segment 들의 support 최대값 (겹치는 segment 가 없으면 0)."""
    if c not in sm.pos:
        return 0
    pos, cnt = sm.pos[c], sm.cnt[c]
    i0 = max(np.searchsorted(pos, a, side="right") - 1, 0)
    i1 = min(np.searchsorted(pos, b, side="left"), len(cnt))
    best = 0
    for i in range(i0, i1):
        if pos[i] < b and pos[i + 1] > a:            # 실제 겹침만
            best = max(best, int(cnt[i]))
    return best


def split_by_support(sms: list, c: str, a: int, b: int) -> list:
    """
    [a,b) 를 주어진 SupportMap 들 중 어느 하나라도 support 가 바뀌는 좌표에서 쪼갠다.
    반환: [(lo, hi), ...] — 각 조각 안에서는 모든 SupportMap 의 support 가 일정하다.
    """
    cuts = {a, b}
    for sm in sms:
        if c in sm.pos:
            pos = sm.pos[c]
            i0 = np.searchsorted(pos, a, side="right")
            i1 = np.searchsorted(pos, b, side="left")
            cuts.update(int(p) for p in pos[i0:i1])
    cuts = sorted(cuts)
    return [(lo, hi) for lo, hi in zip(cuts[:-1], cuts[1:]) if hi > lo]


def shared_transitions(hapstate, args, out, P, log, genome) -> pd.DataFrame:
    """
    '30x 에서 한쪽 hap 에만 있다가 비교군에서 두 hap 모두에 조립된(1->2) 영역' 이 샘플들 사이에서 공통인가.

    공유는 **실제 같은 염기에서의 support** 로 센다 (샘플별 1->2 BED 를 SupportMap 에 쌓음).
    유연성은 '넓히기' 로 준다: 각 샘플 구간을 양쪽으로 --share-slop 만큼 넓힌 뒤 쌓으면, 어떤 염기에서
    support = k 는 k 개 샘플의 1->2 구간이 그 염기에서 slop 이내에 있다는 뜻이다 (사슬 묶임 없음).

    출력:
      shared/<P><ctrl>_vs_<cmp>.1to2.ge{k}.bed / .all_of_n.bed       — slop 0 (실제 같은 염기)
      shared/<P><ctrl>_vs_<cmp>.1to2_slop.ge{k}.bed / .all_of_n.bed  — slop 적용
      tables/<P>shared_1to2_ranked.tsv — **support >= min-samples 인 영역만** (slop 기준) 을 행으로.
          좌표 = 그 조건에서 >= min-samples 인 염기 범위를 n_samples / n_comparisons 가 바뀌는 좌표에서 쪼갠 것
          (→ 두 값은 행 전체에서 성립; 최댓값 아님. 같은 원래 영역의 조각은 `block` 열로 묶임),
          bp_exact = 그 안에서 slop 0 으로도 >= min-samples 인 bp,
          n_comparisons = 행 전체에서 >= min-samples 공통인 comparison 수,
          seed 증거(seed_both_cmp / seed_both_ctrl / seed_any_ctrl), score 로 정렬
      tables/<P>shared_1to2_neighborhood.tsv — 탐색용: support >= 2 인 넓은 주변 영역 (최대 support 와 함께; 공유 범위 과장 주의)
      hapstate/<P>shared_1to2_top.bed — 순위표 영역 (4열 = comparison|score)
    """
    ctrl, slop, kmin = args.control, args.share_slop, args.min_samples
    samples = [s for s in args.samples if ctrl in hapstate.get(s, {})]
    tr_all, sm_exact_all, sm_slop_all, hs_all = {}, {}, {}, {}
    for cmp_ in args.compare:
        ss = [s for s in samples if cmp_ in hapstate[s]]
        if len(ss) < 2:
            continue
        tr = {s: clean_callset(intersect_callsets(hapstate[s][ctrl]["1"], hapstate[s][cmp_]["2"]), args.merge_gap, args.min_len)
              for s in ss}
        n = len(ss)
        sm_exact = SupportMap.from_callsets([tr[s] for s in ss])
        sm_slop = SupportMap.from_callsets([pad_callset(tr[s], slop, genome) for s in ss])
        tag = f"{P}{ctrl}_vs_{cmp_}.1to2"
        for k in range(2, n + 1):
            write_bed(sm_exact.select_all(lambda v, k=k: v >= k), out / "shared" / f"{tag}.ge{k}.bed")
            write_bed(sm_slop.select_all(lambda v, k=k: v >= k), out / "shared" / f"{tag}_slop.ge{k}.bed")
        write_bed(sm_exact.select_all(lambda v: v >= n), out / "shared" / f"{tag}.all_of_{n}.bed")
        write_bed(sm_slop.select_all(lambda v: v >= n), out / "shared" / f"{tag}_slop.all_of_{n}.bed")
        tr_all[cmp_], sm_exact_all[cmp_], sm_slop_all[cmp_], hs_all[cmp_] = tr, sm_exact, sm_slop, [hapstate[s] for s in ss]
    if not tr_all:
        return pd.DataFrame()

    # comparison 간 반복성: 각 comparison 의 (slop) >= kmin 영역을 쌓음 → 염기별 "몇 개 comparison 에서 >= kmin 공통인가"
    per_cmp_shared = {c: sm.select_all(lambda v: v >= kmin) for c, sm in sm_slop_all.items()}
    sm_cmp = SupportMap.from_callsets(list(per_cmp_shared.values()))

    def seed_cols(hs, cmp_, c, a, b):
        return dict(
            seed_both_cmp=np.mean([region_seed_frac(h[cmp_]["sm_both"], h[cmp_]["n_rep"], c, a, b) for h in hs]),
            seed_both_ctrl=np.mean([region_seed_frac(h[ctrl]["sm_both"], h[ctrl]["n_rep"], c, a, b) for h in hs]),
            seed_any_ctrl=np.mean([region_seed_frac(h[ctrl]["sm_any"], h[ctrl]["n_rep"], c, a, b) for h in hs]))

    ranked_rows, neigh_rows = [], []
    for cmp_, tr in tr_all.items():
        ss = list(tr)
        sm_exact, sm_slop, hs = sm_exact_all[cmp_], sm_slop_all[cmp_], hs_all[cmp_]
        # (a) 순위표: slop 기준 support >= kmin 인 영역(block)만. 그 안에서 n_samples 나 n_comparisons 가
        #     바뀌는 좌표마다 행을 쪼개므로, 각 행의 두 값은 **행 전체에서** 성립한다 (최댓값이 아님).
        #     같은 block 에서 나온 조각은 `block` 열(chrom:start-end)로 묶어 볼 수 있다.
        exact_k = sm_exact.select_all(lambda v: v >= kmin)
        for c, iv in per_cmp_shared[cmp_].items():
            for a0, b0 in iv:
                a0, b0 = int(a0), int(b0)
                for a, b in split_by_support([sm_slop, sm_cmp], c, a0, b0):
                    sub = {c: np.array([[a, b]])}
                    bp_exact = total_bp(intersect_callsets(sub, exact_k)) if exact_k else 0
                    sup_samples = [s for s in ss if c in tr[s] and ((tr[s][c][:, 0] - slop < b) & (tr[s][c][:, 1] + slop > a)).any()]
                    ranked_rows.append(dict(comparison=cmp_, chrom=c, start=a, end=b, bp=b - a, bp_exact=bp_exact,
                                            n_samples=max_support_in(sm_slop, c, a, b), n_comparisons=max_support_in(sm_cmp, c, a, b),
                                            block=f"{c}:{a0}-{b0}", samples=",".join(sup_samples), **seed_cols(hs, cmp_, c, a, b)))
        # (b) 탐색용 주변 영역: support >= 2 로 이어진 구간 (최대 support 를 붙이되, 전체 범위가 그 support 인 것은 아님)
        for c, iv in sm_slop.select_all(lambda v: v >= 2).items():
            for a, b in iv:
                a, b = int(a), int(b)
                neigh_rows.append(dict(comparison=cmp_, chrom=c, start=a, end=b, bp=b - a,
                                       max_n_samples=max_support_in(sm_slop, c, a, b),
                                       bp_ge_min=total_bp(intersect_callsets({c: np.array([[a, b]])}, per_cmp_shared[cmp_]))
                                       if per_cmp_shared[cmp_] else 0, **seed_cols(hs, cmp_, c, a, b)))

    neigh = pd.DataFrame(neigh_rows)
    if len(neigh):
        neigh.sort_values(["max_n_samples", "bp_ge_min"], ascending=False).to_csv(
            out / "tables" / f"{P}shared_1to2_neighborhood.tsv", sep="\t", index=False, float_format="%.3f")
    ranked = pd.DataFrame(ranked_rows)
    if not len(ranked):
        log.append(f"# shared 1->2: no region with >= {kmin} samples (within {slop} bp) in any comparison")
        return ranked
    ranked["score"] = (ranked["n_samples"] + ranked["n_comparisons"] / len(tr_all) + ranked["seed_both_cmp"] - ranked["seed_both_ctrl"])
    ranked = ranked.sort_values(["score", "bp_exact", "bp"], ascending=False).reset_index(drop=True)
    ranked = ranked[["chrom", "start", "end", "bp", "bp_exact", "comparison", "n_samples", "n_comparisons", "score",
                     "seed_both_cmp", "seed_both_ctrl", "seed_any_ctrl", "block", "samples"]]
    with open(out / "hapstate" / f"{P}shared_1to2_top.bed", "w") as fh:
        for _, r in ranked.iterrows():
            fh.write(f"{r.chrom}\t{r.start}\t{r.end}\t{r.comparison}|{r.score:.2f}\n")

    # 상세표: 순위표에서 bp_exact > 0 인 행(네 샘플이 실제 같은 염기를 공유하는 행)에 대해
    #   **모든 조건**(30x + 모든 comparison)의 seed 별 검출 상태를 확인한다 (조건 간 seed 는 짝짓지 않음; 라벨도 임의).
    #   핵심 값은 **행 좌표 [start,end) 안에서** 염기 단위로 센 bp_0hap / bp_1hap / bp_2hap (seed 마다):
    #     bp_2hap = |hap1 ∩ hap2 ∩ row|,  bp_1hap = |(hap1 ∪ hap2) ∩ row| − bp_2hap,  bp_0hap = row 길이 − |(hap1 ∪ hap2) ∩ row|
    #   → 30x 에서 bp_1hap 이 크고 비교군에서 bp_2hap 이 크면 그 염기들이 1->2 로 바뀐 것.
    #   ("hap 에 구간이 하나라도 있으면 1" 식의 셈은 두 hap 이 서로 다른 염기를 덮는 경우를 2 로 잘못 세므로 쓰지 않는다.)
    #   참고용으로 행 ± slop 과 겹치는 SD 구간 좌표(`hap1_sd_near`, `hap2_sd_near`)와 행 안의 정확한 공유 구간(`exact_shared`)도 적는다.
    #   --allow-missing 시: seed/hap 파일이 없는 칸은 NA + status (missing_seed / missing_hap1 / missing_hap2) 로 'SD 없음' 과 구분.
    #   출력:
    #   - shared_1to2_matrix.tsv     : 자세한 표. 행 = (영역, 조건, 샘플, seed). 모든 조건 포함 (`is_row_comparison` 로 그 행의 비교군 표시)
    #   - shared_1to2_detail.tsv     : 긴 형식 (hap 당 한 줄, status = observed / no_overlap / missing_file)
    #   - shared_1to2_conditions.tsv : 간단한 표. 행 = (영역, 조건). 조회 영역 = **exact_shared** (slop 없는 정확한 공유 좌표, `query`),
    #                                  상태 = **기존 hap 상태** (hapstate["2"] / ["1"]: replicate >= k_call 합의) 를 그 좌표에 적용.
    #                                  조회 영역 전체가 한 상태면 0/1/2, 섞이면 mixed (+ mixed_detail 에 상태별 비율).
    #                                  n_state0/1/2, n_mixed, n_na 집계. "40x 에서만 4/4 인데 50x 에서는 어떤가" 를 한 줄로 읽는 용도.
    #                                  (행 전체 bp 의 argmax 같은 새 기준은 쓰지 않음 → hap_transition 과 같은 뜻.)
    #   - 순위표 frac2_ctrl / frac2_cmp / frac1_ctrl / frac1_cmp : 30x 와 그 행의 비교군에 대한 샘플·seed 별 분율 요약.
    DETAIL_COLS = ["block", "chrom", "row_start", "row_end", "comparison", "condition", "sample", "seed", "hap",
                   "status", "sd_start", "sd_end", "overlap_bp"]
    MATRIX_COLS = ["block", "chrom", "row_start", "row_end", "exact_shared", "comparison", "condition", "is_row_comparison",
                   "sample", "seed", "status", "bp_0hap", "bp_1hap", "bp_2hap", "frac_2hap", "frac_1hap",
                   "hap1_sd_near", "hap2_sd_near"]
    COND_COLS = ["block", "chrom", "row_start", "row_end", "bp", "bp_exact", "query", "query_bp", "comparison", "condition",
                 "is_row_comparison", "n_samples", "n_state0", "n_state1", "n_state2", "n_mixed", "n_na", "mean_frac_2hap",
                 "sample_states", "sample_frac_2hap", "mixed_detail"]

    want_haps = sorted(int(h) for h in getattr(args, "haps", (1, 2)))
    want_seeds = [int(x) for x in getattr(args, "seeds", [])]
    all_conds = [ctrl] + [c for c in args.compare if c != ctrl]

    def seed_cell(ph, chrom, start, end, lo, hi):
        """한 (조건, 샘플, seed) 의 hap 파일들 ph={hap: callset} 에 대해 행 안의 bp_0/1/2 와 주변 좌표. 누락 hap 은 NA."""
        near, clipped, missing, det = {}, {}, [], []
        for h in want_haps:
            if h not in ph:
                near[h] = "."; missing.append(h)
                det.append(dict(hap=h, status="missing_file", sd_start="", sd_end="", overlap_bp=""))
                continue
            iv = ph[h].get(chrom, np.empty((0, 2), dtype=np.int64))
            hit = iv[(iv[:, 0] < hi) & (iv[:, 1] > lo)] if len(iv) else iv
            if len(hit) == 0:
                det.append(dict(hap=h, status="no_overlap", sd_start="", sd_end="", overlap_bp=0))
            for a, b in hit:
                det.append(dict(hap=h, status="observed", sd_start=int(a), sd_end=int(b),
                                overlap_bp=max(0, min(int(b), end) - max(int(a), start))))
            near[h] = ";".join(f"{int(a)}-{int(b)}" for a, b in hit) or "."
            clipped[h] = hit
        if missing or len(want_haps) != 2:
            return dict(status="missing_hap" + "".join(map(str, missing)), bp_0hap="", bp_1hap="", bp_2hap="",
                        frac_2hap="", frac_1hap="", hap1_sd_near=near.get(1, "."), hap2_sd_near=near.get(2, ".")), det
        h1, h2 = clipped[want_haps[0]], clipped[want_haps[1]]
        L = end - start
        row_cs = {chrom: np.array([[start, end]])}
        bp2 = total_bp(intersect_callsets(intersect_callsets({chrom: h1}, {chrom: h2}), row_cs)) if len(h1) and len(h2) else 0
        bp_u = total_bp(intersect_callsets(union_many([{chrom: h1}, {chrom: h2}]), row_cs)) if (len(h1) or len(h2)) else 0
        bp1, bp0 = bp_u - bp2, L - bp_u
        return dict(status="observed", bp_0hap=bp0, bp_1hap=bp1, bp_2hap=bp2,
                    frac_2hap=round(bp2 / L, 3), frac_1hap=round(bp1 / L, 3),
                    hap1_sd_near=near[1], hap2_sd_near=near[2]), det

    sel = ranked[ranked.bp_exact > 0]
    detail, matrix, cond_rows, frac = [], [], [], {}
    for idx, r in sel.iterrows():
        ss = list(tr_all[r.comparison])
        lo, hi = r.start - slop, r.end + slop
        exact_k = sm_exact_all[r.comparison].select_all(lambda v: v >= kmin).get(r.chrom, np.empty((0, 2), dtype=np.int64))
        ex = exact_k[(exact_k[:, 0] < r.end) & (exact_k[:, 1] > r.start)] if len(exact_k) else exact_k
        exact_shared = ";".join(f"{max(int(a), r.start)}-{min(int(b), r.end)}" for a, b in ex) or "."
        # 간단한 표의 조회 영역 = exact_shared (slop 없이 >= min-samples 인 정확한 좌표). 행 전체(slop 포함)가 아님.
        q_cs = {r.chrom: np.array([[max(int(a_), r.start), min(int(b_), r.end)] for a_, b_ in ex], dtype=np.int64)} if len(ex) else {}
        q_bp = total_bp(q_cs) if q_cs else 0
        summ = {}
        for cond in all_conds:
            states, fr2, fr1, summ_f2, summ_f1 = [], [], [], [], []
            for s in ss:
                is_missing_cond = cond not in hapstate.get(s, {})
                raw = {} if is_missing_cond else dict(hapstate[s][cond].get("raw", []))
                # ---- (a) 간단한 표: 기존 hap 상태(replicate >= k_call 합의; hapstate["2"], ["1"]) 를 exact_shared 에 적용 ----
                if is_missing_cond or not q_bp:
                    states.append(f"{s}=NA"); fr2.append(f"{s}=NA")
                else:
                    hs = hapstate[s][cond]
                    bp2 = total_bp(intersect_callsets(hs["2"], q_cs)) if hs["2"] else 0
                    bp1 = total_bp(intersect_callsets(hs["1"], q_cs)) if hs["1"] else 0
                    bp0 = q_bp - bp2 - bp1
                    st = "2" if bp2 == q_bp else "1" if bp1 == q_bp else "0" if bp0 == q_bp else "mixed"
                    states.append(f"{s}={st}"); fr2.append(f"{s}={bp2 / q_bp:.2f}")
                    if st == "mixed":
                        fr1.append(f"{s}=0:{bp0 / q_bp:.2f}/1:{bp1 / q_bp:.2f}/2:{bp2 / q_bp:.2f}")
                # ---- (b) 자세한 표: seed/hap 별 원자료 (행 전체 좌표 기준; 참고용) ----
                seeds_here = want_seeds or sorted(raw)
                f2s, f1s = [], []
                for seed in seeds_here:
                    base = dict(block=r.block, chrom=r.chrom, row_start=r.start, row_end=r.end, comparison=r.comparison,
                                condition=cond, sample=s, seed=seed)
                    ph = raw.get(seed)
                    if ph is None:
                        for h in want_haps:
                            detail.append(dict(base, hap=h, status="missing_file", sd_start="", sd_end="", overlap_bp=""))
                        matrix.append(dict(base, exact_shared=exact_shared, is_row_comparison=(cond == r.comparison),
                                           status="missing_condition" if is_missing_cond else "missing_seed",
                                           bp_0hap="", bp_1hap="", bp_2hap="", frac_2hap="", frac_1hap="",
                                           hap1_sd_near=".", hap2_sd_near="."))
                        f2s.append(f"{seed}=NA"); f1s.append(f"{seed}=NA")
                        continue
                    cell, det = seed_cell(ph, r.chrom, int(r.start), int(r.end), lo, hi)
                    detail.extend(dict(base, **d) for d in det)
                    matrix.append(dict(base, exact_shared=exact_shared, is_row_comparison=(cond == r.comparison), **cell))
                    if cell["status"] == "observed":
                        f2s.append(f"{seed}={cell['frac_2hap']:.2f}"); f1s.append(f"{seed}={cell['frac_1hap']:.2f}")
                    else:
                        f2s.append(f"{seed}=NA"); f1s.append(f"{seed}=NA")
                summ_f2.append(f"{s}:{','.join(f2s)}"); summ_f1.append(f"{s}:{','.join(f1s)}")
            n_by = {k: sum(1 for x in states if x.endswith(f"={k}")) for k in ("0", "1", "2", "mixed", "NA")}
            vals = [float(x.split("=")[1]) for x in fr2 if not x.endswith("=NA")]
            cond_rows.append(dict(block=r.block, chrom=r.chrom, row_start=r.start, row_end=r.end, bp=r.bp, bp_exact=r.bp_exact,
                                  query=exact_shared, query_bp=q_bp,
                                  comparison=r.comparison, condition=cond, is_row_comparison=(cond == r.comparison),
                                  n_samples=len(ss), n_state0=n_by["0"], n_state1=n_by["1"], n_state2=n_by["2"],
                                  n_mixed=n_by["mixed"], n_na=n_by["NA"],
                                  mean_frac_2hap=round(float(np.mean(vals)), 3) if vals else "",
                                  sample_states=",".join(states), sample_frac_2hap=",".join(fr2),
                                  mixed_detail=",".join(fr1) or "."))
            summ[cond] = ("; ".join(summ_f2), "; ".join(summ_f1))
        frac[idx] = (summ[ctrl][0], summ[r.comparison][0], summ[ctrl][1], summ[r.comparison][1])
    for j, col in enumerate(["frac2_ctrl", "frac2_cmp", "frac1_ctrl", "frac1_cmp"]):
        ranked[col] = [frac.get(i, ("", "", "", ""))[j] for i in ranked.index]
    ranked.to_csv(out / "tables" / f"{P}shared_1to2_ranked.tsv", sep="\t", index=False, float_format="%.3f")
    pd.DataFrame(detail, columns=DETAIL_COLS).to_csv(out / "tables" / f"{P}shared_1to2_detail.tsv", sep="\t", index=False)
    pd.DataFrame(matrix, columns=MATRIX_COLS).to_csv(out / "tables" / f"{P}shared_1to2_matrix.tsv", sep="\t", index=False)
    pd.DataFrame(cond_rows, columns=COND_COLS).to_csv(out / "tables" / f"{P}shared_1to2_conditions.tsv", sep="\t", index=False)
    log.append(f"# shared 1->2: {len(ranked)} regions with >= {kmin} samples within {slop} bp (per comparison); "
               f"exploratory >= 2 neighborhoods in tables/{P}shared_1to2_neighborhood.tsv")
    return ranked


GAIN_TR = ["1->2", "0->2", "0->1"]     # hap 수가 느는 전이 (1->2 가 'haplotype 완성', 0->x 가 '새 위치')
LOSS_TR = ["2->1", "2->0", "1->0"]
TR_COL = {"1->2": "#5b2a86", "0->2": "#e67e22", "0->1": "#f5c16c", "2->1": "#7fa7d9", "2->0": "#2a78d6", "1->0": "#b9cbe6"}


def summarize_transitions(trans: pd.DataFrame, args) -> pd.DataFrame:
    """comparison 별로 전이 bp 의 샘플 평균/SD 와, 같은 방향(gain / loss) 합 대비 % 를 만든다."""
    if not len(trans):
        return pd.DataFrame()
    rows = []
    for cmp_ in args.compare:
        t = trans[trans.comparison == cmp_]
        if not len(t):
            continue
        gain_tot = sum(t[f"{k}_bp"] for k in GAIN_TR)
        loss_tot = sum(t[f"{k}_bp"] for k in LOSS_TR)
        row = dict(comparison=cmp_, n_samples=len(t))
        for k in GAIN_TR + LOSS_TR:
            v = t[f"{k}_bp"]
            tot = gain_tot if k in GAIN_TR else loss_tot
            row[f"{k}_mean_bp"] = v.mean()
            row[f"{k}_sd_bp"] = v.std(ddof=1) if len(v) > 1 else np.nan
            row[f"{k}_pct"] = (100 * v / tot.replace(0, np.nan)).mean()
        row["gain_total_mean_bp"] = gain_tot.mean()
        row["loss_total_mean_bp"] = loss_tot.mean()
        if "1->2_strict_bp" in t:
            row["1->2_strict_mean_bp"] = t["1->2_strict_bp"].mean()     # 엄격 정의 (보조)
        rows.append(row)
    return pd.DataFrame(rows)


def make_transition_figure(out, P, args, trans, summ):
    """
    2 x 2 패널. 행 = hap 수가 느는 전이 / 줄어드는 전이, 열 = HiFi only / HiFi + HiC.
    각 패널 x 축 = HiFi coverage, 막대 = 전이 종류 (샘플 평균 ± SD, 점 = 샘플), 막대 위 % = 그 방향 합 대비.
    1->2 (보라) 가 압도적이면 "새 위치가 아니라 haplotype 완성" 이 한눈에 보임. y 축은 네 패널 공유.
    """
    if not len(summ):
        return
    cm = summ.set_index("comparison")
    groups = [("HiFi only", [c for c in args.compare if not c.endswith("_hic") and c in cm.index]),
              ("HiFi + HiC", [c for c in args.compare if c.endswith("_hic") and c in cm.index])]
    groups = [g for g in groups if g[1]]
    if not groups:
        return
    rng = np.random.default_rng(0)
    legend_width = 2.8  # inches reserved for the two row legends
    fig_width = 5.2 * len(groups) + 1 + legend_width
    fig, axes = plt.subplots(
        2, len(groups), figsize=(fig_width, 7.4), sharey=True, squeeze=False
    )
    for col, (gname, cmps) in enumerate(groups):
        x = np.arange(len(cmps))
        for row, (keys, ttl) in enumerate(((GAIN_TR, "SD gaining haplotype copies"), (LOSS_TR, "SD losing haplotype copies"))):
            ax = axes[row][col]
            w = 0.8 / len(keys)
            for i, k in enumerate(keys):
                off = (i - (len(keys) - 1) / 2) * w
                mean = cm.loc[cmps, f"{k}_mean_bp"].to_numpy() / 1e3
                sd = cm.loc[cmps, f"{k}_sd_bp"].fillna(0).to_numpy() / 1e3
                ax.bar(x + off, mean, w, yerr=sd, capsize=3, color=TR_COL[k], label=k, zorder=2)
                for j, cmp_ in enumerate(cmps):
                    v = trans[trans.comparison == cmp_][f"{k}_bp"].to_numpy() / 1e3
                    ax.scatter(x[j] + off + rng.uniform(-w / 5, w / 5, len(v)), v, s=9, color="black", alpha=0.5, zorder=3)
                    if keys is GAIN_TR:
                        ax.text(x[j] + off, mean[j] + sd[j], f"{cm.loc[cmp_, f'{k}_pct']:.0f}%",
                                ha="center", va="bottom", fontsize=7)
            ax.set_xticks(x)
            ax.set_xticklabels([re.sub(r"_hic$", "", c) for c in cmps])   # 열 제목이 HiC 여부를 말하므로 눈금은 coverage 만
            ax.set_xlabel("HiFi coverage")
            ax.set_title(f"{gname}: {ttl}", loc="left", fontweight="bold", fontsize=10)
            ax.grid(axis="y", color="#e5e5e5", zorder=0)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            if col == 0:
                ax.set_ylabel("bp (kb)")
    fig.suptitle(
        f"{args.sd_type.capitalize()} SD",
        fontsize=18, fontweight="bold", color="black", x=0.5, ha="center"
    )
    plot_right = 1 - legend_width / fig_width
    fig.tight_layout(rect=(0, 0, plot_right, 0.95))

    # Use one shared legend per row, with the same x in figure coordinates.
    legend_x = plot_right + 0.01
    for row in range(2):
        handles, labels = axes[row, 0].get_legend_handles_labels()
        fig.legend(
            handles, labels,
            loc="upper left",
            bbox_to_anchor=(legend_x, axes[row, 0].get_position().y1),
            bbox_transform=fig.transFigure,
            borderaxespad=0,
            frameon=False, fontsize=8,
            title=f"haps with SD: {args.control} \u2192 comparison",
            title_fontsize=8,
        )
    fig.savefig(out / "figures" / f"{P}hap_transition.pdf")
    plt.close(fig)


# ============================================================================
# [5] 샘플 간 공통 + permutation
# ============================================================================
def shared_block(css, tag, direction, cmp_, args, genome, rng, out, background=None) -> dict:
    """
    샘플별 callset 들을 겹쳐 >=2, >=3, ..., 전원 공통 BED 를 쓰고, bp 표와 permutation 결과를 돌려준다.
    permutation: 각 샘플의 구간을 같은 길이로 유전체에 무작위 배치한 뒤 같은 통계를 계산. >=min_samples 와 전원 둘 다.
    주의: 귀무가설이 '유전체 아무 데나' 라서 SD 가 몰린 영역만으로도 enrichment 가 커진다 → baseline 행과 비교해서 읽을 것.
    """
    n = len(css)
    sm = SupportMap.from_callsets(css)
    sm.to_bed(out / "shared" / f"{tag}.nsamples.bed")
    for k in range(2, n + 1):
        write_bed(sm.select_all(lambda v, k=k: v >= k), out / "shared" / f"{tag}.ge{k}.bed")
    write_bed(sm.select_all(lambda v: v >= n), out / "shared" / f"{tag}.all_of_{n}.bed")   # n = 실제 처리된 샘플 수
    lv = sm.bp_by_level(n)
    union = sum(lv.values())
    obs_min = sum(v for k, v in lv.items() if k >= args.min_samples)
    obs_all = lv.get(n, 0)
    row = dict(direction=direction, comparison=cmp_, n_samples=n, union_bp=union,
               **{f"bp_in_{k}_samples": lv.get(k, 0) for k in range(1, n + 1)},
               shared_bp=obs_min, shared_frac=obs_min / union if union else np.nan,
               shared_all_bp=obs_all, shared_all_frac=obs_all / union if union else np.nan)
    if args.permutations > 0:
        null_min, null_all = [], []
        try:
            for _ in range(args.permutations):
                sh = SupportMap.from_callsets([shuffle_callset(cs, genome, rng, background) for cs in css])
                lvp = sh.bp_by_level(n)
                null_min.append(sum(v for k, v in lvp.items() if k >= args.min_samples))
                null_all.append(lvp.get(n, 0))
        except PermutationInfeasible as e:
            # 실패한 배치를 통계에 섞지 않는다: p 를 내지 않고 사유만 기록
            row["perm_note"] = f"permutation not computed: {e}"
            return row
        for name, obs, null in (("", obs_min, np.array(null_min, float)), ("_all", obs_all, np.array(null_all, float))):
            row[f"perm_mean{name}_bp"] = null.mean()
            row[f"enrichment{name}"] = obs / null.mean() if null.mean() > 0 else (np.inf if obs > 0 else np.nan)
            row[f"perm_p{name}"] = (1 + (null >= obs).sum()) / (1 + len(null))   # 단측: 관측 >= 무작위
    return row


# ============================================================================
# [5] permutation : 샘플 간 공통 gained bp 가 우연보다 큰가
# ============================================================================
class PermutationInfeasible(Exception):
    """무작위 배치로 원본의 covered bp 를 보존할 수 없을 때 (배경이 너무 작거나 꽉 찬 경우)."""


def shuffle_callset(cs: dict, genome: dict, rng: np.random.Generator, background: dict | None = None,
                    retries: int = 5) -> dict:
    """
    같은 개수·길이의 구간을 **서로 겹치지 않게** 무작위 위치에 놓는다 (bedtools shuffle -noOverlapping 과 같은 뜻).
      background=None : 유전체 전체 (각 chrom 이 빈 구간)
      background=callset : 그 구간들 안에서만
    방법 (빈 구간 분할): 배경을 '빈 구간' 목록으로 두고, 구간 하나를 놓을 때마다 놓을 수 있는 빈 구간 중
    하나를 (가능한 시작점 수에 비례해) 골라 시작점을 균일하게 뽑은 뒤, 그 빈 구간을 좌·우 두 조각으로 쪼갠다.
    → 겹침이 생길 수 없고, 모든 구간이 들어가면 covered bp 가 원본과 정확히 같다.
    긴 구간부터 놓는다 (큰 조각이 들어갈 자리를 먼저 확보). 어떤 구간도 들어갈 빈 자리가 없으면
    순서를 바꿔 다시 시도하고(retries), 끝내 안 되면 PermutationInfeasible 을 올린다 —
    실패한 배치를 통계에 섞지 않기 위해서다.
    """
    lens = np.concatenate([iv[:, 1] - iv[:, 0] for iv in cs.values()]).astype(np.int64) if cs else np.array([], dtype=np.int64)
    target = int(lens.sum())
    if background is None:
        base_free = [(c, 0, int(L)) for c, L in genome.items()]
    else:
        base_free = [(c, int(a), int(b)) for c, iv in background.items() for a, b in iv]
    if len(lens) and lens.max() > max((b - a for _, a, b in base_free), default=0):
        raise PermutationInfeasible(f"an interval of {int(lens.max())} bp is longer than every background segment")

    for attempt in range(retries):
        order = np.sort(lens)[::-1] if attempt == 0 else rng.permutation(lens)   # 1차: 긴 것부터, 이후: 무작위 순서
        free = list(base_free)
        placed = defaultdict(list)
        ok = True
        for L in order:
            L = int(L)
            flen = np.fromiter((b - a for _, a, b in free), dtype=np.int64, count=len(free))
            w = np.clip(flen - L + 1, 0, None).astype(float)      # 각 빈 구간에서 가능한 시작점 수
            if w.sum() == 0:
                ok = False
                break
            i = int(rng.choice(len(free), p=w / w.sum()))
            c, a, b = free[i]
            s0 = int(rng.integers(a, b - L + 1))                      # 마지막 가능한 시작점(b-L) 포함
            placed[c].append((s0, s0 + L))
            free[i] = (c, a, s0)                                      # 왼쪽 남은 조각 (길이 0 이어도 무해)
            free.append((c, s0 + L, b))                               # 오른쪽 남은 조각
        if ok:
            out = {c: merge_intervals(np.asarray(v, dtype=np.int64)) for c, v in placed.items()}
            if total_bp(out) != target:                               # 보존 검증 (설계상 항상 같아야 함)
                raise PermutationInfeasible(f"covered bp changed after placement ({total_bp(out)} != {target})")
            return out
    raise PermutationInfeasible(f"could not place all intervals without overlap after {retries} attempts "
                                f"(background {sum(b - a for _, a, b in base_free):,} bp, intervals {target:,} bp)")


def shared_bp(callsets: list, min_n: int) -> int:
    sm = SupportMap.from_callsets(callsets)
    return total_bp(sm.select_all(lambda n: n >= min_n))


# ============================================================================
# main
# ============================================================================
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sd-type", default="intra", help="접두어로만 사용 (intra / inter)")
    ap.add_argument("--nohic-dir", type=Path, required=True)
    ap.add_argument("--hic-dir", type=Path, required=True)
    ap.add_argument("--pattern", default="auto",
                    help="파일 찾기. 기본 auto = 정확히 <name> 인 파일, 없으면 <name>.* (단일 일치만 허용). "
                         "직접 주려면 '{name}.bed' 처럼 {name} 을 포함한 glob")
    ap.add_argument("--genome", type=Path, help="chrom sizes (chrom<TAB>length). fai 도 됨")
    ap.add_argument("--samples", nargs="+", default=SAMPLES_DEFAULT)
    ap.add_argument("--seeds", nargs="+", type=int, default=SEEDS_DEFAULT)
    ap.add_argument("--haps", nargs="+", type=int, default=[1, 2])
    ap.add_argument("--control", default="30x")
    ap.add_argument("--compare", nargs="+", default=["30x_hic", "40x", "40x_hic", "50x", "50x_hic"])
    ap.add_argument("--trajectory-anchor", default="30x=1",
                    help="hap 상태 경로 표의 기준: '조건=상태'. 기본 30x=1 = 30x 에서 한 hap 만 SD 인 염기만 추적. 'none' 이면 기준 없음")
    ap.add_argument("--trajectories", nargs="+", default=["40x,50x", "30x_hic,40x_hic,50x_hic"],
                    help="기준 염기들이 거치는 조건 순서 (쉼표 구분). 예 '40x,50x' → 상태 2/2, 2/1, 1/2 … "
                         "여기 적힌 조건은 --control/--compare 에 있어야 로드됨 (없으면 그 경로는 건너뜀)")
    ap.add_argument("--hap-mode", choices=["union", "intersect", "separate"], default="union",
                    help="union(기본): seed 마다 hap1∪hap2 → gained = CHM13 상 '새 SD 위치'. "
                         "intersect: 두 hap 모두에서 SD 인 영역 → gained 에 1->2(haplotype 완성) 가 섞임. "
                         "haplotype 완성은 모드와 무관하게 hap_transition 표가 따로 계산함")
    ap.add_argument("--k-cmp", type=int, default=2, help="gained: 비교군에서 >= 이 개수의 replicate (기본 2/3)")
    ap.add_argument("--max-ctrl", type=int, default=1,
                    help="gained: 대조군에서 <= 이 개수의 replicate (기본 1 = '불리지 않음'; 0 이면 흔적도 없던 영역만)")
    ap.add_argument("--k-call", type=int, default=2, help="조건별 'SD 로 부른다' 기준 replicate 수 (재현성 표·기준 bp)")
    ap.add_argument("--min-len", type=int, default=1000, help="gained/lost 최소 길이 (bp; merge-gap 묶음의 bp 합 기준)")
    ap.add_argument("--merge-gap", type=int, default=1000,
                    help="길이 판정용 묶음 거리: 이 거리 이내의 조각들은 bp 합으로 min-len 을 판정. "
                         "조각은 원래 모양대로 저장되고 중간 염기는 bp 에 포함되지 않음. 0 = 조각별 판정")
    ap.add_argument("--min-samples", type=int, default=4,
                    help="'샘플 간 공통' 기준 (>= N 샘플; 기본 4 = 전원). BED 는 >=2, >=3, 전원 모두 저장되고 "
                         "permutation p 는 >=min-samples 와 전원 둘 다 계산")
    ap.add_argument("--hic-ref", default="30x_hic", help="profile: control 과 같은 depth 의 HiC 조건 (A)")
    ap.add_argument("--depth-ref", default="50x", help="profile: HiC 없는 최대 depth 조건 (B)")
    ap.add_argument("--permutations", type=int, default=0, help="샘플 간 공통 bp 의 permutation 횟수 (0 = 생략)")
    ap.add_argument("--share-slop", type=int, default=5000,
                    help="샘플 공통 1->2 후보를 묶을 때 허용하는 간격 (bp). assembly 마다 경계가 달라 느슨하게 묶음")
    ap.add_argument("--background", type=Path,
                    help="permutation 배경 BED 를 직접 지정 (실행 간 비교를 위해 배경을 고정할 때). 없으면 이번 실행의 "
                         "샘플·조건에서 SD 로 불린 영역의 합집합을 쓰고 tables/<prefix>null_background.bed 로 저장")
    ap.add_argument("--null", choices=["sd", "genome"], default="sd",
                    help="permutation 배경. sd(기본) = 어느 조건·샘플에서든 SD 로 불린 적 있는 영역 안에서만 무작위 배치 "
                         "(SD 가 몰린 자리라는 사실을 보존). genome = 유전체 전체 (느슨한 탐색용)")
    ap.add_argument("--allow-missing", action="store_true",
                    help="seed/hap 파일이 없어도 계속 진행 (기본: 중단. replicate 수가 달라지면 '>=2/3' 의 뜻이 바뀌므로)")
    ap.add_argument("--no-shared", action="store_true",
                    help="샘플 간 공통 / profile 분석([5],[6b]) 을 건너뜀 (샘플별 결과만 필요할 때)")
    ap.add_argument("--seed", type=int, default=0, help="permutation 난수 seed")
    ap.add_argument("--out", type=Path, default=Path("sd_diff_out"))
    args = ap.parse_args()

    global ALLOW_MISSING
    ALLOW_MISSING = args.allow_missing
    out = args.out
    P = f"{args.sd_type}."                      # 파일 접두어
    # 입력으로 쓰는 배경 BED 는 출력 정리 **전에** 읽어 둔다 (출력 폴더 안의 이전 배경 파일을 다시 넘길 수 있도록)
    PRELOADED_BACKGROUND = load_callset(args.background) if args.background else None
    if args.background and not PRELOADED_BACKGROUND:
        sys.exit(f"--background {args.background}: no intervals read")
    # genome 파일도 출력 정리 전에 읽고 검증
    PRELOADED_GENOME = {}
    if args.genome:
        if not args.genome.is_file():
            sys.exit(f"--genome {args.genome}: file not found (nothing was changed in {out})")
        with open(args.genome) as fh:
            for ln, line in enumerate(fh, 1):
                f = line.split()
                if len(f) < 2:
                    continue
                try:
                    L = int(f[1])
                except ValueError:
                    sys.exit(f"--genome {args.genome}:{ln}: length '{f[1]}' is not an integer (nothing was changed in {out})")
                if L <= 0:
                    sys.exit(f"--genome {args.genome}:{ln}: non-positive length for {f[0]} (nothing was changed in {out})")
                PRELOADED_GENOME[f[0]] = L
        if not PRELOADED_GENOME:
            sys.exit(f"--genome {args.genome}: no chromosomes read (nothing was changed in {out})")
    dirs = dict(nohic=args.nohic_dir, hic=args.hic_dir)
    conds = [args.control] + list(args.compare)
    # 모든 입력 파일의 존재를 **출력 정리 전에** 확인 (입력이 빠졌을 때 이전 결과가 지워진 채 중단되지 않도록)
    missing = [assembly_name(s_, c_, sd_, h_) for s_ in args.samples for c_ in conds for sd_ in args.seeds for h_ in args.haps
               if find_file(dirs, c_, assembly_name(s_, c_, sd_, h_), args.pattern) is None]
    if missing and not args.allow_missing:
        sys.exit(f"{len(missing)} input file(s) missing, nothing was changed in {out}. First few: {missing[:5]} "
                 f"(use --allow-missing to continue; support thresholds then apply to fewer replicates)")
    for sub in ("support", "diff", "shared", "profile", "hapstate", "tables", "figures"):
        (out / sub).mkdir(parents=True, exist_ok=True)
        # 같은 접두어의 이전 결과를 지워서, 설정을 바꿔 재실행했을 때 옛 파일(.ge4.bed 등)이 남지 않게 함
        for old in (out / sub).glob(f"{P}*"):
            old.unlink()
    for old in out.glob(f"{P}report.txt"):
        old.unlink()
    # profile 분류에 쓰는 조건 그룹 (compare 목록에 있는 것만)
    args.depth_conds = [c for c in args.compare if not c.endswith("_hic")]                 # 40x, 50x
    args.hicdepth_conds = [c for c in args.compare if c.endswith("_hic") and c != args.hic_ref]  # 40x_hic, 50x_hic
    log = [f"# sd_diff  sd-type={args.sd_type}  control={args.control}  compare={args.compare}",
           f"# hap-mode={args.hap_mode}  gained: s_cmp>={args.k_cmp} & s_ctrl<={args.max_ctrl}  "
           f"min-len={args.min_len} merge-gap={args.merge_gap}"]
    rng = np.random.default_rng(args.seed)

    # ---- genome ------------------------------------------------------------
    genome = PRELOADED_GENOME

    # ---- [2]+[3] 조건별 SupportMap -----------------------------------------
    # support[sample][cond] = SupportMap (bp 마다 0..n_rep)
    support, n_rep = {}, {}
    # hapstate[sample][cond] = {"1": callset(한쪽 hap 에만 SD), "2": callset(두 hap 모두 SD), "any": 합집합}
    #   → "30x 에서 한쪽 hap 에만 있다가 비교군에서 두 hap 모두에 조립된 SD" (1→2 전이) 를 위치로 보여주기 위한 자료
    hapstate = {}
    repro_rows = []
    for s in args.samples:
        support[s], n_rep[s], hapstate[s] = {}, {}, {}
        for cond in conds:
            per_seed = load_replicates(s, cond, args.seeds, args.haps, dirs, args.pattern, log)
            reps = combine_haps(per_seed, args.hap_mode, s, cond, log)
            if not reps:
                log.append(f"[warn] {s} {cond}: no replicate → skipped")
                continue
            sm = SupportMap.from_callsets(reps)
            support[s][cond], n_rep[s][cond] = sm, len(reps)
            # hap 상태: union 과 intersect 를 각각 replicate 다수결(>= k_call) 로 부른 뒤
            #   state 2 = intersect 에서 불림, state 1 = union 에서만 불림
            u_reps = combine_haps(per_seed, "union", s, cond, [])
            i_reps = combine_haps(per_seed, "intersect", s, cond, [])
            any_ = SupportMap.from_callsets(u_reps).select_all(lambda n: n >= args.k_call) if u_reps else {}
            both = SupportMap.from_callsets(i_reps).select_all(lambda n: n >= args.k_call) if i_reps else {}
            # 엄격한 1-hap 상태 (보조): '정확히 한 hap 에서만 SD' 인 seed 가 >= k_call 이고, 두 hap 모두인 seed 는 0
            # seed 별 (hap1∪hap2) − (hap1∩hap2): 두 hap 파일이 모두 있는 seed 에서만 (per_seed 기준으로 직접 대응)
            one_reps = [subtract_callsets(union_many(list(ph.values())), intersect_two(*ph.values()))
                        for _, ph in per_seed if len(ph) == 2]
            one_strict = SupportMap.from_callsets(one_reps).select_all(lambda n: n >= args.k_call) if one_reps else {}
            both_any = SupportMap.from_callsets(i_reps).select_all(lambda n: n >= 1) if i_reps else {}
            one_strict = subtract_callsets(one_strict, both_any)
            hapstate[s][cond] = {"2": both, "1": subtract_callsets(any_, both), "any": any_, "1_strict": one_strict,
                                 "sm_any": SupportMap.from_callsets(u_reps) if u_reps else SupportMap(),
                                 "sm_both": SupportMap.from_callsets(i_reps) if i_reps else SupportMap(),
                                 "n_rep": len(u_reps),
                                 "raw": per_seed}        # [(seed, {hap: callset}), ...] — 공유 1->2 상세표용 원자료
            write_hapstate_bed(hapstate[s][cond], out / "hapstate" / f"{P}{s}.{cond}.hapstate.bed")
            sm.to_bed(out / "support" / f"{P}{s}.{cond}.support.bed")
            lv = sm.bp_by_level(len(reps))
            union_bp = sum(lv.values())
            row = dict(sample=s, condition=cond, n_rep=len(reps), union_bp=union_bp,
                       called_bp=sum(v for k, v in lv.items() if k >= args.k_call))
            for k in range(1, len(reps) + 1):
                row[f"bp_support{k}"] = lv.get(k, 0)
            row["frac_unstable"] = (sum(v for k, v in lv.items() if k < args.k_call) / union_bp) if union_bp else np.nan
            repro_rows.append(row)
            if not genome:   # genome 없으면 데이터로 chrom 길이 추정
                for c in sm.pos:
                    genome[c] = max(genome.get(c, 0), int(sm.pos[c][-1]))
    if not args.genome:
        log.append("[warn] --genome 없음: chrom 길이를 데이터 최대 좌표로 추정 (permutation 에 영향)")
    repro = pd.DataFrame(repro_rows)
    repro.to_csv(out / "tables" / f"{P}reproducibility.tsv", sep="\t", index=False)

    # ---- [4] 샘플별 control vs comparison ----------------------------------
    gained, lost = defaultdict(dict), defaultdict(dict)   # [cmp][sample] = callset (strict + weak)
    gained_strict, lost_strict = defaultdict(dict), defaultdict(dict)
    diff_rows = []
    for s in args.samples:
        if args.control not in support[s]:
            continue
        ctrl = support[s][args.control]
        for cmp_ in args.compare:
            if cmp_ not in support[s]:
                continue
            jt = joint_table(ctrl, support[s][cmp_])
            tag = f"{P}{s}.{args.control}_vs_{cmp_}"
            jt.to_csv(out / "diff" / f"{tag}.joint.tsv", sep="\t", index=False)
            g = df_to_callset(jt[(jt.s_cmp >= args.k_cmp) & (jt.s_ctrl <= args.max_ctrl)], args.merge_gap, args.min_len)
            l = df_to_callset(jt[(jt.s_ctrl >= args.k_cmp) & (jt.s_cmp <= args.max_ctrl)], args.merge_gap, args.min_len)
            # strict = 반대 조건에서 0/3 (흔적도 없던 영역 → '새로 검출' 이라 부를 수 있는 것)
            # weak   = 반대 조건에서 1..max_ctrl/3 (이미 가끔 잡히던 영역 → '안정화' 이지 '새 발견' 은 아님)
            # 길이 필터는 gained/lost 전체에 한 번만 적용하고, 통과한 bp 를 반대 조건의 support 로 나눈다
            # (범주마다 따로 필터하면 strict 600 bp + weak 600 bp 가 둘 다 탈락해 strict+weak != gained 가 됨)
            g_strict = intersect_callsets(g, df_to_callset(jt[(jt.s_cmp >= args.k_cmp) & (jt.s_ctrl == 0)], 0, 0))
            g_weak = subtract_callsets(g, g_strict)
            l_strict = intersect_callsets(l, df_to_callset(jt[(jt.s_ctrl >= args.k_cmp) & (jt.s_cmp == 0)], 0, 0))
            l_weak = subtract_callsets(l, l_strict)
            gained[cmp_][s], lost[cmp_][s] = g, l
            gained_strict[cmp_][s], lost_strict[cmp_][s] = g_strict, l_strict
            write_bed(g, out / "diff" / f"{tag}.gained.bed")
            write_bed(l, out / "diff" / f"{tag}.lost.bed")
            write_bed(g_strict, out / "diff" / f"{tag}.gained_strict.bed")
            write_bed(g_weak, out / "diff" / f"{tag}.gained_weak.bed")
            write_bed(l_strict, out / "diff" / f"{tag}.lost_strict.bed")
            write_bed(l_weak, out / "diff" / f"{tag}.lost_weak.bed")
            w = jt.end - jt.start
            ctrl_called = int(w[jt.s_ctrl >= args.k_call].sum())
            cmp_called = int(w[jt.s_cmp >= args.k_call].sum())
            both = int(w[(jt.s_ctrl >= args.k_call) & (jt.s_cmp >= args.k_call)].sum())
            diff_rows.append(dict(
                sample=s, comparison=cmp_, ctrl_called_bp=ctrl_called, cmp_called_bp=cmp_called,
                jaccard_called=both / (ctrl_called + cmp_called - both) if (ctrl_called + cmp_called - both) else np.nan,
                gained_bp=total_bp(g), gained_n=n_intervals(g), lost_bp=total_bp(l), lost_n=n_intervals(l),
                gained_strict_bp=total_bp(g_strict), gained_weak_bp=total_bp(g_weak),
                lost_strict_bp=total_bp(l_strict), lost_weak_bp=total_bp(l_weak),
                gained_pct_of_ctrl=100 * total_bp(g) / ctrl_called if ctrl_called else np.nan,
                lost_pct_of_ctrl=100 * total_bp(l) / ctrl_called if ctrl_called else np.nan))
    diff = pd.DataFrame(diff_rows)
    diff.to_csv(out / "tables" / f"{P}diff_summary.tsv", sep="\t", index=False, float_format="%.4g")

    # ---- [4b] hap 상태 전이 (0/1/2 hap) : 30x 상태 → 비교군 상태 --------------
    trans = hap_transitions(hapstate, args, out, P)
    trans.to_csv(out / "tables" / f"{P}hap_transition.tsv", sep="\t", index=False)
    traj = hap_trajectories(hapstate, args, out, P)          # 경로별 (예: 1/2/2 vs 1/2/1) bp — 완성이 조건 간에 안정적인지
    if len(traj):
        log.append(f"# hap trajectories: {traj.trajectory.nunique()} trajectories x {traj['sample'].nunique()} samples "
                   f"-> tables/{P}hap_trajectory.tsv")
    shared_1to2 = pd.DataFrame() if args.no_shared else shared_transitions(hapstate, args, out, P, log, genome)
    trans_summary = summarize_transitions(trans, args)
    trans_summary.to_csv(out / "tables" / f"{P}hap_transition_summary.tsv", sep="\t", index=False, float_format="%.4g")
    make_transition_figure(out, P, args, trans, trans_summary)

    # ---- permutation 배경: 어느 조건·샘플에서든 SD 로 불린(>= k_call) 영역의 합집합 ----------
    global BACKGROUND
    BACKGROUND = None
    if args.null == "sd":
        if args.background:
            BACKGROUND = PRELOADED_BACKGROUND
            log.append(f"# permutation null = within regions of {args.background} ({total_bp(BACKGROUND) / 1e6:.1f} Mb)")
        else:
            called_all = [sm.select_all(lambda n: n >= args.k_call) for s in args.samples for sm in support[s].values()]
            BACKGROUND = union_many(called_all) if called_all else None
            log.append(f"# permutation null = within SD-called regions (union over the samples/conditions of THIS run): "
                       f"{total_bp(BACKGROUND) / 1e6:.1f} Mb  -> saved to tables/{P}null_background.bed; "
                       f"pass it with --background to keep the null fixed across runs" if BACKGROUND else "# permutation null = genome")
        if BACKGROUND:
            write_bed(BACKGROUND, out / "tables" / f"{P}null_background.bed")
    else:
        log.append("# permutation null = whole genome")

    # ---- [5] 샘플 간 공통 + permutation (--no-shared 면 생략) --------------
    shared_rows = []
    directions = () if args.no_shared else (("gained", gained), ("gained_strict", gained_strict),
                                            ("lost", lost), ("lost_strict", lost_strict))
    for direction, store in directions:
        for cmp_ in args.compare:
            css = [store[cmp_][s] for s in args.samples if s in store[cmp_]]
            if len(css) < 2:
                continue
            tag = f"{P}{args.control}_vs_{cmp_}.{direction}"
            shared_rows.append(shared_block(css, tag, direction, cmp_, args, genome, rng, out, BACKGROUND))
    # 기준선: 30x 에서 이미 SD 로 불린 영역이 샘플 간에 얼마나 공유되는가 (gained 의 공유율과 비교해서 읽기 위함)
    if directions:
        base_css = [support[s][args.control].select_all(lambda n: n >= args.k_call)
                    for s in args.samples if args.control in support[s]]
        if len(base_css) >= 2:
            shared_rows.append(shared_block(base_css, f"{P}{args.control}.called", f"baseline_{args.control}_SD", "-",
                                            args, genome, rng, out, BACKGROUND))
    shared = pd.DataFrame(shared_rows)
    shared.to_csv(out / "tables" / f"{P}shared_summary.tsv", sep="\t", index=False, float_format="%.4g")

    # ---- [6] 조건 간 비교 ---------------------------------------------------
    combo_tabs, jac_tabs = {}, {}
    for direction, store in (("gained", gained), ("lost", lost)):
        cmps = [c for c in args.compare if store.get(c)]
        combos = defaultdict(int)
        jac = pd.DataFrame(0.0, index=cmps, columns=cmps)     # Jaccard 합
        jn = pd.DataFrame(0, index=cmps, columns=cmps)        # 계산된 샘플 수 (둘 다 비어 있으면 제외)
        for s in args.samples:
            css = {c: store[c][s] for c in cmps if s in store[c]}
            if not css:
                continue
            maps = {c: SupportMap.from_callsets([cs]) for c, cs in css.items()}
            cmps_s = [c for c in cmps if c in maps]          # 이 샘플에 실제로 있는 comparison 만 (--allow-missing 대비)
            chroms = set().union(*(m.pos.keys() for m in maps.values()))
            for ch in chroms:
                pos = np.unique(np.concatenate([maps[c].pos.get(ch, np.array([], dtype=np.int64)) for c in cmps_s]))
                if len(pos) < 2:
                    continue
                st, w = pos[:-1], pos[1:] - pos[:-1]
                memb = np.stack([maps[c].value_at(ch, st) > 0 for c in cmps_s], axis=1)
                for k in np.unique(memb, axis=0):
                    if k.any():
                        combos["+".join(c for c, f in zip(cmps_s, k) if f)] += int(w[(memb == k).all(1)].sum())
            for a, b in itertools.combinations(cmps, 2):
                if a not in css or b not in css:
                    continue
                inter = shared_bp([css[a], css[b]], 2)
                uni = total_bp(union_many([css[a], css[b]]))
                if uni == 0:          # 두 comparison 모두 빈 집합 → Jaccard 정의 불가, 건너뜀
                    continue
                jac.loc[a, b] = jac.loc[b, a] = jac.loc[a, b] + inter / uni
                jn.loc[a, b] = jn.loc[b, a] = jn.loc[a, b] + 1
        jac = jac / jn.replace(0, np.nan)      # 샘플 평균 (계산된 샘플이 없으면 NaN)
        for c in cmps:
            jac.loc[c, c] = 1.0
        jac_tabs[direction] = jac
        combo_tabs[direction] = pd.Series(combos, name="bp").sort_values(ascending=False)
        jac.to_csv(out / "tables" / f"{P}condition_jaccard.{direction}.tsv", sep="\t", float_format="%.3f")
        combo_tabs[direction].to_csv(out / "tables" / f"{P}condition_combos.{direction}.tsv", sep="\t",
                                     header=True, index_label="conditions")

    # ---- [6b] detection profile : HiC 효과 vs depth 효과를 "같은 SD 인가" 로 분리 -----
    if args.no_shared:
        prof_summary = prof_shared = overlap = pd.DataFrame()
    else:
        prof_summary, prof_shared, overlap = profile_analysis(support, gained, args, genome, rng, out, P, log)

    # ---- [7] 그림 ------------------------------------------------------------
    make_figures(out, P, args, repro, diff, shared, jac_tabs, combo_tabs)
    make_profile_figures(out, P, args, prof_summary, prof_shared, overlap)

    # ---- report --------------------------------------------------------------
    rep = list(log)
    rep.append("\n== 조건별 재현성 (bp; support k = k개 replicate 에서 SD) ==")
    if len(repro):
        cols = ["sample", "condition", "n_rep", "union_bp", "called_bp"] + \
               [c for c in repro.columns if c.startswith("bp_support")] + ["frac_unstable"]
        rep.append(repro[cols].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
        rep.append("\n  frac_unstable = (support < k-call 인 bp) / union bp : 조건 자체의 replicate 간 흔들림. "
                   "gained/lost 크기를 이 값과 비교해서 노이즈 수준인지 판단.")
    rep.append(f"\n== 샘플별 {args.control} vs comparison (gained: s_cmp>={args.k_cmp}, s_ctrl<={args.max_ctrl}) ==")
    if len(diff):
        rep.append(diff.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
        piv = diff.pivot(index="comparison", columns="sample", values="gained_bp")
        piv["mean"] = piv.mean(axis=1)
        rep.append("\n  gained bp (행 = comparison):\n" + piv.round(0).to_string())
        piv = diff.pivot(index="comparison", columns="sample", values="lost_bp")
        piv["mean"] = piv.mean(axis=1)
        rep.append("\n  lost bp:\n" + piv.round(0).to_string())
        rep.append(f"\n  gained 를 {args.control} 에서의 support 로 나눔 (샘플 평균 bp):")
        rep.append("    strict = 0/3 (흔적도 없던 영역, '새로 검출')   weak = 1/3 (이미 가끔 잡히던 영역, '안정화')")
        sw = diff.groupby("comparison")[["gained_strict_bp", "gained_weak_bp", "lost_strict_bp", "lost_weak_bp"]].mean()
        sw["strict_frac_of_gained"] = sw["gained_strict_bp"] / (sw["gained_strict_bp"] + sw["gained_weak_bp"]).replace(0, np.nan)
        rep.append(sw.reindex(args.compare).round(3).to_string())
    rep.append(f"\n== hap 상태 전이 (bp): 30x 에서 몇 개 hap 에 SD 였나 → 비교군에서 몇 개 hap 인가 ==")
    rep.append("   상태는 replicate support 기준의 합의 상태 (2 = 두 hap 모두 SD 인 seed >= k_call; 1 = 어느 hap 이든 >= k_call 이면서 2 아님).")
    rep.append("   1->2_strict = 30x 에서 '정확히 한 hap' 인 seed >= k_call 이고 두 hap 모두인 seed 가 0 인 영역 (엄격한 보조 정의).")
    rep.append("   1->2 = 한쪽 hap 에만 있다가 두 hap 모두에 조립됨 (HiC/depth 의 주 효과로 기대)")
    rep.append("   0->2, 0->1 = 30x 에서 불리지 않던 자리 (0 = support < k_call = 0/3 또는 1/3; 엄격한 0/3 신규는 gained_strict)")
    if len(trans):
        rep.append(trans.to_string(index=False))
    if len(trans_summary):
        rep.append("\n  comparison 별 요약 (샘플 평균 ± SD; pct = 그 방향 전이 합 대비 %):")
        rep.append("  " + trans_summary.to_string(index=False, float_format=lambda v: f"{v:.3g}").replace("\n", "\n  "))
    if len(shared_1to2):
        rep.append(f"\n== 샘플 공통 1->2 후보 영역 (상위 20; 전체는 tables/{P}shared_1to2_ranked.tsv) ==")
        rep.append("   seed_both_cmp / seed_both_ctrl = 영역 bp x seed 중 '두 hap 모두 SD' 인 비율 (comparison / 30x), seed_any_ctrl = 30x 에서 어느 hap 이든 SD 인 비율")
        rep.append("   행 = 그 comparison 에서 >= min-samples 샘플이 (slop 이내) 겹치는 영역. bp_exact = 그 안에서 slop 없이도 >= min-samples 인 bp,")
        rep.append("   n_comparisons = 같은 좌표에서 >= min-samples 공통인 comparison 수. 탐색용 >= 2 주변 영역은 tables/*shared_1to2_neighborhood.tsv")
        rep.append(shared_1to2.head(20).to_string(index=False, float_format=lambda v: f"{v:.2f}"))
    rep.append(f"\n== 샘플 간 공통 (>= {args.min_samples} 샘플) + permutation (n={args.permutations}) ==")
    if len(shared):
        rep.append(shared.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
        rep.append(f"\n  shared_frac = 공통 bp / 합집합 bp.  enrichment / perm_p = 무작위 배치 대비 (>=min-samples), *_all = 전원 기준.\n"
                   f"  permutation 배경 = {'SD 로 불린 적 있는 영역 안' if args.null == 'sd' else '유전체 전체'}.\n"
                   "  baseline_30x_SD 행 = 30x SD 자체의 샘플 간 공유율 (참고용; gained 와는 크기·검출 가능 위치가 달라 직접 비교는 탐색 지표로만).")
    for direction in ("gained", "lost"):
        if direction in jac_tabs and len(jac_tabs[direction]):
            rep.append(f"\n== comparison 간 Jaccard ({direction}, 샘플 평균) ==\n" + jac_tabs[direction].round(3).to_string())
            rep.append(f"\n== {direction} bp 가 어느 comparison 조합에서 나오는지 (샘플 합산; 기술 통계, 효과 해석은 아래 profile 사용) ==\n"
                       + combo_tabs[direction].head(20).to_string())
    rep.append(f"\n== detection profile : {args.control} 에서 안 불린 영역을 HiC / depth 로 분류 ==")
    rep.append(f"   both      = {args.hic_ref} 에서도 depth({', '.join(args.depth_conds)}) 에서도 불림 → HiC 가 depth 를 대체 (같은 SD)")
    rep.append(f"   hic_only  = {args.hic_ref} 에서 불리지만 depth 만으로는 안 됨")
    rep.append(f"   depth_only= depth 에서 불리지만 {args.hic_ref} 에서는 안 됨")
    rep.append(f"   synergy   = HiC+depth ({', '.join(args.hicdepth_conds)}) 에서만")
    if len(prof_summary):
        rep.append(prof_summary.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    if len(prof_shared):
        rep.append(f"\n== profile 분류별 샘플 간 공통 (>= {args.min_samples} 샘플) ==\n"
                   + prof_shared.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
    if len(overlap):
        rep.append(f"\n== A = gained({args.control}->{args.hic_ref})  vs  B = gained({args.control}->{args.depth_ref}) : 같은 SD 인가? ==")
        rep.append(overlap.to_string(index=False, float_format=lambda v: f"{v:.3g}"))
        rep.append("   recall_B_by_A = |A∩B|/|B| : depth 로 새로 찾는 SD 중 HiC(30x) 가 이미 찾는 비율.\n"
                   "   enrichment/perm_p : A 를 무작위 배치했을 때 대비 A∩B 가 얼마나 큰가 (크면 두 방법이 '같은 자리'를 찾는다).")
    text = "\n".join(rep)
    (out / f"{P}report.txt").write_text(text + "\n")
    print(text)
    print(f"\nsaved to {out}/")


# ============================================================================
# [6b] detection profile
# ============================================================================
PROFILE_CATS = ["both", "hic_only", "depth_only", "synergy"]
PROFILE_COL = {"both": "#7b3294", "hic_only": "#c0392b", "depth_only": "#2a78d6", "synergy": "#eda100"}


def profile_analysis(support, gained, args, genome, rng, out, P, log):
    """
    control(30x) 에서 불리지 않은 영역을, 모든 조건에서의 call 여부(support >= k_call) 조합으로 분류한다.
    comparison 별 gained 집합의 조합표(condition_combos)와 달리, 'HiC 가 depth 를 대체하는가' 라는
    질문에 맞게 4개 범주로 바로 요약한다.

      both       : hic_ref(30x_hic) 에서 불림 AND depth 조건(40x/50x) 중 하나 이상에서 불림
      hic_only   : hic_ref 에서 불림 AND depth 조건 어디서도 안 불림
      depth_only : depth 조건 중 하나 이상에서 불림 AND hic_ref 에서 안 불림
      synergy    : 위 셋 다 아니고, HiC+depth 조건(40x_hic/50x_hic) 에서만 불림

    추가로 both / depth_only 영역은 'HiC 없이 처음 불리는 depth'(first_depth) 를 기록해
    HiC 가 depth 몇 x 를 대신하는지 볼 수 있게 한다.
    """
    hic_ref, ctrl = args.hic_ref, args.control
    rows, shared_rows, overlap_rows = [], [], []
    per_cat_callsets = defaultdict(dict)      # [cat][sample] = callset
    depth_covs = {c: int(COND_RE.match(c)["cov"]) for c in args.depth_conds}

    for s in args.samples:
        sm = support[s]
        if ctrl not in sm or hic_ref not in sm:
            log.append(f"[warn] profile: {s} lacks {ctrl} or {hic_ref} → skipped")
            continue
        conds = [c for c in [ctrl, hic_ref] + args.depth_conds + args.hicdepth_conds if c in sm]
        seg_rows = []
        chroms = set().union(*(sm[c].pos.keys() for c in conds))
        for ch in chroms:
            pos = np.unique(np.concatenate([sm[c].pos.get(ch, np.array([], dtype=np.int64)) for c in conds]))
            if len(pos) < 2:
                continue
            st, en = pos[:-1], pos[1:]
            called = {c: sm[c].value_at(ch, st) >= args.k_call for c in conds}
            in_ctrl = called[ctrl]
            in_hic = called[hic_ref]
            in_depth = np.zeros(len(st), bool)
            first_depth = np.full(len(st), -1)
            for c in sorted(args.depth_conds, key=lambda c: depth_covs[c], reverse=True):   # 큰 depth 부터 덮어써서 최소 depth 가 남게
                if c in called:
                    in_depth |= called[c]
                    first_depth[called[c]] = depth_covs[c]
            in_hicdepth = np.zeros(len(st), bool)
            for c in args.hicdepth_conds:
                if c in called:
                    in_hicdepth |= called[c]
            cat = np.full(len(st), "", dtype=object)
            m = ~in_ctrl
            cat[m & in_hic & in_depth] = "both"
            cat[m & in_hic & ~in_depth] = "hic_only"
            cat[m & ~in_hic & in_depth] = "depth_only"
            cat[m & ~in_hic & ~in_depth & in_hicdepth] = "synergy"
            keep = cat != ""
            seg_rows.append(pd.DataFrame(dict(chrom=ch, start=st[keep], end=en[keep], category=cat[keep],
                                              first_depth=first_depth[keep])))
        if not seg_rows:
            continue
        seg = pd.concat(seg_rows, ignore_index=True)
        # 범주별로 조각 정리 (merge_gap / min_len) 후 BED 저장
        with open(out / "profile" / f"{P}{s}.profile.bed", "w") as fh:
            for cat in PROFILE_CATS:
                cs = df_to_callset(seg[seg.category == cat], args.merge_gap, args.min_len)
                per_cat_callsets[cat][s] = cs
                for ch in sorted(cs, key=chrom_key):
                    for a, b in cs[ch]:
                        fh.write(f"{ch}\t{a}\t{b}\t{cat}\n")
        w = seg.end - seg.start
        row = dict(sample=s)
        for cat in PROFILE_CATS:
            row[f"{cat}_bp"] = total_bp(per_cat_callsets[cat][s])
        tot = sum(row[f"{c}_bp"] for c in PROFILE_CATS)
        for cat in PROFILE_CATS:
            row[f"{cat}_pct"] = 100 * row[f"{cat}_bp"] / tot if tot else np.nan
        # first_depth 분포: depth 로 찾아지는 영역이 40x 에서 이미 잡히는지 50x 가 필요한지.
        # 정리(merge/min_len)된 범주 callset 을 낮은 depth 부터 차례로 '그 depth 에서 불린 영역' 과 교집합 → 빼기
        for cat in ("both", "depth_only"):
            remaining = per_cat_callsets[cat][s]
            for c in sorted(args.depth_conds, key=lambda c: depth_covs[c]):
                if c not in sm:
                    continue
                called_c = sm[c].select_all(lambda n: n >= args.k_call)
                hit = intersect_callsets(remaining, called_c)
                row[f"{cat}_first{depth_covs[c]}x_bp"] = total_bp(hit)
                remaining = subtract_callsets(remaining, hit)
        rows.append(row)

        # A = gained(ctrl->hic_ref), B = gained(ctrl->depth_ref) 의 겹침 + permutation
        A = gained.get(hic_ref, {}).get(s)
        B = gained.get(args.depth_ref, {}).get(s)
        if A is not None and B is not None:
            a_bp, b_bp = total_bp(A), total_bp(B)
            ab = shared_bp([A, B], 2)
            r = dict(sample=s, A_bp=a_bp, B_bp=b_bp, AB_bp=ab,
                     recall_B_by_A=ab / b_bp if b_bp else np.nan, recall_A_by_B=ab / a_bp if a_bp else np.nan,
                     jaccard=ab / (a_bp + b_bp - ab) if (a_bp + b_bp - ab) else np.nan)
            if args.permutations > 0 and a_bp and b_bp:
                try:
                    null = np.array([shared_bp([shuffle_callset(A, genome, rng, BACKGROUND), B], 2) for _ in range(args.permutations)])
                    r["perm_mean_AB_bp"] = null.mean()
                    r["enrichment"] = ab / null.mean() if null.mean() > 0 else (np.inf if ab else np.nan)
                    r["perm_p"] = (1 + (null >= ab).sum()) / (1 + len(null))
                except PermutationInfeasible as e:
                    r["perm_note"] = f"not computed: {e}"
            overlap_rows.append(r)

    # 범주별 샘플 간 공통
    for cat in PROFILE_CATS:
        css = [cs for cs in per_cat_callsets[cat].values()]
        if len(css) < 2:
            continue
        smc = SupportMap.from_callsets(css)
        smc.to_bed(out / "profile" / f"{P}shared.{cat}.nsamples.bed")
        write_bed(smc.select_all(lambda n: n >= args.min_samples), out / "profile" / f"{P}shared.{cat}.ge{args.min_samples}.bed")
        lv = smc.bp_by_level(len(css))
        shared_rows.append(dict(category=cat, n_samples=len(css), union_bp=sum(lv.values()),
                                **{f"bp_in_{k}_samples": lv.get(k, 0) for k in range(1, len(css) + 1)},
                                shared_bp=sum(v for k, v in lv.items() if k >= args.min_samples)))

    summ = pd.DataFrame(rows)
    shared = pd.DataFrame(shared_rows)
    overlap = pd.DataFrame(overlap_rows)
    summ.to_csv(out / "tables" / f"{P}profile_summary.tsv", sep="\t", index=False, float_format="%.4g")
    shared.to_csv(out / "tables" / f"{P}profile_shared.tsv", sep="\t", index=False)
    overlap.to_csv(out / "tables" / f"{P}hic_vs_depth_overlap.tsv", sep="\t", index=False, float_format="%.4g")
    return summ, shared, overlap


def make_profile_figures(out, P, args, summ, shared, overlap):
    fd = out / "figures"
    if len(summ):
        samples = list(summ["sample"])
        fig, axes = plt.subplots(1, 2, figsize=(11, 4))
        # (a) 범주별 bp 누적 막대 (샘플별)
        ax = axes[0]
        bottom = np.zeros(len(samples))
        for cat in PROFILE_CATS:
            v = summ[f"{cat}_bp"].to_numpy() / 1e3
            ax.bar(range(len(samples)), v, bottom=bottom, color=PROFILE_COL[cat], label=cat)
            bottom += v
        ax.set_xticks(range(len(samples)))
        ax.set_xticklabels(samples)
        ax.set_ylabel("bp (kb) not called in " + args.control)
        ax.set_title("How new SDs are recovered", loc="left", fontweight="bold")
        ax.legend(frameon=False, fontsize=8)
        # (b) A∩B 관측 vs permutation
        ax = axes[1]
        if len(overlap) and "perm_mean_AB_bp" in overlap:
            x = np.arange(len(overlap))
            ax.bar(x - 0.2, overlap["AB_bp"] / 1e3, 0.4, color="#7b3294", label="observed |A∩B|")
            ax.bar(x + 0.2, overlap["perm_mean_AB_bp"] / 1e3, 0.4, color="#bbbbbb", label="A shuffled")
            for i, r in overlap.iterrows():
                ax.text(i, max(r["AB_bp"], r["perm_mean_AB_bp"]) / 1e3, f"recall {100 * r['recall_B_by_A']:.0f}%\np={r['perm_p']:.2g}",
                        ha="center", va="bottom", fontsize=7)
            ax.set_xticks(x)
            ax.set_xticklabels(overlap["sample"])
            ax.set_ylabel("bp (kb)")
            ax.set_title(f"A=gained {args.hic_ref}  vs  B=gained {args.depth_ref}", loc="left", fontweight="bold")
            ax.legend(frameon=False, fontsize=8)
        for a in axes:
            for side in ("top", "right"):
                a.spines[side].set_visible(False)
        fig.tight_layout()
        fig.savefig(fd / f"{P}profile.pdf")
        plt.close(fig)


# ============================================================================
# 그림
# ============================================================================
def make_figures(out, P, args, repro, diff, shared, jac_tabs, combo_tabs):
    fd = out / "figures"
    # (a) 조건별 재현성: support 1/2/3 bp 누적 막대
    if len(repro):
        conds = list(dict.fromkeys(repro["condition"]))
        samples = list(dict.fromkeys(repro["sample"]))
        lv_cols = sorted([c for c in repro.columns if c.startswith("bp_support")], key=lambda c: int(c[10:]))
        fig, axes = plt.subplots(1, len(samples), figsize=(3.2 * len(samples), 4), sharey=True, squeeze=False)
        shades = ["#c9d6ea", "#6f9bd6", "#1f4e99", "#0b2a5c", "#061a3a", "#000000"]
        for ax, s in zip(axes[0], samples):
            r = repro[repro["sample"] == s].set_index("condition").reindex(conds)
            bottom = np.zeros(len(conds))
            for i, col in enumerate(lv_cols):
                v = r[col].fillna(0).to_numpy() / 1e6
                ax.bar(range(len(conds)), v, bottom=bottom, color=shades[i % len(shades)], label=f"support {col[10:]}")
                bottom += v
            ax.set_xticks(range(len(conds)))
            ax.set_xticklabels(conds, rotation=45, ha="right")
            ax.set_title(s, loc="left", fontweight="bold")
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
        axes[0][0].set_ylabel("SD bp (Mb) in union of replicates")
        axes[0][-1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
        fig.suptitle("Reproducibility across replicates (dark = found in more replicates)", x=0.01, ha="left",
                     fontsize=10, color="#52514e")
        fig.tight_layout()
        fig.savefig(fd / f"{P}reproducibility.pdf")
        plt.close(fig)

    # (b) gained / lost bp per sample × comparison
    if len(diff):
        cmps = list(dict.fromkeys(diff["comparison"]))
        samples = list(dict.fromkeys(diff["sample"]))
        fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
        wdt = 0.8 / len(samples)
        pal = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"]
        for ax, col, ttl in zip(axes, ("gained_bp", "lost_bp"), ("gained (in comparison, not in 30x)",
                                                                   "lost (in 30x, not in comparison)")):
            for i, s in enumerate(samples):
                r = diff[diff["sample"] == s].set_index("comparison").reindex(cmps)
                ax.bar(np.arange(len(cmps)) + (i - (len(samples) - 1) / 2) * wdt, r[col].fillna(0) / 1e3, wdt,
                       color=pal[i % len(pal)], label=s)
            ax.set_xticks(range(len(cmps)))
            ax.set_xticklabels(cmps, rotation=45, ha="right")
            ax.set_title(ttl, loc="left", fontweight="bold")
            ax.grid(axis="y", color="#e5e5e5")
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
        axes[0].set_ylabel("bp (kb)")
        axes[1].legend(frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(fd / f"{P}gained_lost_bp.pdf")
        plt.close(fig)

    # (c) 샘플 간 공통 bp: 관측 vs permutation
    if len(shared) and "perm_mean_bp" in shared:
        dirs_ = [d for d in ("gained", "gained_strict", "lost") if (shared.direction == d).any()]
        shared = shared[~shared.direction.str.startswith("baseline")]
        fig, axes = plt.subplots(1, len(dirs_), figsize=(5.5 * len(dirs_), 4), sharey=False, squeeze=False)
        for ax, direction in zip(axes[0], dirs_):
            r = shared[shared.direction == direction].reset_index(drop=True)
            x = np.arange(len(r))
            ax.bar(x - 0.2, r["shared_bp"] / 1e3, 0.4, color="#2a78d6" if direction.startswith("lost") else "#c0392b",
                   label=f"observed (>= {args.min_samples} samples)")
            ax.bar(x + 0.2, r["perm_mean_bp"] / 1e3, 0.4, color="#bbbbbb", label="random placement (mean)")
            for i, row in r.iterrows():
                if not np.isfinite(row["enrichment"]):
                    continue
                ax.text(i, max(row["shared_bp"], row["perm_mean_bp"]) / 1e3,
                        f"x{row['enrichment']:.1f}\np={row['perm_p']:.3g}", ha="center", va="bottom", fontsize=7)
            ax.set_xticks(x)
            ax.set_xticklabels(r["comparison"], rotation=45, ha="right")
            ax.set_title(f"{direction}: shared across samples", loc="left", fontweight="bold")
            ax.set_ylabel("shared bp (kb)")
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
        axes[0][0].legend(frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(fd / f"{P}shared_vs_permutation.pdf")
        plt.close(fig)

    # (d) comparison 간 Jaccard heatmap
    for direction, jac in jac_tabs.items():
        if not len(jac):
            continue
        fig, ax = plt.subplots(figsize=(1.1 * len(jac) + 2, 1.0 * len(jac) + 1.5))
        im = ax.imshow(jac.to_numpy(), cmap="Blues", vmin=0, vmax=1)
        ax.set_xticks(range(len(jac)))
        ax.set_xticklabels(jac.columns, rotation=45, ha="right")
        ax.set_yticks(range(len(jac)))
        ax.set_yticklabels(jac.index)
        for i in range(len(jac)):
            for j in range(len(jac)):
                v = jac.iat[i, j]
                ax.text(j, i, "n/a" if not np.isfinite(v) else f"{v:.2f}", ha="center", va="center", fontsize=8,
                        color="white" if np.isfinite(v) and v > 0.6 else "black")
        ax.set_title(f"Jaccard of {direction} regions between comparisons (mean over samples)", loc="left",
                     fontsize=9, fontweight="bold")
        fig.colorbar(im, ax=ax, fraction=0.04)
        fig.tight_layout()
        fig.savefig(fd / f"{P}condition_jaccard.{direction}.pdf")
        plt.close(fig)


if __name__ == "__main__":
    main()
