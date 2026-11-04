#!/usr/bin/env python3
# mamba activate sd_diff
"""
annotate_regions.py — 영역(BED 또는 shared_path_ranked.tsv 같은 chrom/start/end 표)의 특성을 붙인다.

  1) 유전자 (GFF3, 예: chm13v2.0_RefSeq_Liftoff_v5.2.gff3.gz)
       겹치는 gene 이름·biotype·겹침 bp, exon/CDS 겹침 bp, 겹치는 gene 이 없으면 가장 가까운 gene 과 거리
  2) 반복서열 (RepeatMasker .out, 예: CHM13.rmout.gz)
       영역 안 반복서열 비율(repeat_frac), class 별 bp (LINE/SINE/LTR/Satellite/Simple_repeat/…), 가장 많은 class
  3) 배경 비교: 같은 지표를 --background BED (예: tables/<T>.null_background.bed = SD 로 불린 적 있는 영역 합집합)
       와 유전체 전체(--genome chrom.sizes)에 대해 계산해 summary 에 나란히 적는다
       → "이 영역들이 일반 SD 보다 반복서열이 더 많은가 / 특정 class 가 많은가" 를 말할 수 있음
  4) --extra NAME=path.bed : 임의 BED (GIAB stratification, centromere, gap 등) 와의 겹침 비율 열 추가

사용:
  python annotate_regions.py --regions sd_diff_intra/shared_path/intra.<tag>/shared_path_ranked.tsv \\
      --gff chm13v2.0_RefSeq_Liftoff_v5.2.gff3.gz --rmout CHM13.rmout.gz --genome chm13v2.0.chrom.sizes \\
      --background sd_diff_intra/tables/intra.null_background.bed \\
      [--extra GIAB_SD=CHM13_segdups.bed --extra censat=censat.bed] --out annot_intra
출력:
  <out>.regions.tsv   영역별 주석 (원래 열 + gene/repeat/extra 열)
  <out>.summary.tsv   regions / background / genome 의 반복서열 비율, class 별 비율, 유전자 겹침 비율
  <out>.repeat_class.tsv  영역별 class × bp (긴 형식; class 끼리는 겹칠 수 있어 합이 repeat_frac 보다 클 수 있음)
  <out>.genes.tsv     영역 × 유전자 별 겹침 bp (regions.tsv 의 gene_overlap_bp 는 유전자 합집합 기준이라 영역 길이를 넘지 않음)
주의: --share-slop 을 쓴 ranked 행은 start–end 전체가 정확한 공유 영역이 아니므로, 정확히 공유되는 염기만 보려면 ge2.bed 를 --regions 로 줄 것.
      summary 의 regions / background / genome 비교는 비율 비교이며 유의성 검정은 포함하지 않음.
좌표는 모두 0-based half-open (BED). GFF3 와 RepeatMasker .out 은 1-based 이므로 변환해서 읽는다.
"""
import argparse
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sd_diff import merge_intervals, total_bp, intersect_callsets, chrom_key  # noqa: E402


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


# ----------------------------------------------------------------------------- regions
def load_regions(path: Path) -> pd.DataFrame:
    """BED(3+열, 헤더 없음) 또는 chrom/start/end 열이 있는 TSV. 원래 열을 모두 보존한다."""
    with opener(path) as fh:
        first = fh.readline()
    if first.startswith("chrom\t") or ("\tstart\t" in first and "\tend\t" in first):
        df = pd.read_csv(path, sep="\t")
    else:
        df = pd.read_csv(path, sep="\t", header=None, comment="#")
        df = df.rename(columns={0: "chrom", 1: "start", 2: "end"})
        df.columns = [str(c) for c in df.columns]
    df["chrom"] = df["chrom"].astype(str)
    df["start"] = df["start"].astype(int)
    df["end"] = df["end"].astype(int)
    df["region_id"] = [f"{c}:{s}-{e}" for c, s, e in zip(df.chrom, df.start, df.end)]
    return df


def regions_to_callset(df: pd.DataFrame) -> dict:
    out = {}
    for c, g in df.groupby("chrom"):
        out[c] = merge_intervals(g[["start", "end"]].to_numpy(dtype=np.int64))
    return out


# ----------------------------------------------------------------------------- GFF3
def parse_attrs(s: str) -> dict:
    d = {}
    for kv in s.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def load_gff(path: Path):
    """gene 급 feature(gene, pseudogene, ncRNA_gene …)와 exon/CDS 를 염색체별 배열로. 좌표 0-based 로 변환."""
    genes = defaultdict(list)       # chrom -> [(start, end, name, biotype)]
    exons = defaultdict(list)       # chrom -> [(start, end)]
    cds = defaultdict(list)
    gene_types = {"gene", "pseudogene", "ncRNA_gene", "lnc_RNA_gene", "transcribed_pseudogene"}
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            c, ftype, s, e, attr = f[0], f[2], int(f[3]) - 1, int(f[4]), f[8]
            if ftype in gene_types:
                a = parse_attrs(attr)
                name = a.get("gene_name") or a.get("gene") or a.get("Name") or a.get("ID", "?")
                bt = a.get("gene_biotype") or a.get("biotype") or a.get("gene_type") or ftype
                genes[c].append((s, e, name, bt))
            elif ftype == "exon":
                exons[c].append((s, e))
            elif ftype == "CDS":
                cds[c].append((s, e))
    g_arr = {c: sorted(v) for c, v in genes.items()}
    ex_cs = {c: merge_intervals(np.array(v, dtype=np.int64)) for c, v in exons.items()}
    cds_cs = {c: merge_intervals(np.array(v, dtype=np.int64)) for c, v in cds.items()}
    return g_arr, ex_cs, cds_cs


def genes_overlapping(g_arr, c, a, b):
    """겹치는 gene 들 [(name, biotype, overlap_bp)] 와, 없으면 가장 가까운 gene (name, distance)."""
    if c not in g_arr:
        return [], (".", -1)
    arr = g_arr[c]
    starts = np.array([x[0] for x in arr])
    ends = np.array([x[1] for x in arr])
    hit = np.where((starts < b) & (ends > a))[0]
    res = [(arr[i][2], arr[i][3], int(min(ends[i], b) - max(starts[i], a))) for i in hit]
    if res:
        return res, ("", 0)
    # 가장 가까운 gene: 왼쪽 끝 / 오른쪽 시작 중 가까운 것
    dl = a - ends
    dr = starts - b
    cand = np.where(dl >= 0, dl, np.inf)
    cand2 = np.where(dr >= 0, dr, np.inf)
    i1, i2 = int(np.argmin(cand)), int(np.argmin(cand2))
    if cand[i1] <= cand2[i2] and np.isfinite(cand[i1]):
        return [], (arr[i1][2], int(cand[i1]))
    if np.isfinite(cand2[i2]):
        return [], (arr[i2][2], int(cand2[i2]))
    return [], ("", -1)


# ----------------------------------------------------------------------------- RepeatMasker
def load_rmout(path: Path):
    """RepeatMasker .out → {class: {chrom: intervals}} 와 전체 merged {chrom: intervals}. class = 11열의 '/' 앞부분."""
    per_class = defaultdict(lambda: defaultdict(list))
    with opener(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11 or not f[0].isdigit():
                continue            # 헤더 3줄 등
            c, s, e, cls = f[4], int(f[5]) - 1, int(f[6]), f[10].split("/")[0]
            if cls.endswith("?"):
                cls = cls[:-1]
            per_class[cls][c].append((s, e))
    cls_cs = {k: {c: merge_intervals(np.array(v, dtype=np.int64)) for c, v in d.items()} for k, d in per_class.items()}
    all_cs = {}
    for c in set(c for d in cls_cs.values() for c in d):
        all_cs[c] = merge_intervals(np.concatenate([d[c] for d in cls_cs.values() if c in d]))
    return cls_cs, all_cs


class IntervalIndex:
    """병합·정렬된 구간 {chrom: (n,2)} 에 대한 조회 구조. 영역마다 전체 지도를 다시 만들지 않고 searchsorted 로 겹침 bp 를 센다."""

    def __init__(self, cs: dict):
        self.starts = {c: iv[:, 0] for c, iv in cs.items() if len(iv)}
        self.ends = {c: iv[:, 1] for c, iv in cs.items() if len(iv)}

    def overlap_bp(self, c: str, a: int, b: int) -> int:
        if c not in self.starts or b <= a:
            return 0
        s, e = self.starts[c], self.ends[c]
        i0 = np.searchsorted(e, a, side="right")     # 끝이 a 이하인 구간은 제외
        i1 = np.searchsorted(s, b, side="left")      # 시작이 b 이상인 구간은 제외
        if i1 <= i0:
            return 0
        return int(np.clip(np.minimum(e[i0:i1], b) - np.maximum(s[i0:i1], a), 0, None).sum())


def frac_in(cs: dict, target: dict) -> float:
    t = total_bp(target)
    return (total_bp(intersect_callsets(cs, target)) / t) if (t and cs) else 0.0


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--regions", type=Path, required=True)
    ap.add_argument("--gff", type=Path, default=None)
    ap.add_argument("--rmout", type=Path, default=None)
    ap.add_argument("--genome", type=Path, default=None, help="chrom.sizes (유전체 배경 계산용)")
    ap.add_argument("--background", type=Path, default=None, help="배경 BED (예: SD 합집합 tables/<T>.null_background.bed)")
    ap.add_argument("--extra", action="append", default=[], help="NAME=path.bed (반복 가능)")
    ap.add_argument("--out", default="annot")
    args = ap.parse_args()

    reg = load_regions(args.regions)
    reg_cs = regions_to_callset(reg)
    targets = {"regions": reg_cs}
    if args.background:
        bg = pd.read_csv(args.background, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"], comment="#")
        bg["chrom"] = bg["chrom"].astype(str)
        targets["background"] = regions_to_callset(bg)
    if args.genome:
        gsz = {}
        for line in open(args.genome):
            f = line.split()
            if len(f) >= 2:
                gsz[f[0]] = int(f[1])
        targets["genome"] = {c: np.array([[0, L]], dtype=np.int64) for c, L in gsz.items()}
    summary = {k: {"bp": total_bp(v)} for k, v in targets.items()}

    # ---- genes ----
    if args.gff:
        print("[annotate] reading GFF3 ...", file=sys.stderr)
        g_arr, ex_cs, cds_cs = load_gff(args.gff)
        gene_cs = {c: merge_intervals(np.array([[s, e] for s, e, _, _ in v], dtype=np.int64)) for c, v in g_arr.items()}
        gi, exi, cdi = IntervalIndex(gene_cs), IntervalIndex(ex_cs), IntervalIndex(cds_cs)
        names, bts, gbp, nearest, ndist, exbp, cdsbp, gene_rows = [], [], [], [], [], [], [], []
        for rid, c, a, b in zip(reg.region_id, reg.chrom, reg.start, reg.end):
            a, b = int(a), int(b)
            hits, (nn, nd) = genes_overlapping(g_arr, c, a, b)
            names.append(";".join(h[0] for h in hits) or ".")
            bts.append(";".join(sorted(set(h[1] for h in hits))) or ".")
            gbp.append(gi.overlap_bp(c, a, b))          # 유전자 구간 **합집합** 과의 겹침 (유전자가 겹쳐도 한 번만 셈)
            nearest.append(nn if not hits else ".")
            ndist.append(nd if not hits else 0)
            exbp.append(exi.overlap_bp(c, a, b))
            cdsbp.append(cdi.overlap_bp(c, a, b))
            for name, bt, obp in hits:                  # 유전자별 겹침은 별도 상세 표
                gene_rows.append(dict(region_id=rid, gene_name=name, gene_biotype=bt, overlap_bp=obp, frac_of_region=obp / (b - a)))
        reg["genes"], reg["gene_biotypes"], reg["gene_overlap_bp"] = names, bts, gbp
        reg["exon_overlap_bp"], reg["cds_overlap_bp"] = exbp, cdsbp
        reg["nearest_gene_if_none"], reg["nearest_gene_dist"] = nearest, ndist
        pd.DataFrame(gene_rows, columns=["region_id", "gene_name", "gene_biotype", "overlap_bp", "frac_of_region"]).to_csv(
            f"{args.out}.genes.tsv", sep="\t", index=False, float_format="%.3f")
        for k, t in targets.items():
            summary[k]["gene_frac"] = frac_in(gene_cs, t)
            summary[k]["exon_frac"] = frac_in(ex_cs, t)
            summary[k]["cds_frac"] = frac_in(cds_cs, t)

    # ---- repeats ----
    if args.rmout:
        print("[annotate] reading RepeatMasker .out (may take a few minutes) ...", file=sys.stderr)
        cls_cs, all_cs = load_rmout(args.rmout)
        classes = sorted(cls_cs, key=lambda k: -total_bp(cls_cs[k]))
        all_idx = IntervalIndex(all_cs)
        cls_idx = {k: IntervalIndex(v) for k, v in cls_cs.items()}
        rfrac, top, long_rows = [], [], []
        per_cls_cols = {k: [] for k in classes}
        for rid, c, a, b in zip(reg.region_id, reg.chrom, reg.start, reg.end):
            a, b = int(a), int(b)
            L = b - a
            rfrac.append(all_idx.overlap_bp(c, a, b) / L if L else 0.0)
            best, best_bp = ".", 0
            for k in classes:
                bp = cls_idx[k].overlap_bp(c, a, b)
                per_cls_cols[k].append(bp)
                if bp:
                    long_rows.append(dict(region_id=rid, repeat_class=k, bp=bp, frac=bp / L))
                if bp > best_bp:
                    best, best_bp = k, bp
            top.append(f"{best}({best_bp / L:.2f})" if best_bp else ".")
        reg["repeat_frac"] = np.round(rfrac, 3)
        reg["top_repeat_class"] = top
        for k in classes:
            reg[f"rep_{k}_bp"] = per_cls_cols[k]
        pd.DataFrame(long_rows, columns=["region_id", "repeat_class", "bp", "frac"]).to_csv(
            f"{args.out}.repeat_class.tsv", sep="\t", index=False, float_format="%.3f")
        for k, t in targets.items():
            summary[k]["repeat_frac"] = frac_in(all_cs, t)
            for cls in classes:
                summary[k][f"rep_{cls}_frac"] = frac_in(cls_cs[cls], t)

    # ---- extra BEDs ----
    for item in args.extra:
        if "=" not in item:
            sys.exit(f"--extra 는 NAME=path 형식: {item}")
        name, p = item.split("=", 1)
        ex = pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"], comment="#")
        ex["chrom"] = ex["chrom"].astype(str)
        ex_cs = regions_to_callset(ex)
        exidx = IntervalIndex(ex_cs)
        vals = [exidx.overlap_bp(c, int(a), int(b)) / (b - a) if b > a else 0.0
                for c, a, b in zip(reg.chrom, reg.start, reg.end)]
        reg[f"{name}_frac"] = np.round(vals, 3)
        for k, t in targets.items():
            summary[k][f"{name}_frac"] = frac_in(ex_cs, t)

    reg.to_csv(f"{args.out}.regions.tsv", sep="\t", index=False, float_format="%.3f")
    summ = pd.DataFrame(summary).T
    summ.index.name = "set"
    summ.to_csv(f"{args.out}.summary.tsv", sep="\t", float_format="%.4f")
    print(summ.round(4).to_string())
    print(f"\nsaved {args.out}.regions.tsv, {args.out}.summary.tsv" + (f", {args.out}.genes.tsv" if args.gff else "")
          + (f", {args.out}.repeat_class.tsv" if args.rmout else ""))


if __name__ == "__main__":
    main()
