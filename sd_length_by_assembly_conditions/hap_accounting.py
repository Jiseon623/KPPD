#!/usr/bin/env python3
# mamba activate sd_diff
"""
hap_accounting.py — 조건별로 SD bp 를 세 가지 방식으로 세어 나란히 보여준다.

    per_hap   : hap1, hap2 각각의 merged bp 의 평균   (SD_*_length.txt 와 같은 셈법)
    union     : hap1 ∪ hap2 의 bp                      (sd_diff.py 가 쓰는 셈법)
    intersect : hap1 ∩ hap2 의 bp                      (두 haplotype 모두에서 SD 인 영역)
    frac_both : intersect / union                      (SD 중 양쪽 hap 모두에 조립된 비율)

seed 별로 계산한 뒤 seed 평균 ± SD 로 요약. 조건이 좋아질수록(30x → HiC) per_hap 과 intersect 는
늘고 union 은 그대로라면, 효과는 "새 SD 위치" 가 아니라 "같은 SD 를 두 hap 모두에서 조립" 이다.

사용:
    python hap_accounting.py --nohic-dir DIR --hic-dir DIR [--conditions 30x 30x_hic 40x 40x_hic 50x 50x_hic]
                             [--sd-type intra] [--samples ...] [--seeds 100 200 300]\n출력: hap_accounting.<sd-type>.tsv (seed 별 값) + .pdf (조건별 막대 + frac_both)
"""
import argparse
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# sd_diff.py 의 interval 유틸을 그대로 사용 (같은 디렉토리에 있어야 함)
sys.path.insert(0, str(Path(__file__).resolve().parent))
from sd_diff import load_callset, total_bp, union_many, intersect_callsets, assembly_name  # noqa: E402


def find(dirs, cond, name, pattern):
    d = dirs["hic"] if cond.endswith("_hic") else dirs["nohic"]
    if pattern == "auto":                       # sd_diff.py 와 같은 규칙: 정확히 <name>, 없으면 <name>.bed 만
        for cand in (d / name, d / f"{name}.bed"):
            if cand.is_file():
                return cand
        return None
    hits = [h for h in sorted(glob.glob(str(d / pattern.format(name=name)))) if Path(h).is_file()]
    if len(hits) > 1:
        sys.exit(f"{name}: {len(hits)} files match pattern '{pattern}' in {d} -> give an exact --pattern")
    return Path(hits[0]) if hits else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nohic-dir", type=Path, required=True)
    ap.add_argument("--hic-dir", type=Path, required=True)
    ap.add_argument("--pattern", default="auto", help="기본 auto = 정확히 <name>, 없으면 <name>.*")
    ap.add_argument("--samples", nargs="+", default=["KPPD129", "KPPD130", "KPPD131", "KPPD132"])
    ap.add_argument("--seeds", nargs="+", type=int, default=[100, 200, 300])
    ap.add_argument("--conditions", nargs="+", default=["30x", "30x_hic", "40x", "40x_hic", "50x", "50x_hic"])
    ap.add_argument("--sd-type", default="intra", help="그림 제목/파일명용 (intra / inter)")
    ap.add_argument("-o", "--out", type=Path, default=None, help="기본: hap_accounting.<sd-type>.tsv (+ .pdf)")
    args = ap.parse_args()
    if args.out is None:
        args.out = Path(f"hap_accounting.{args.sd_type}.tsv")
    dirs = dict(nohic=args.nohic_dir, hic=args.hic_dir)

    rows = []
    for s in args.samples:
        for cond in args.conditions:
            for seed in args.seeds:
                haps = {}
                for h in (1, 2):
                    f = find(dirs, cond, assembly_name(s, cond, seed, h), args.pattern)
                    if f is None:
                        print(f"[warn] missing {assembly_name(s, cond, seed, h)}", file=sys.stderr)
                        continue
                    haps[h] = load_callset(f)
                if len(haps) < 2:
                    continue
                h1, h2 = total_bp(haps[1]), total_bp(haps[2])
                uni = total_bp(union_many([haps[1], haps[2]]))
                inter = total_bp(intersect_callsets(haps[1], haps[2]))
                rows.append(dict(sample=s, condition=cond, seed=seed, hap1_bp=h1, hap2_bp=h2,
                                 per_hap_bp=(h1 + h2) / 2, union_bp=uni, intersect_bp=inter,
                                 frac_both=inter / uni if uni else np.nan))
    df = pd.DataFrame(rows)
    df.to_csv(args.out, sep="\t", index=False, float_format="%.4g")

    # seed 평균으로 요약: 조건 × 샘플, 그리고 샘플 평균
    summ = df.groupby(["condition", "sample"])[["per_hap_bp", "union_bp", "intersect_bp", "frac_both"]].mean()
    summ = summ.reindex([c for c in args.conditions if c in summ.index.get_level_values(0)], level=0)
    print("== seed 평균 (조건 × 샘플) ==")
    print(summ.round(3).to_string())
    print("\n== 샘플 평균 ==")
    over = df.groupby("condition")[["per_hap_bp", "union_bp", "intersect_bp", "frac_both"]].mean()
    over = over.reindex([c for c in args.conditions if c in over.index])
    base = over.iloc[0]
    over["per_hap_vs_first"] = over["per_hap_bp"] / base["per_hap_bp"]
    over["union_vs_first"] = over["union_bp"] / base["union_bp"]
    print(over.round(3).to_string())
    print(f"\n해석: per_hap_vs_first 는 커지는데 union_vs_first 가 ~1 이면, 늘어난 SD length 는 "
          f"새 위치가 아니라 같은 SD 가 두 hap 모두에 조립된 결과 (frac_both 상승).")
    make_figure(df, args)
    print(f"saved {args.out} and {args.out.with_suffix('.pdf')}")


def make_figure(df, args):
    """
    4 개 패널, x 축 = HiFi coverage, 선 두 개 = HiFi-only (실선·빈 마커) vs HiFi+HiC (점선·채운 마커).
    SD length vs coverage 그림과 같은 문법이라 나란히 놓고 읽을 수 있다.
      (1) union      hap1 ∪ hap2 = CHM13 상 SD 영역   → 평평해야 "새 위치는 없다"
      (2) per-hap    hap 당 평균 = SD length 셈법       → 오름 (기존 그림과 같은 값)
      (3) both haps  hap1 ∩ hap2                      → 오름 = 두 hap 모두에서 조립된 SD 가 늘어남
      (4) frac_both  (3)/(1)
    굵은 선 = 샘플 평균, 얇은 선 = 샘플별 (seed 평균).
    """
    import re
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    d = df.copy()
    d["coverage"] = d["condition"].str.extract(r"^(\d+)x").astype(int)
    d["hic"] = d["condition"].str.endswith("_hic")
    per_s = d.groupby(["hic", "coverage", "sample"])[["union_bp", "per_hap_bp", "intersect_bp", "frac_both"]].mean().reset_index()
    over = per_s.groupby(["hic", "coverage"])[["union_bp", "per_hap_bp", "intersect_bp", "frac_both"]].mean().reset_index()
    covs = sorted(d["coverage"].unique())
    style = {False: dict(label="HiFi only", color="#2a78d6", ls="-", marker="o", mfc="white"),
             True: dict(label="HiFi + HiC", color="#c0392b", ls="--", marker="^", mfc="#c0392b")}
    panels = [("union_bp", "hap1 \u222a hap2  (SD footprint on CHM13)", 1e6, "Mb"),
              ("per_hap_bp", "per-haplotype mean  (= SD length metric)", 1e6, "Mb"),
              ("intersect_bp", "hap1 \u2229 hap2  (SD in both haplotypes)", 1e6, "Mb"),
              ("frac_both", "fraction of SD in both haplotypes", 1.0, "")]
    fig, axes = plt.subplots(1, 4, figsize=(15, 3.8))
    for ax, (col, title, div, unit) in zip(axes, panels):
        for hic in (False, True):
            st = style[hic]
            o = over[over.hic == hic].set_index("coverage").reindex(covs)
            ax.plot(covs, o[col] / div, color=st["color"], ls=st["ls"], marker=st["marker"], mfc=st["mfc"],
                    mew=1.5, ms=7, lw=2.2, label=st["label"], zorder=3)
            for s_, g in per_s[per_s.hic == hic].groupby("sample"):
                g = g.set_index("coverage").reindex(covs)
                ax.plot(covs, g[col] / div, color=st["color"], ls=st["ls"], lw=0.8, alpha=0.3, zorder=2)
        ax.set_xticks(covs)
        ax.set_xticklabels([f"{c}x" for c in covs])
        ax.set_xlabel("HiFi coverage")
        ax.set_title(title, loc="left", fontsize=9.5, fontweight="bold")
        ax.set_ylabel(unit)
        ax.grid(axis="y", color="#e5e5e5")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        if col == "frac_both":
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{100 * v:.1f}%"))
    # 세 bp 패널은 같은 y 범위(Mb 폭)로 두면 "union 은 평평, 나머지는 오름" 이 한눈에 비교됨
    spans = []
    for ax, (col, _, div, _) in zip(axes[:3], panels[:3]):
        lo, hi = ax.get_ylim()
        spans.append((lo, hi))
    width = max(hi - lo for lo, hi in spans)
    for ax, (lo, hi) in zip(axes[:3], spans):
        mid = (lo + hi) / 2
        ax.set_ylim(mid - width / 2, mid + width / 2)
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle(
        f"{args.sd_type.capitalize()} SD",
        fontsize=18, fontweight="bold", color="black", x=0.5, ha="center"
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(args.out.with_suffix(".pdf"))
    plt.close(fig)


if __name__ == "__main__":
    main()
