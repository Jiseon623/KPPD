#!/usr/bin/env python3
# conda activate pythonJiseon (CPU 서버)
"""
SD length: HiFi-only vs HiFi+HiC at matched coverage (30x, 40x, 50x).

Input (whitespace-separated, no header; lines that don't match the name pattern are skipped):
    KPPD129.hifi30x_seed100.hap1        145512      <- HiFi only
    KPPD129.hifi30x_seed100_hic.hap1    151230      <- HiFi + HiC

Usage:
    python plot_sd_length_hic.py --nohic-dir DIR_WITHOUT_HIC --hic-dir DIR_WITH_HIC -o SD_length_hic.pdf

Statistics (per panel = intra / inter):
    unit of analysis = sample (individual). hap1/hap2 are averaged, then the 3 seeds
    (read subsamples = technical replicates of the same genome) are averaged, so each
    sample contributes one value per condition. Paired t-test over samples (n = 4).
      [1] HiC effect      : (HiFi+HiC) - (HiFi) at each coverage, and pooled over coverages
      [2] coverage effect : 40x - 30x and 50x - 30x within each condition (HiFi-only and HiFi+HiC)
      [3] which is larger : HiC at 30x vs raising coverage to 40x / 50x without HiC, tested directly as H30 - N40, H30 - N50
Pairing is done at (sample, coverage, seed, hap) BEFORE averaging. Unpaired haps are dropped, and a seed is kept
only if every expected hap is paired in both conditions. [2] and [3] use one common set of samples that have
every requested coverage. The script STOPS (instead of silently changing the question) when a requested coverage
has no paired data, when no seed has all haps paired, when fewer than 2 samples are complete, or when the same
assembly appears twice. Partial losses are reported as [warn] lines in the stats output.
Outputs: <out>.pdf (3 rows), <out>.<panel>.tsv (sample-level), <out>.<panel>.seeds.tsv, <out>.<panel>.effects.tsv, <out>.stats.txt
"""
import argparse
import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

NAME_RE = re.compile(r"^(?P<sample>[^.]+)\.hifi(?P<cov>\d+)x_seed(?P<seed>\d+)(?P<hic>_hic)?\.hap(?P<hap>\d)$")
PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300"]
STYLE = {0: dict(ls="-", marker="o", mfc="white", name="HiFi"), 1: dict(ls="--", marker="^", mfc=None, name="HiFi+HiC")}


def load(path, expect_hic):
    rows = []
    for ln, line in enumerate(open(path), 1):
        f = line.split()
        if len(f) < 2:
            if f:
                print(f"[skip] {path}:{ln}: '{line.strip()}'", file=sys.stderr)
            continue
        name, value = f[:2]
        m = NAME_RE.match(name)
        if not m:
            print(f"[skip] {path}:{ln}: '{name}'", file=sys.stderr)
            continue
        if (m["hic"] is not None) != expect_hic:
            continue
        rows.append(dict(sample=m["sample"], coverage=int(m["cov"]), seed=int(m["seed"]), hap=int(m["hap"]),
                         hic=int(expect_hic), value=float(value)))
    return pd.DataFrame(rows)


def paired_t(d):
    """mean, 95% CI, p of a vector of paired differences (one per sample)."""
    d = np.asarray(d, float)
    if len(d) < 2:
        return dict(n=len(d), mean=d.mean() if len(d) else np.nan, lo=np.nan, hi=np.nan, p=np.nan)
    t = stats.ttest_1samp(d, 0)
    ci = t.confidence_interval(0.95)
    return dict(n=len(d), mean=d.mean(), lo=ci.low, hi=ci.high, p=t.pvalue)


def star(p):
    return "" if not np.isfinite(p) else "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def fmt(r, base=None):
    pct = f" ({100 * r['mean'] / base:+.1f}%)" if base else ""
    return f"{r['mean']:+9.0f} bp{pct}  95% CI [{r['lo']:+.0f}, {r['hi']:+.0f}]  p = {r['p']:.3g} {star(r['p'])}  n = {int(r['n'])}"


def pair_and_average(df, log, n_haps):
    """
    1. pair HiFi-only and HiFi+HiC at the finest level (sample, coverage, seed, hap); drop anything unpaired
    2. average hap1/hap2 within each seed            -> seed-level pairs  (for the faint dots)
    3. average seeds within each sample              -> sample-level pairs (unit of the test)
    Averaging after pairing guarantees both conditions are built from the same seeds and haps.
    """
    key = ["sample", "coverage", "seed", "hap"]
    dup = df[df.duplicated(key + ["hic"], keep=False)]
    if len(dup):
        sys.exit("duplicate assembly entries (same sample/coverage/seed/hap/condition appears more than once):\n"
                 + dup.sort_values(key + ["hic"]).to_string(index=False))
    no = df[df.hic == 0].set_index(key)["value"].rename("nohic")
    hi = df[df.hic == 1].set_index(key)["value"].rename("hic")
    pr = pd.concat([no, hi], axis=1)
    miss = pr[pr.isna().any(axis=1)]
    for idx, r in miss.iterrows():
        log.append(f"  [warn] unpaired, dropped: {idx[0]} {idx[1]}x seed{idx[2]} hap{idx[3]} "
                   f"({'HiC' if np.isnan(r['hic']) else 'HiFi-only'} missing)")
    pr = pr.dropna().reset_index()
    if pr.empty:
        sys.exit("no HiFi / HiFi+HiC pairs found (check --nohic-dir / --hic-dir and the name pattern)")
    # keep only seeds that still have every expected hap in BOTH conditions, so "hap1/hap2 average" means the same everywhere
    nh = pr.groupby(["sample", "coverage", "seed"])["hap"].nunique()
    bad = nh[nh < n_haps]
    for (smp_, cov_, seed_), k in bad.items():
        log.append(f"  [warn] {smp_} {cov_}x seed{seed_}: only {k}/{n_haps} haps paired -> seed dropped")
    pr = pr.merge(nh[nh == n_haps].reset_index()[["sample", "coverage", "seed"]], on=["sample", "coverage", "seed"])
    if pr.empty:
        sys.exit(f"no seed has all {n_haps} haps paired in both conditions -> nothing to analyse")
    seedlv = pr.groupby(["sample", "coverage", "seed"])[["nohic", "hic"]].mean().reset_index()
    seedlv["diff"] = seedlv["hic"] - seedlv["nohic"]
    smp = seedlv.groupby(["sample", "coverage"])[["nohic", "hic"]].mean().reset_index()
    smp["diff"] = smp["hic"] - smp["nohic"]
    smp["n_seeds"] = seedlv.groupby(["sample", "coverage"]).size().values
    return seedlv, smp


def analyse(df, label, log, n_haps, wanted_covs):
    log.append(f"\n{'=' * 70}\n{label.upper()} SD length   (unit = sample; paired first, then haps and seeds averaged)\n{'=' * 70}")
    seedlv, smp = pair_and_average(df, log, n_haps)
    covs = sorted(smp["coverage"].unique())
    missing_cov = sorted(set(wanted_covs) - set(covs))
    if missing_cov:
        # 끝점이 바뀌면 [2]/[3] 이 다른 질문(예: 30->40x) 에 답하게 되므로 조용히 진행하지 않는다
        sys.exit(f"{label}: requested coverage(s) {missing_cov} have no paired data; "
                 f"pass --coverages {' '.join(map(str, covs))} explicitly if that comparison is what you want")
    # [2] and [3] use ONE common sample set: samples that have every coverage in both conditions
    n_cov = smp.groupby("sample")["coverage"].nunique()
    complete = sorted(n_cov[n_cov == len(covs)].index)
    dropped = sorted(set(n_cov.index) - set(complete))
    if dropped:
        log.append(f"  [warn] excluded from pooled/[2]/[3] (missing a coverage): {', '.join(dropped)}; "
                   f"pooled/[2]/[3] use n = {len(complete)} samples: {', '.join(complete)}")
    if len(complete) < 2:
        sys.exit(f"{label}: only {len(complete)} sample(s) have every coverage in both conditions; "
                 f"a paired test over samples needs at least 2")
    # one % denominator everywhere: the first-coverage HiFi-only mean of the complete samples
    base = smp.loc[smp["sample"].isin(complete) & (smp["coverage"] == covs[0]), "nohic"].mean()
    log.append("[1] HiC effect = (HiFi+HiC) - (HiFi), paired over samples")
    rows = []
    for cov, g in smp.groupby("coverage"):
        r = paired_t(g["diff"])
        rows.append(dict(coverage=cov, **r, pct=100 * r["mean"] / g["nohic"].mean()))
        log.append(f"    {cov:>3d}x : {fmt(r, g['nohic'].mean())}")
    # pooled = each complete sample's mean HiC effect over the same coverages, then paired t over samples
    hic_eff = paired_t(smp[smp["sample"].isin(complete)].groupby("sample")["diff"].mean())
    log.append(f"  pooled over {', '.join(f'{c}x' for c in covs)} (same {len(complete)} samples) : {fmt(hic_eff, base)}")
    log.append(f"           (% here and in [3] = relative to the {covs[0]}x HiFi-only mean, {base:,.0f} bp)")

    # per-sample wide tables restricted to the common complete sample set
    N = smp.pivot(index="sample", columns="coverage", values="nohic").loc[complete]
    H = smp.pivot(index="sample", columns="coverage", values="hic").loc[complete]
    c0 = covs[0]
    base30 = base          # identical by construction (N is restricted to complete samples)

    # ---- coverage effect within each condition: value(c) - value(30x) of the same sample ----
    # eff rows: sample, coverage, hic, delta.  % 는 그 조건의 30x 평균 대비 (HiFi-only 는 N30, HiFi+HiC 는 H30).
    eff_rows = []
    for smp_ in complete:
        for c in covs:
            eff_rows.append(dict(sample=smp_, coverage=c, hic=0, delta=N.loc[smp_, c] - N.loc[smp_, c0]))
            eff_rows.append(dict(sample=smp_, coverage=c, hic=1, delta=H.loc[smp_, c] - H.loc[smp_, c0]))
    eff = pd.DataFrame(eff_rows)
    base_by_cond = {0: N[c0].mean(), 1: H[c0].mean()}
    eff_sum = []
    for (c, h), g in eff.groupby(["coverage", "hic"]):
        r = paired_t(g["delta"]) if c != c0 else dict(n=len(g), mean=0.0, lo=0.0, hi=0.0, p=np.nan)
        eff_sum.append(dict(coverage=c, hic=h, **r, pct=100 * r["mean"] / base_by_cond[h], base_bp=base_by_cond[h]))
    eff_sum = pd.DataFrame(eff_sum)

    log.append(f"\n[2] coverage effect = value(c) - value({c0}x) within each condition, same {len(complete)} samples "
               f"(% of that condition's {c0}x mean)")
    for h, lab in ((0, "HiFi only"), (1, "HiFi + HiC")):
        log.append(f"    {lab} ({c0}x mean = {base_by_cond[h]:,.0f} bp)")
        for c in covs[1:]:
            r = eff_sum[(eff_sum.coverage == c) & (eff_sum.hic == h)].iloc[0]
            log.append(f"      {c0}x -> {c:>2d}x : {fmt(r, base_by_cond[h])}")

    # ---- head-to-head: HiC at 30x vs each higher coverage without HiC ----
    log.append(f"\n[3] adding HiC at {c0}x  vs  raising HiFi coverage without HiC (same {len(complete)} samples)")
    for c in covs[1:]:
        direct = paired_t(H[c0] - N[c])
        bigger = "adding HiC" if direct["mean"] > 0 else f"raising coverage to {c}x"
        verdict = (f"{bigger} gives the larger SD length (p = {direct['p']:.3g})" if np.isfinite(direct["p"]) and direct["p"] < 0.05
                   else f"observed mean favours {bigger}, but no statistically significant difference between the two effects was detected (p = {direct['p']:.3g})")
        log.append(f"    H{c0} - N{c} : {fmt(direct, base30)}   => {verdict}")
    for c in covs[1:]:   # 같은 coverage 에서 HiC 가 더해 주는 양도 같이 (= [1] 의 coverage 별 값이지만 complete 샘플 기준)
        r = paired_t(H[c] - N[c])
        log.append(f"    (HiC effect at {c}x, H{c} - N{c} : {fmt(r, base30)})")
    return seedlv, smp, pd.DataFrame(rows), eff, eff_sum


def draw_effects(ax, eff, eff_sum, label, colors):
    """
    세 번째 행: coverage 효과만. 각 조건(HiFi-only / HiFi+HiC) 안에서 같은 개체의 30x 대비 변화량.
    얇은 선 = 개체, 검은 네모 = 샘플 평균 ± 95% CI, 숫자 = bp (%) 별표 (가운데 행과 같은 형식).
    """
    covs = sorted(eff["coverage"].unique())
    for h in (0, 1):
        st = STYLE[h]
        off = -0.8 if h == 0 else 0.8
        for s_, g in eff[eff.hic == h].groupby("sample"):
            g = g.sort_values("coverage")
            ax.plot(g["coverage"] + off, g["delta"], color=colors[s_], ls=st["ls"], marker=st["marker"],
                    mfc=st["mfc"] or colors[s_], ms=4, lw=0.8, alpha=0.5)
        m = eff_sum[eff_sum.hic == h].sort_values("coverage")
        ax.errorbar(m["coverage"] + off, m["mean"], yerr=[m["mean"] - m["lo"], m["hi"] - m["mean"]], color="black",
                    ls=st["ls"], marker="s", mfc="black" if h else "white", ms=6, lw=2.4, capsize=4,
                    label=f"{st['name']}: mean \u00b1 95% CI", zorder=5)
    # 가운데 행과 같은 형식의 주석. coverage 마다 "그 자리" 의 whisker 꼭대기(두 조건의 CI 상한과 개체 점 중 최대)
    # 에서 일정 간격 위에 HiFi 라벨, 그 위에 HiFi+HiC 라벨을 쌓는다 → 40x 와 50x 의 라벨 높이가 각자 다름
    hi_ = max(eff_sum["hi"].max(), eff["delta"].max())
    lo_ = min(eff_sum["lo"].min(), eff["delta"].min())
    pad = 0.08 * (hi_ - lo_ if hi_ > lo_ else abs(hi_) + 1)
    top_needed = hi_
    for c in covs[1:]:
        local_top = max(eff_sum.loc[eff_sum.coverage == c, "hi"].max(), eff.loc[eff.coverage == c, "delta"].max())
        for h, dy in ((0, 0.6 * pad), (1, 3.0 * pad)):
            r = eff_sum[(eff_sum.coverage == c) & (eff_sum.hic == h)].iloc[0]
            ax.annotate(f"{STYLE[h]['name']}: {r['mean']:+.0f} bp\n({r['pct']:+.1f}%) {star(r['p'])}",
                        (c, local_top + dy), ha="center", va="bottom", fontsize=7.5)
        top_needed = max(top_needed, local_top + 5.4 * pad)
    ax.set_ylim(lo_ - pad, top_needed + 0.5 * pad)
    ax.axhline(0, color="#888", lw=1)
    ax.set_title(f"{label}: coverage effect (\u0394 vs {covs[0]}x, per condition)", loc="left", fontweight="bold")
    ax.set_ylabel(f"\u0394 SD length vs {covs[0]}x (bp)")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v / 1e3:+.0f}k"))
    ax.set_xticks(covs)
    ax.set_xticklabels([f"{c}x" for c in covs])
    ax.set_xlim(covs[0] - 6, covs[-1] + 6)
    ax.set_xlabel("HiFi coverage")
    ax.grid(axis="y", color="#e5e5e5")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def draw(axes, seedlv, smp, delta, label, colors):
    covs = sorted(smp["coverage"].unique())
    samples = sorted(smp["sample"].unique())
    rng = np.random.default_rng(0)
    # top: both conditions, one line per sample, dots = seeds
    ax = axes[0]
    for s in samples:
        for h in (0, 1):
            st, c = STYLE[h], colors[s]
            off = -0.8 if h == 0 else 0.8
            r = seedlv[seedlv["sample"] == s]
            ax.scatter(r["coverage"] + off + rng.uniform(-0.4, 0.4, len(r)), r["hic"] if h else r["nohic"], s=14, color=c,
                       alpha=0.3, marker=st["marker"], edgecolor="none")
            m = smp[smp["sample"] == s].sort_values("coverage")
            ax.plot(m["coverage"] + off, m["hic"] if h else m["nohic"], color=c, ls=st["ls"], marker=st["marker"],
                    mfc=st["mfc"] or c, mew=1.5, ms=6, lw=1.6, label=f"{s} {st['name']}")
    for h in (0, 1):
        st = STYLE[h]
        m = smp.groupby("coverage")[["nohic", "hic"]].mean()
        ax.plot(m.index, m["hic"] if h else m["nohic"], color="black", ls=st["ls"], marker="s", mfc="black" if h else "white",
                ms=5, lw=2.4, label=f"mean {st['name']}", zorder=5)
    ax.set_title(f"{label}: HiFi vs HiFi+HiC", loc="left", fontweight="bold")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v / 1e6:.1f}M"))
    # bottom: paired difference per sample + mean with sample-level 95% CI
    ax = axes[1]
    n = len(samples)
    for i, s in enumerate(samples):
        off = (i - (n - 1) / 2) * 1.2
        r = seedlv[seedlv["sample"] == s]           # faint dots = each seed's paired difference
        ax.scatter(r["coverage"] + off + rng.uniform(-0.4, 0.4, len(r)), r["diff"], s=14, color=colors[s], alpha=0.3, edgecolor="none")
        m = smp[smp["sample"] == s].sort_values("coverage")   # line = sample mean of its seeds
        ax.plot(m["coverage"] + off, m["diff"], color=colors[s], marker="o", ms=5, lw=1, alpha=0.8, label=s)
    ax.errorbar(delta["coverage"], delta["mean"], yerr=[delta["mean"] - delta["lo"], delta["hi"] - delta["mean"]],
                color="black", lw=2.4, ls="--", marker="s", ms=6, capsize=4,
                label="mean (95% CI, n = " + ("/".join(str(int(v)) for v in delta["n"]) if delta["n"].nunique() > 1
                                              else str(int(delta["n"].iloc[0]))) + " samples)", zorder=5)
    hi_ = max(delta["hi"].max(), seedlv["diff"].max())
    lo_ = min(delta["lo"].min(), seedlv["diff"].min())
    pad = 0.08 * (hi_ - lo_ if hi_ > lo_ else abs(hi_) + 1)
    for _, r in delta.iterrows():
        ax.annotate(f"{r['mean']:+.0f} bp\n({r['pct']:+.1f}%) {star(r['p'])}", (r["coverage"], hi_ + pad),
                    ha="center", va="bottom", fontsize=8)
    ax.set_ylim(lo_ - pad, hi_ + 5 * pad)       # 위쪽에 주석 공간 확보 (차이가 모두 음수여도 잘리지 않음)
    ax.axhline(0, color="#888", lw=1)
    ax.set_title(f"{label}: (HiFi+HiC) − HiFi", loc="left", fontweight="bold")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v / 1e3:+.0f}k"))
    for a in axes:
        a.set_xticks(covs)
        a.set_xticklabels([f"{c}x" for c in covs])
        a.set_xlim(covs[0] - 6, covs[-1] + 6)
        a.set_xlabel("HiFi coverage")
        a.grid(axis="y", color="#e5e5e5")
        for side in ("top", "right"):
            a.spines[side].set_visible(False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nohic-dir", type=Path, required=True)
    ap.add_argument("--hic-dir", type=Path, default=Path("."))
    ap.add_argument("--files", nargs="+", default=["SD_intra_length.txt", "SD_inter_length.txt"])
    ap.add_argument("--coverages", nargs="+", type=int, default=[30, 40, 50])
    ap.add_argument("--haps", nargs="+", type=int, default=[1, 2], help="expected haplotypes per assembly")
    ap.add_argument("-o", "--out", type=Path, default=Path("SD_length_hic.pdf"))
    args = ap.parse_args()

    panels = []
    for fn in args.files:
        a, b = args.nohic_dir / fn, args.hic_dir / fn
        if not (a.exists() and b.exists()):
            print(f"[warn] {fn}: missing file, skipping", file=sys.stderr)
            continue
        df = pd.concat([load(a, False), load(b, True)])
        df = df[df.coverage.isin(args.coverages) & df.hap.isin(args.haps)]
        if len(df):
            panels.append((re.sub(r"^SD_|_length.*$", "", Path(fn).stem), df))
    if not panels:
        sys.exit("no input")

    samples = sorted({s for _, d in panels for s in d["sample"].unique()})
    colors = {s: PALETTE[i % len(PALETTE)] for i, s in enumerate(samples)}
    log = []
    fig, axes = plt.subplots(3, len(panels), figsize=(6.2 * len(panels), 12.6), squeeze=False)
    stem = args.out.with_suffix("")
    for j, (label, df) in enumerate(panels):
        seedlv, smp, delta, eff, eff_sum = analyse(df, label, log, n_haps=len(args.haps), wanted_covs=args.coverages)
        draw(axes[:2, j], seedlv, smp, delta, label, colors)
        draw_effects(axes[2, j], eff, eff_sum, label, colors)
        smp.to_csv(f"{stem}.{label}.tsv", sep="\t", index=False, float_format="%.0f")
        eff_sum.to_csv(f"{stem}.{label}.effects.tsv", sep="\t", index=False, float_format="%.4g")
        seedlv.to_csv(f"{stem}.{label}.seeds.tsv", sep="\t", index=False, float_format="%.0f")
    axes[0][0].set_ylabel("SD length (bp)")
    axes[1][0].set_ylabel("Δ SD length (bp)")
    axes[0][-1].legend(frameon=False, fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1))
    axes[1][-1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    axes[2][-1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    fig.suptitle("SD length: HiFi (open, solid) vs HiFi+HiC (filled, dashed).  top: line = sample (haps & seeds averaged), dots = seeds.\n"
                 "middle: dots = seed-level paired difference, line = sample mean, black = mean of samples ± 95% CI (n = samples); "
                 "stars = paired t over samples, uncorrected.\nbottom: coverage effect = change from the same individual's 30x assembly "
                 "within each condition (thin = individuals, black = mean ± 95% CI, % of that condition's 30x)",
                 fontsize=9, color="#52514e", x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(args.out, dpi=200)
    text = "\n".join(log)
    print(text)
    Path(f"{stem}.stats.txt").write_text(text + "\n")
    print(f"\nsaved {args.out}, {stem}.*.tsv, {stem}.stats.txt")


if __name__ == "__main__":
    main()
