# SD 위치 차이 분석 (depth 증가 / HiC 추가로 SD 양이 느는 원인과 위치)

## 0. 환경
```bash
mamba env create -f environment.yml -p /home/jiseon623/miniforge3/envs/sd_diff
mamba activate sd_diff
```
파일: `environment.yml`, `sd_diff.py`, `hap_accounting.py`, `shared_path.py`, `annotate_regions.py`(모두 sd_diff.py 를 import 하므로 같은 디렉토리), `plot_karyotype.R`

## 1. 입력
```bash
D1=/2Data/jiseon623/01_projects/KPP_revision/03-1_SD_analysis_4KPP_seeds/03_segmentalDuplications_sedef
D2=/2Data/jiseon623/01_projects/KPP_revision/03-2_SD_analysis_4KPP_HiC/03_segmentalDuplications_sedef
CS=chm13v2.0.chrom.sizes      # cut -f1,2 chm13v2.0.fa.fai
```
BED (chrom start end), 파일명 = assembly 이름 (`KPPD132.hifi30x_seed100.hap1`) 또는 그 뒤에 확장자 하나 (`.bed`). `CHM13` 등 형식이 다른 줄은 건너뜀.

## 2. 실행
```bash
for T in intra inter; do
  # (1) 원인: SD length 증가가 새 위치인지, 두 haplotype 모두 조립된 결과인지
  python hap_accounting.py --sd-type $T \
     --nohic-dir $D1/SD_${T}_map_filter1_filter2_merge --hic-dir $D2/SD_${T}_map_filter1_filter2_merge
  # (2) 위치: 30x 대비 비교군에서 새로 SD 로 불리는 영역 (샘플별) + hap 상태 전이 (1->2 등)
  #     + 샘플 간 공통 (기본 4/4 전원; gained / gained_strict / lost 각각, permutation 검정; >=2, >=3 BED 도 저장)
  #     샘플 간 공통이 필요 없으면 --permutations 1000 대신 --no-shared
  python sd_diff.py --sd-type $T --permutations 1000 \
     --nohic-dir $D1/SD_${T}_map_filter1_filter2_merge --hic-dir $D2/SD_${T}_map_filter1_filter2_merge \
     --genome $CS --out sd_diff_$T --control 30x --compare 30x_hic 40x 40x_hic 50x 50x_hic
  Rscript plot_karyotype.R --outdir sd_diff_$T --prefix $T --genome $CS \
     --control 30x --compare 30x_hic,40x,40x_hic,50x,50x_hic      # gained 만 그리려면 --gained-only, 공통 그림 생략은 --skip-shared
done
```
최종 비교군만 남기려면 `--compare 40x_hic` (R 도 `--compare 40x_hic`).
seed/hap 파일이 하나라도 없거나 `--genome`/`--background` 가 잘못되면 **출력 폴더를 건드리기 전에** 중단합니다 (`--allow-missing` 으로 강행 가능하지만 "≥2/3" 의 뜻이 바뀜).

## 3. 기본값과 뜻
| 옵션 | 기본 | 뜻 |
|---|---|---|
| `--hap-mode` | **union** | seed 마다 hap1∪hap2 → gained = CHM13 상 **새 SD 위치** |
| | intersect | 두 hap 모두에서 SD 인 영역 (gained 에 1→2 가 섞이므로 "새 위치" 로 읽지 말 것) |
| `--k-call` | 2 | 조건에서 "SD 로 부름" = ≥2/3 replicates |
| `--max-ctrl` | 1 | gained = 비교군 ≥2/3 **and** 30x ≤1/3. 결과는 항상 **strict(30x 0/3)** 와 **weak(30x 1/3)** 로 나뉘어 저장 |
| `--min-len` | 1000 | 묶음(아래)의 bp 합이 1 kb 미만이면 제거 (SD 경계 jitter) |
| `--merge-gap` | 1000 | **길이 판정용 묶음 거리**. 1 kb 이내 조각들은 bp 합으로 min-len 을 판정하되, 조각은 원래 모양대로 저장 → 중간 염기는 bp 에 안 들어가고, 쪼개진 진짜 영역도 안 사라짐 |
| `--min-samples` | 4 | 샘플 간 공통 기준 (전원). BED 는 ≥2/≥3/전원 모두 저장, permutation p 는 ≥min-samples 와 전원 둘 다 |
| `--permutations` | 0 | 샘플 간 공통 permutation (필요할 때만) |
| `--pattern` | auto | 정확히 `<name>` 인 파일, 없으면 `<name>.bed` 만 (`.idx` 같은 보조 파일은 읽지 않음). 직접 주려면 `'{name}.txt'` 등 |
| `--null` | sd | permutation 배경 = SD 로 불린 적 있는 영역 안 (SD 가 몰린 자리 보존). `genome` 은 유전체 전체. 배치는 빈 구간 분할 방식으로 **비중첩·covered bp 정확히 보존**; 불가능하면 그 검정의 p 는 비우고 `perm_note` 에 사유 |
| `--share-slop` | 5000 | 샘플 공통 1→2 후보를 묶을 때 허용 간격 (bp) |
| `--background` | — | 배경 BED 를 고정. 기본은 이번 실행의 샘플·조건으로 만들어 `tables/<T>.null_background.bed` 에 저장 → 실행 간 비교 시 그 파일을 넘길 것 |
| `--no-shared` | off | 샘플 간 공통 (gained/lost **및 1→2**) / profile 분석 생략 |

"새로 검출된 SD" 라고 부를 수 있는 것은 `gained_strict` (30x 세 replicate 어디에도 없던 영역) 뿐입니다.
`gained_weak` 는 30x 에서 1/3 에 이미 잡히던 영역이 안정화된 것입니다. `diff_summary.tsv` 와 report 에 둘 다 나옵니다.

## 4. 결과 읽기
* **`hap_accounting.<T>.pdf/.tsv`** — x = coverage, HiFi-only(실선) vs HiFi+HiC(점선). 4 패널: union(평평) / per-hap(상승) / both-hap(상승) / frac_both.
  → "HiC/depth 는 새 SD 위치를 찾는 게 아니라 같은 SD 를 두 haplotype 모두에서 조립한다"
* `sd_diff_<T>/tables/<T>.diff_summary.tsv` — 샘플 × comparison 별 gained/lost bp 와 strict/weak 분리 (표에 둘 다 적기)
* `sd_diff_<T>/tables/<T>.reproducibility.tsv` — `frac_unstable`(비율) × 100 이 gained_pct 의 노이즈 기준선
* `sd_diff_<T>/tables/<T>.shared_summary.tsv` + `shared/*.ge2.bed` + `figures/<T>.shared_vs_permutation.pdf` —
  샘플 간 공통 (gained / gained_strict / lost). `shared_frac` = 공통 bp / 합집합 bp, `enrichment`, `perm_p` (≥min-samples), `*_all` (전원).
  permutation 배경은 기본 `--null sd` (SD 로 불린 적 있는 영역 안에서 무작위 배치) 라 "SD 영역 안에서도 특정 자리에 몰리는가" 를 묻는다.
  `baseline_30x_SD` 행은 30x SD 자체의 샘플 간 공유율 (참고용). gained 와는 집합 크기·검출 가능 위치가 다르므로
  공유율·p 값은 **위치 선호를 주장하는 근거가 아니라 4/4 후보를 추리는 탐색 지표** 로 읽을 것.
  `.all_of_4.bed` 의 숫자는 실제 처리된 샘플 수 — `--samples` 를 줄이거나 `--allow-missing` 을 쓰면 4/4 가 아닐 수 있음.
  같은 `--out` 에 재실행하면 같은 접두어(`intra.` 등)의 이전 결과는 자동으로 지워짐 (옛 `.ge4.bed` 가 남지 않음).
  `--compare` 를 줄이면 기본 배경(SD 합집합)도 달라지므로, 실행 간 p 값을 비교하려면 `--background` 로 고정.
* **`tables/<T>.shared_1to2_ranked.tsv`** + `shared/<T>.30x_vs_<cmp>.1to2*.bed` — **샘플 공통 1→2 위치**.
  공유는 **실제 같은 염기에서의 support** 로 셈. `shared/…1to2.ge{k}.bed`, `.all_of_4.bed` 가 엄격한 좌표(slop 0),
  `…1to2_slop.*` 는 각 샘플 구간을 `--share-slop` 만큼 양쪽으로 넓힌 뒤 쌓은 것(경계 차이 흡수; 사슬 묶임 없음).
  순위표의 **행은 그 comparison 에서 ≥ min-samples 샘플이 겹치는 영역만** (좌표 = 그 염기 범위, slop 기준) 이며,
  그 안에서 `n_samples` 나 `n_comparisons` 가 바뀌는 좌표마다 행이 쪼개진다 → 두 값은 **행 전체에서 성립** (최댓값이 아님).
  쪼개진 조각은 `block` 열(원래 ≥min-samples 영역, chrom:start-end)로 묶어 보면 된다.
  `bp_exact` = 그 안에서 slop 없이도 ≥ min-samples 인 bp, `n_comparisons` = 행 전체에서 ≥ min-samples 공통인 comparison 수,
  seed 증거(`seed_both_cmp` 높고 `seed_both_ctrl` 낮고 `seed_any_ctrl` 높아야 전형적 1→2), `score` 로 정렬.
  `bp_exact > 0` 인 행에 대해 **모든 조건(30x + 모든 comparison)의 seed 별 검출 상태** (조건 간 seed 를 짝짓는 것은 아님):
  **`tables/<T>.shared_1to2_conditions.tsv`** — 간단한 표. 행 = 영역 × 조건. 조회 영역 = `query` (= `exact_shared`, slop 없는 정확한
  공유 좌표; 행 전체가 아님). 상태 = **기존 hap 상태**(replicate ≥ k_call 합의, `hap_transition` 과 같은 정의)를 그 좌표에 적용:
  조회 영역 전체가 한 상태면 `0/1/2`, 섞이면 `mixed` (`mixed_detail` 에 0/1/2 비율). `sample_states` (`A=2,B=mixed,…`),
  `sample_frac_2hap`, `n_state0/1/2`, `n_mixed`, `n_na`, `mean_frac_2hap`, `is_row_comparison` (그 행이 나온 비교군; 거기선 n_state2 = 전원이어야 정상).
  "40x 에서만 4/4 인데 50x 에서는 몇 샘플이 2 인가" 를 한 줄로 읽음.
  **`tables/<T>.shared_1to2_matrix.tsv`** — 자세한 표. 행 = 영역 × 조건 × 샘플 × seed. 핵심 열은 **행 좌표 안에서 염기 단위로 센**
  `bp_0hap / bp_1hap / bp_2hap` (어느 hap 에도 없음 / 정확히 한 hap / 두 hap 모두) 과 `frac_2hap` = bp_2hap / 행 길이.
  30x 에서 `bp_1hap` 이 크고 비교군에서 `bp_2hap` 이 크면 그 염기들이 1→2. (두 hap 이 서로 다른 염기를 덮는 경우도 올바르게 1 로 셈.)
  `exact_shared` = 행 안에서 slop 없이 ≥ min-samples 인 정확한 공유 구간, `hap1_sd_near`/`hap2_sd_near` = 행 ± slop 과 겹치는 SD 구간 좌표(참고용; 행 밖 구간 포함).
  `status` = observed / missing_seed / missing_hap1·2 / missing_condition (`--allow-missing` 시 파일 누락은 NA 로, 'SD 없음(0)' 과 구분).
  `tables/<T>.shared_1to2_detail.tsv` — 긴 형식 (hap 당 한 줄, `status` = observed / no_overlap / missing_file, `sd_start/sd_end`, `overlap_bp`).
  순위표의 `frac2_ctrl / frac2_cmp / frac1_ctrl / frac1_cmp` = 위 분율을 `샘플:seed=값,…` 로 요약 (누락 seed 는 NA).
  `bp_exact = 0` 인 행(5 kb 이내 인접만)은 상세표에 포함하지 않음; 모두 0 이면 헤더만 있는 빈 파일.
  탐색용으로 support ≥ 2 로 이어진 넓은 주변 영역은 `tables/<T>.shared_1to2_neighborhood.tsv` (최대 support 와 ≥min 인 bp 를
  함께 적음; 전체 범위가 그 support 인 것은 아님). R 그림 2 에 `1to2`, `1to2_slop` 트랙 추가.
* hap 상태는 **replicate support 기준의 합의 상태** (2 = 두 hap 모두 SD 인 seed ≥ k_call; 1 = 어느 hap 이든 ≥ k_call 이면서 2 아님).
  seed 마다 일관되게 한 hap 이라는 뜻은 아님. 엄격한 보조 정의 `1->2_strict`(30x 에서 '정확히 한 hap' seed ≥ k_call, 두 hap 모두 seed = 0)
  가 `hap_transition.tsv` 와 `transition.bed` 에 별도 열/라벨로 있음.
* **`tables/<T>.hap_trajectory.tsv`** + `_summary.tsv` — **30x 에서 상태 1 인 염기만** (`--trajectory-anchor 30x=1`) 골라,
  다른 조건을 순서대로 거치며 갖는 상태 경로별 bp (샘플별). `--trajectories` 기본 `40x,50x` → `2/2` (둘 다 완성), `2/1` (40x 만),
  `1/2` (50x 만), `1/1` (그대로), `0/…` (SD 사라짐); `30x_hic,40x_hic,50x_hic` → `2/2/2` … `pct` = 그 샘플의 30x=1 염기 합 대비.
  입력이 모두 있는 샘플은 **가능한 모든 조합을 bp=0 까지 포함** 해 출력 (샘플별 bp 합 = 30x=1 염기 합, pct 합 = 100);
  조건이 빠진 샘플은 0 으로 채우지 않고 `status=missing_condition:<조건>` 한 줄. `_summary.tsv` 의 평균은 유효 샘플 전체(0 포함),
  `n_positive` = 양수인 샘플 수.
  이 표가 직접 보여주는 것: **각 샘플의 30x state 1 영역에서 두 hap 검출 상태가 여러 assembly 조건에 걸쳐 얼마나 유지되는가.**
  "한 조건에서만 2" 를 셀 때는 `2/1`, `1/2` 뿐 아니라 `2/0`, `0/2` 도 포함할 것. 조건 간 유지가 높고 샘플 공통(`shared_1to2_*`)이
  없다는 것은 개체 특이성과 **부합**하지만, replicate 차이와 개체 차이를 가르려면 seed 별 지지도(`shared_1to2_matrix.tsv`,
  `hap_transition.tsv` 의 `1->2_strict`) 를 함께 봐야 하며 이 표만으로 확정하지 않는다.
  상태 정의는 `hap_transition` 과 동일. 기준 없이 보려면 `--trajectory-anchor none`.
  `n_segments` 는 그 상태가 이어지는 염기 덩어리 수이지 SD 호출 수가 아님 (참고용).
* **`sd_diff_<T>/figures/<T>.hap_transition.pdf`** + `tables/<T>.hap_transition_summary.tsv` — comparison 별
  1→2 / 0→2 / 0→1 bp (샘플 평균 ± SD, % = gain 합 대비). 1→2 가 압도적이면 "새 위치가 아니라 haplotype 완성".
  샘플별 원값은 `tables/<T>.hap_transition.tsv`, 위치는 `hapstate/*.transition.bed`
  (karyotype 버전 `<T>.karyo.hapstate.*.pdf` 도 나오지만 복잡해서 보조용).
* `sd_diff_<T>/figures/<T>.karyo.30x_vs_<cmp>.per_sample.pdf` — 샘플별 gained 위치 (회색 = 30x SD 밀도)
* `sd_diff_<T>/diff/<T>.<sample>.30x_vs_<cmp>.gained_strict.bed` — gap/repeat 분석에 쓸 '새 위치' 좌표 (`.gained.bed` = strict+weak)
* `diff/*.joint.tsv` (chrom start end s_ctrl s_cmp) 가 원자료. 정의를 바꾸면 여기서 재계산됨.

lost > gained 가 나오면 (union 모드에서 흔함): 30x 의 한쪽 hap·일부 replicate 에만 잡히는 산발적 호출이
비교군에서 정리된 것. joint.tsv 의 s_ctrl × s_cmp 교차표(bp 가중)로 확인:
```bash
python - <<'EOF'
import pandas as pd, glob
for f in sorted(glob.glob("sd_diff_intra/diff/*.joint.tsv")):
    d = pd.read_csv(f, sep="\t"); w = d.end - d.start
    print(f, "\n", pd.crosstab(d.s_ctrl, d.s_cmp, values=w, aggfunc="sum").fillna(0).astype(int))
EOF
```

## 5. 재실행 없이 추가 분석: `shared_path.py` (hap 상태 BED 재사용)
`sd_diff.py` 가 쓴 `hapstate/<T>.<sample>.<cond>.hapstate.bed` (조건별 hap 상태 1/2, 상태 0 = 없음) 만 읽으므로 몇 초면 끝남.
```bash
python shared_path.py --outdir sd_diff_intra --prefix intra \
    --pattern 30x=1 30x_hic=2 40x=2 40x_hic=2 50x=2 50x_hic=2 --min-samples 2        # [--share-slop 5000 --genome $CS]
```
* 패턴 = 조건별 hap 상태가 **정확히** 이 값인 염기 (샘플마다). 상태 자리에 `12` 처럼 쓰면 "그중 하나".
* 길이 필터는 sd_diff.py 와 같은 `--merge-gap/--min-len` 묶음 규칙.
* 출력은 **prefix/tag 전용 폴더** `shared_path/<T>.<tag>/` 에 모두 들어가고, 재실행 시 그 폴더만 통째로 교체 (다른 tag 는 안 건드림):
  `<sample>.bed` (샘플별), `ge{k}.bed` (k 샘플 이상 공통, slop 0), `slop<N>.ge{k}.bed` (slop 줬을 때),
  `shared_path_summary.tsv` (샘플별 bp, ≥k 공통 bp), `shared_path_ranked.tsv`
  (≥min-samples 영역; support 가 바뀌는 좌표에서 쪼개므로 `n_samples` 는 행 전체에서 성립; `bp_exact` = slop 0 공통 bp;
  `<sample>_bp` = 그 행과 겹치는 샘플별 패턴 bp; `block` = 쪼개기 전 영역). 공유가 없어도 헤더만 있는 표가 남음.
* 입력(hapstate BED)이 하나라도 없으면 출력 폴더를 건드리기 전에 중단.
* `sd_diff.py` 를 같은 `--out` 에 다시 돌리면 hapstate 가 새로 만들어지므로 이 결과도 다시 돌릴 것 (`shared_path/` 는 sd_diff.py 가 지우지 않으므로 옛 결과가 남아 있음에 주의).

## 6. 영역 특성 주석: `annotate_regions.py` (유전자 / 반복서열 / 추가 BED)
```bash
python annotate_regions.py --regions sd_diff_intra/shared_path/intra.<tag>/shared_path_ranked.tsv \
    --gff chm13v2.0_RefSeq_Liftoff_v5.2.gff3.gz --rmout CHM13.rmout.gz --genome $CS \
    --background sd_diff_intra/tables/intra.null_background.bed [--extra GIAB_SD=CHM13_segdups.bed] --out annot_intra
```
* `--regions` 는 BED 또는 chrom/start/end 열이 있는 TSV (`shared_path_ranked.tsv`, `diff/*.gained_strict.bed`, `shared/*.bed` 등 모두 가능).
* `<out>.regions.tsv` — 영역별: 겹치는 유전자(`genes`, `gene_biotypes`, `gene_overlap_bp`, `exon/cds_overlap_bp`; 없으면 가장 가까운 유전자와 거리),
  반복서열 비율 `repeat_frac`, 가장 많은 class `top_repeat_class`, class 별 bp `rep_<class>_bp`, 추가 BED 겹침 비율 `<NAME>_frac`.
* `<out>.summary.tsv` — 같은 지표를 **regions / background(SD 합집합) / genome** 세 집합에 대해 → "SD 일반보다 반복서열·특정 class 가 많은가" 비교.
  `--background` 는 sd_diff.py 가 남긴 `tables/<T>.null_background.bed` 를 쓰면 "SD 로 불린 적 있는 영역" 이 배경이 됨.
* `<out>.repeat_class.tsv` — 영역 × class 긴 형식 (class 끼리 겹칠 수 있어 합이 `repeat_frac` 보다 클 수 있음).
* `<out>.genes.tsv` — 영역 × 유전자 별 겹침 bp. `regions.tsv` 의 `gene_overlap_bp` 는 유전자 **합집합** 기준(영역 길이를 넘지 않음).
* 주의: `--share-slop` 을 쓴 ranked 행은 start–end 전체가 정확한 공유 영역이 아니므로 정확한 염기만 보려면 `ge2.bed` 를 `--regions` 로.
  summary 의 세 집합 비교는 비율 비교이고 유의성 검정은 없음.
* GIAB stratification (CHM13 용 `SegmentalDuplications`, `LowComplexity`, `Union/alldifficultregions` 등) 이나 censat/gap BED 는 `--extra NAME=path` 로.

## 7. 다음 단계 (gap / repeat)
`diff/*.gained.bed` 를 gap / RepeatMasker / centromere BED 와 `bedtools closest -d`, `regioneR::permTest` 로 비교.
