# Telomere analysis pipeline

A small, configurable pipeline for calling telomeres in genome assemblies with
[`seqtk telo`](https://github.com/lh3/seqtk), summarising them per chromosome,
and drawing a per-arm telomere-length distribution plot.

Sample grouping for the plot is configured in config.sh and config.py; edit the globs and grouping rules to fit your own data.

All paths and file names are variables, so you only edit configuration, never
the scripts themselves.

## Pipeline at a glance

| Step | Script | Input | Output |
|------|--------|-------|--------|
| 00 | `00_link.sh` | scaffold FASTAs + reference | `scaffoldFiles/` (symlinks) |
| 01 | `01_telomere.sh` | `scaffoldFiles/*.fa` | `telo_output/*.tel` |
| 02 | `02_merge.sh` | `telo_output/*.tel` | `tmp.csv` (+ `check_threshold`) |
| 03 | `03_pair.py` | `tmp.csv` | `telomere.csv` |
| 04 | `04_plot.py` | `telomere.csv` | `*.png`, `*.pdf` |
| 05 | `05_ratio.py` | `telomere.csv` | printed ratios |
| 06 | `06_summary.py` | `telomere_chr.csv` | `telomere_summary.csv` |

The combined CSV (`tmp.csv`) and paired CSV (`telomere.csv`) have columns:

```
sample, chromosome, arm(left/right), telomere_length, T2T_flag
```

## Requirements

- [`seqtk`](https://github.com/lh3/seqtk) with the `telo` subcommand (steps 00–01)
- Python 3.8+ with the packages in `requirements.txt`:

```bash
pip install -r requirements.txt
```

## Configuration

There are two configuration files:

- **`config.sh`** — variables for the shell steps (scaffold directory, reference
  path, working directories, telomere threshold, and the sample categories).
- **`config.py`** — defaults for the Python steps (file names, chromosome
  classes, and the plot grouping rules).

Every Python script also accepts command-line arguments, so you can override any
path at run time without editing `config.py` (e.g. `python 03_pair.py -i in.csv -o out.csv`).

### Defining sample categories (`config.sh`)

Categories are listed in the `CATEGORIES` array. Each pipe-delimited record is:

```
name | glob(s) | mode | arg1 | arg2 | arg3
```

- `name` — category label (logging only).
- `glob(s)` — one or more space-separated globs matched inside `telo_output/`.
- `mode` — how to derive the sample name written into the CSV:
  - `substring` — slice the basename (without `.tel`): `arg1`=start, `arg2`=length, `arg3`=suffix.
  - `hprc` — reference/HPRC naming: `arg1`=reference sample name, `arg2`=reference suffix to strip, `arg3`=scaffold suffix to strip (sample assemblies become `<prefix>.hap<n>`).

The defaults reproduce the original project:

```bash
CATEGORIES=(
  "HPRC_CHM13Y|C* H* N*|hprc|CHM13Y|.masked.tel|masked.scaffold.tel"
  "KPP|*.hifiasm.* *.hifiasm-hic.*|substring|0|12|"
  "KPPT2T|*.hifiasm-hic-ulk.*|substring|0|12|.T2T"
)
```

### Plot grouping (`config.py`)

`classify_group()` maps a sample name to a display group, `is_arrowhead()`
flags the highlighted subset, and `LEGEND` / `GROUP_STYLES` set labels and
colours:

- **black** group = HPRC + CHM13Y (names starting with `C`, `H`, `N`); the
  filled arrowhead marks **CHM13Y only** (names starting with `C`).
- **red** group = KPP + KPPT2T (`K…` names ending in `T`, `1`, `2`); the filled
  arrowhead marks **KPPT2T only** (`K…` names ending in `T`).

## Running

Edit `config.sh` (at least `DIR_SCAFFOLDS` and `REF`), then run everything:

```bash
bash run_all.sh
```

Or run the steps individually:

```bash
bash 00_link.sh
bash 01_telomere.sh        # needs seqtk; e.g. conda activate basicGenomics
bash 02_merge.sh
python 03_pair.py
python 04_plot.py
python 05_ratio.py
python 06_summary.py
```

## Note on `06_summary.py`

By default the summary reads `telomere_chr.csv`, a chromosome-only file kept
from the original workflow. If you do not maintain a separate file, point it at
the paired output instead:

```bash
python 06_summary.py --input telomere.csv
```

## Threshold check

After step 02, `check_threshold` lists the most extreme left/right telomere
start positions. Use it to confirm `THRESHOLD` (default 100) is splitting the
chromosome arms correctly, and adjust in `config.sh` if needed.
