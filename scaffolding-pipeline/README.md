# Scaffolding pipeline

A small, configurable pipeline that scaffolds genome assemblies against a
reference with [RagTag](https://github.com/malonge/RagTag) and collects the
results into a single directory. The scaffolded FASTAs it produces
(`scaffoldFiles/`) are ready to use as input for downstream analyses such as
telomere calling.

All paths and sample sources are variables, so you only edit configuration,
never the scripts themselves.

## Pipeline at a glance

| Step | Script | Input | Output |
|------|--------|-------|--------|
| 00 | `00_link.sh` | reference + contig FASTAs | `ctgFiles/`, `sampleList.txt` |
| 01 | `01_ragtag.sh` | `ctgFiles/*.fa` | `ragtag_output/`, `scaffoldFiles/` |

## Requirements

- [RagTag](https://github.com/malonge/RagTag) (`ragtag.py`)
- [seqkit](https://github.com/shenwei356/seqkit)
- [minimap2](https://github.com/lh3/minimap2) (used by RagTag as the aligner)

For example, with conda: `conda activate basicGenomics`.

## Configuration

All settings live in `config.sh`:

- `REF` — reference FASTA to scaffold against.
- `CTG_DIR`, `SAMPLE_LIST`, `RAGTAG_OUT`, `SCAFFOLD_DIR` — working directories
  and the sample list file.
- `FASTA_EXT` — extension of the input FASTAs (default `fa`).
- `THREADS`, `ALIGNER` — RagTag settings.
- `SAMPLE_SOURCES` — where to pull input contig FASTAs from.

### Defining sample sources (`config.sh`)

Sources are listed in the `SAMPLE_SOURCES` array. Each pipe-delimited record is:

```
name | directory | glob(s)
```

- `name` — label for the source (logging only).
- `directory` — directory that holds the contig FASTAs.
- `glob(s)` — one or more space-separated patterns selecting files to link.

Example:

```bash
SAMPLE_SOURCES=(
  "HPRC|/path/to/mask_fasta_HPRC/output_files|HG* NA*"
  "KPP|/path/to/mask_fasta_KPP/output_files|KPPD*"
  "HPRC_2|/path/to/mask_fasta_HPRC_2/output_files|NA*"
  "KPPT2T|/path/to/mask_fasta_KPPT2T/output_files|KPPD*"
)
```

## Running

Edit `config.sh` (at least `REF` and `SAMPLE_SOURCES`), then run everything:

```bash
bash run_all.sh
```

Or run the steps individually:

```bash
bash 00_link.sh
bash 01_ragtag.sh   # needs ragtag.py + seqkit; e.g. conda activate basicGenomics
```

## Output

The scaffolded assemblies are written to `scaffoldFiles/` as
`<sample>.scaffold.fa`. Point a downstream telomere-analysis pipeline (or any
other per-assembly analysis) at this directory.
