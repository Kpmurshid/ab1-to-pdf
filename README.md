# ab1-to-pdf

Convert ABI Sanger `.ab1` sequencing files to publication-quality PDF reports with full chromatograms.

![Python](https://img.shields.io/badge/python-3.8%2B-blue)
![License](https://img.shields.io/badge/license-MIT-green)

---

## Features

- **ABI-style chromatogram traces** — G (black), A (green), T (red), C (blue) on a white background
- **Quality-scored base-call squares** — four visual tiers based on Phred score (Q < 13 / 13–19 / 20–29 / ≥ 30)
- **Per-base Phred scores** rendered above each base call
- **Run metadata** — instrument, dye set, polymer, mobility file, run timing, software versions
- **Sequence statistics** — Q20/Q30 counts, GC%, average Phred, signal-to-noise ratios, clear range
- **Colour-coded called sequence** with position numbers (80 bases / line)
- **Quality score profile bar** (colour-coded green / amber / red)
- **Batch processing** — convert a whole folder of `.ab1` files in one command
- **PDF merging** — combine all individual reports into a single file

---

## Example output

```
┌─────────────────────────────────────────────────────────────┐
│  Sanger Sequencing Report            Generated: 01 Jan 2025 │
├─────────────────────────────────────────────────────────────┤
│ File: sample.ab1   Sample: MySample   764 bases in 9000 scans│
│ Signal  G:312  A:287  T:299  C:304                          │
├──────────────────────┬──────────────────────────────────────┤
│ Sample Name  …       │ Total Bases   764 bp                 │
│ Instrument   …       │ GC Content    52.2 %                 │
│ Dye Set      …       │ Avg Phred     48.3                   │
│ Run Start    …       │ Q30 Bases     712 (93.2 %)           │
├──────────────────────┴──────────────────────────────────────┤
│ Quality Score Profile  [▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓▓░░▓▓▓▓▓▓▓▓▓▓▓▓▓] │
├─────────────────────────────────────────────────────────────┤
│ Chromatogram                                                 │
│  [ABI-style trace with Q-coloured base-call squares]         │
├─────────────────────────────────────────────────────────────┤
│ Called Sequence                                              │
│      1  ATGCGTAACC TTGCAAATGC …                             │
└─────────────────────────────────────────────────────────────┘
```

---

## Installation

```bash
pip install biopython reportlab pypdf Pillow
```

| Package       | Purpose                              |
|---------------|--------------------------------------|
| `biopython`   | Parse `.ab1` files via `SeqIO`       |
| `reportlab`   | Build the PDF document               |
| `pypdf`       | Merge multiple PDFs (`--merge`)      |
| `Pillow`      | Render chromatogram images           |

> **Note:** Pillow is optional. Without it, all other report sections are generated normally; only the chromatogram panels are skipped.

---

## Usage

### Single file

```bash
python ab1_to_pdf.py sample.ab1
```

### Whole folder (one PDF per file)

```bash
python ab1_to_pdf.py /path/to/run/
```

### Specify output directory

```bash
python ab1_to_pdf.py /path/to/run/ --output ./reports/
```

### Merge all reports into one PDF

```bash
python ab1_to_pdf.py /path/to/run/ --merge
python ab1_to_pdf.py /path/to/run/ --merge --output combined_run.pdf
```

### Adjust bases per chromatogram row

```bash
python ab1_to_pdf.py sample.ab1 --bases-per-row 80
```

### Full options

```
usage: ab1_to_pdf [-h] [--output PATH] [--merge] [--bases-per-row N] SOURCE

positional arguments:
  SOURCE                Path to a .ab1 file or directory containing .ab1 files

options:
  -h, --help            show this help message and exit
  --output, -o PATH     Output directory (or merged PDF path with --merge)
  --merge, -m           Merge all PDFs into a single file
  --bases-per-row, -b N Number of bases per chromatogram row (default: 64)
```

---

## AB1 tags read

| Tag(s)              | Field               |
|---------------------|---------------------|
| `SMPL1`             | Sample name         |
| `RunN1`, `RNAM1`    | Run name            |
| `TUBE1`             | Well ID             |
| `CTID1`, `CTNM1`    | Container/plate     |
| `LANE1`             | Lane number         |
| `MCHN1`, `MODL1`, `HCFG3` | Instrument   |
| `DySN1`, `DYES1`    | Dye set             |
| `GTyp1`, `POLY1`    | Polymer             |
| `PDMF1`, `PDMF2`    | Mobility file       |
| `SVER1`, `SVER2`    | SW / basecaller version |
| `RUND1/2`, `RUNT1/2`| Run start / stop   |
| `DATA9–12`          | Raw trace data (G/A/T/C) |
| `PLOC1`, `PLOC2`    | Peak locations      |
| `PCON2`             | Phred quality scores |
| `S/N%1`             | Signal-to-noise ratios |
| `SPAC1`, `SPAC3`    | Peak spacing        |
| `CLRG1`, `CLRG2`    | Clear range         |
| `CMNT1`             | Comment             |

Tags that are absent from a file are silently omitted from the report (no "N/A" clutter for missing optional fields).

---

## Chromatogram quality tiers

| Phred score | Base-call square style          |
|-------------|---------------------------------|
| Q < 13      | Coloured letter, no box         |
| Q 13–19     | Light outline box               |
| Q 20–29     | Medium-grey filled box          |
| Q ≥ 30      | Solid-colour box, white letter  |

Phred scores are also colour-coded above each base: **red** (Q < 20), **amber** (Q 20–29), **green** (Q ≥ 30).

---

## Requirements

- Python 3.8+
- biopython ≥ 1.79
- reportlab ≥ 3.6
- pypdf ≥ 3.0
- Pillow ≥ 9.0 *(optional, for chromatograms)*

---

## License

MIT — see [LICENSE](LICENSE).
