- Professor: Paul A. Gagniuc
- Faculty: Faculty of Engineering in Foreign Languages (FILS)
- University: UPB
- Subject: BioInformatics
- Student: Pavel Denis-Iulian

---

# PWM Motif Scanner (Lab 9)

A Python script that finds DNA motifs with a **Position Weight Matrix (PWM)**. It builds the PWM from a set of known motif examples, slides it along one or more DNA sequences, scores every window, and reports the best matches as a table, a CSV file and a chart.

## Files

| File | Description |
|------|-------------|
| `pwm_motif_scanner.py` | The scanner (single script, command-line interface) |
| `motifs.txt` | The 7 known motif examples from `bioinfo.docx` (one per line, 11 bases each) |
| `bioinfo.docx` | Lab material with the motif examples |

## Requirements

- Python 3.8 or newer
- `numpy`
- `matplotlib` (only needed for the chart; use `--no-plot` to run without it)

```bash
pip install numpy matplotlib
```

## How it works

The script follows the lab pipeline step by step:

1. **Count matrix:** count how many A, C, G and T appear at each position of the motif examples (4 × L matrix).
2. **Relative frequency matrix:** divide each count by the number of motifs. A zero count is replaced by `1e-9` (the lab value) so the logarithm stays finite.
3. **Log-likelihood matrix:** `ln(p / background)`, with background = 0.25 for each base. A positive value means the base is more likely in the motif than by chance.
4. **Scanning:** a window of motif length slides over the sequence. The score of a window is the sum of one log-likelihood cell per position (the cell for the base found at that position).
5. **Output:** the best windows are listed, all scores are saved to a CSV file, and the scores are drawn as a line chart with the DNA letters on the x axis.

With `--both-strands`, the reverse-complement PWM (columns reversed, A↔T and C↔G swapped) is also scanned, so motifs on the opposite strand are found too. Positions are always reported on the forward strand.

## Usage

```bash
# Lab example: sequence S with the built-in 7 motifs
python3 pwm_motif_scanner.py

# Same, but reading the motifs from a file
python3 pwm_motif_scanner.py --motifs motifs.txt

# Your own short sequence
python3 pwm_motif_scanner.py --motifs motifs.txt --seq AGTCAATGGCTAAGCCATTA

# A genome / chromosome / promoter set (FASTA, .gz allowed, multiple records allowed)
python3 pwm_motif_scanner.py --motifs motifs.txt --fasta genome.fa --both-strands --top 20

# Report every window with a score of at least 5, and open the interactive chart
python3 pwm_motif_scanner.py --fasta genome.fa.gz --threshold 5 --show
```

## Options

| Option | Description |
|--------|-------------|
| `-f`, `--fasta FILE` | FASTA file to scan (`.gz` and multi-record files are supported) |
| `-s`, `--seq SEQ` | Sequence typed on the command line (default: the lab sequence S) |
| `-m`, `--motifs FILE` | File with motif examples, one per line, all the same length (default: the 7 lab motifs). Lines starting with `#` or `>` are ignored |
| `--pseudocount X` | Value used instead of a zero count (default `1e-9`; try `0.5` or `1` for real data) |
| `--background A C G T` | Background probabilities (default `0.25 0.25 0.25 0.25`) |
| `--genome-background` | Use the base composition of the scanned sequence as background |
| `--both-strands` | Also scan the reverse complement |
| `-t`, `--threshold T` | Report every window with score ≥ T |
| `-n`, `--top N` | Number of best hits to report (default 10) |
| `-o`, `--out DIR` | Output folder (default `./output`) |
| `--excel-row N` | Spreadsheet row of the "A" line of the log-likelihood matrix, used for the printed formulas (default 12) |
| `--show` | Open an interactive chart window |
| `--no-plot` | Skip the chart |
| `--csv` | Write the per-window CSV even for genomes larger than 2 Mb |

## Output

- **Console:** the count, frequency and log-likelihood matrices, the best windows (score, strand, position, window, record). For short sequences (up to 200 bp) every window is printed as S1, S2, … together with its score and a spreadsheet-style formula.
- `output/<name>_scores.csv`: score of every window (`record, strand, position, window, score`). Windows containing N or other ambiguous bases have an empty score.
- `output/<name>_scores.png`: the chart.
  - Short sequences (up to 150 bp): one chart, every DNA letter on the x axis, every score labelled, best window highlighted.
  - Long sequences: an overview of the whole genome (maximum score per bin, top hits marked) plus a zoom on the best hit with the DNA letters under the line.

## Example

For the lab sequence `AGTCAATGGCTAAGCCATTA` and the 7 motifs in `motifs.txt`, the script scores 10 windows. The best one is:

```
     score  strand        pos  window       record
    3.3784    +             7  TGGCTAAGCCA  S
```

Scores are very negative for windows that contain a base never seen at that position in the examples (these hit the `1e-9` replacement, which gives a log-likelihood of about −21.3).

## Notes and limitations

- All motif examples must have the same length and contain only A, C, G and T.
- Positions are 1-based. In multi-record FASTA files the position is counted inside each record.
- Ambiguous bases (N, R, Y, …) in the scanned sequence make every window that touches them score as missing (NaN), so they never appear as hits.
- With only 7 motif examples, many matrix cells are zero. The lab value `1e-9` is used by default to match the expected answers; for real data a larger pseudocount such as `0.5` gives more reasonable scores.
