# Genome ORF Finder

A small, dependency-free Python implementation of a **prokaryotic gene prediction algorithm**. It scans a bacterial genome for **open reading frames (ORFs)** — stretches that begin with a start codon, end with an in-frame stop codon, and are long enough to encode a protein — then benchmarks its predictions against **GLIMMER 3**, a standard microbial gene finder.

The included dataset is the complete chromosome of *Bacillus anthracis* str. Ames (`NC_003997.3`). The script runs two experiments — start codons `ATG` only, and `ATG + TTG` — and reports sensitivity, precision and F-score at the start-codon, stop-codon and nucleotide levels.

![How the ORF finder works](docs/pipeline.png)

---

## Biological background

- DNA is read as triplets of bases called **codons**.
- **Start codons** (`ATG`, and in bacteria also `TTG`/`GTG`) mark where translation begins.
- **Stop codons** (`TAA`, `TAG`, `TGA`) mark where translation ends.
- An **open reading frame (ORF)** is the sequence from a start codon to the next in-frame stop codon. A reading frame is one of three possible offsets (`+1`, `+2`, `+3`) in a given direction.
- This project searches the **forward strand only** and keeps ORFs of at least **300 bp** (≈ 100 amino acids), a common minimum gene length for bacteria.

---

## Repository contents

| File | Description |
| --- | --- |
| `project.py` | The algorithm: FASTA reader, ORF finder, GLIMMER parser, evaluation metrics and report |
| `NC_003997.txt` | Genome sequence in FASTA format — *Bacillus anthracis* str. Ames chromosome, NCBI accession `NC_003997.3` (5,227,293 bp) |
| `NC_003997.GLIMMER3.txt` | Reference gene predictions from GLIMMER 3 (5,581 genes genome-wide) |
| `prediction.ATG.txt` | ORF predictions produced by this algorithm using `ATG` as the only start codon |
| `prediction.XTG.txt` | ORF predictions using `ATG` and `TTG` as start codons |

---

## Quick start

**Requirements:** Python 3 (standard library only — no third-party packages).

```bash
# from the project folder
python3 project.py
```

The script reads the genome and reference files from the current directory, **overwrites** `prediction.ATG.txt` and `prediction.XTG.txt`, and prints the evaluation tables to the terminal. It runs in well under a second.

---

## How the algorithm works

1. **Load the sequence** (`readfile`)
   - Reads the first `maxGenomeLength` characters of the FASTA file (`50,000` in this project — the script's analysis window).
   - Skips the header line (`>...`), strips newlines and joins the remaining lines into one uppercase DNA string.
   - Because the header and line breaks count toward the 50,000 characters, the parsed sequence is **49,210 bases** — roughly the first 49.2 kb of the chromosome.

2. **Find the next start codon** (`find_start_codon`)
   - Scans forward one base at a time from the current position and returns the index of the first triplet in the allowed start-codon list, or `-1` if none remains.

3. **Find the in-frame stop codon** (`find_stop_codon`)
   - Starting three bases after the start codon, advances in steps of **3** (same reading frame) until it hits `TAA`, `TAG` or `TGA`.
   - Returns the index of the **first base** of that stop codon, or `-1`.

4. **Build and filter the ORF** (`find_orf`, `is_valid_orf`, `run_experiment`)
   - An ORF is the pair `(start, stop)`.
   - If `stop - start >= 300` bp, the ORF is kept and the scan resumes at `stop + 1` (so nested genes inside a kept ORF are not reported).
   - If the ORF is too short, the scan resumes at `start + 1` to look for the next start codon.
   - Each kept ORF is written as one comma-separated line (see below).

5. **Run the two experiments**
   - `ATG`: start codons `['ATG']`
   - `XTG`: start codons `['ATG', 'TTG']`

6. **Evaluate against GLIMMER 3** (`refXtract`, `testXtract`, `Performance`)
   - Reference genes are read from `NC_003997.GLIMMER3.txt` (whitespace-separated columns: ID, start, stop, strand/frame, score).
   - Only GLIMMER genes with both coordinates `<= 50,000` are used: **43 genes** (36 forward-strand, 7 reverse-strand).
   - Predictions are converted from the script's 0-based start and stop-codon-start index to **1-based inclusive coordinates** by adding `+1` to the start and `+3` to the stop, matching GLIMMER's coordinate convention (stop codon included).
   - A predicted start/stop is a **true positive** when it equals a GLIMMER start/stop exactly.

---

## Output format

Each prediction file has one line per kept ORF:

```text
orf00012,00733,01744,2,0.0
```

| Field | Meaning |
| --- | --- |
| `orf00012` | ORF ID (sequential count of valid ORFs examined, zero-padded to 5 digits) |
| `00733` | Start position — **0-based** index of the first base of the start codon |
| `01744` | Stop position — **0-based** index of the first base of the stop codon |
| `2` | Reading frame, `start % 3 + 1` (`+1`, `+2` or `+3`), matching GLIMMER's frame numbering |
| `0.0` | Placeholder score (reserved for a future gene score) |

Each run produces **29 kept ORFs** in the 50 kb window: 29 with `ATG` alone and 29 with `ATG + TTG`. Allowing `TTG` shifts 9 of the 29 ORFs to an earlier upstream start (extending them at the 5′ end) without changing how many are kept.

---

## Results

Actual output of `python3 project.py`:

```text
ATG Start : TF= 17 FN= 26 FP= 12
ATG Stop : TF= 29 FN= 14 FP= 0
XTG Start : TF= 18 FN= 25 FP= 11
XTG Stop : TF= 29 FN= 14 FP= 0
ATG Nucleo : TF= 27406 FN= 2061535 FP= 202
XTG Nucleo : TF= 28545 FN= 2060396 FP= 398
                      START                       STOP                     Nucleotide
                 Sn       Sp       Fs       Sn       Sp       Fs       Sn       Sp       Fs
ATG            0.40     0.59     0.47     0.67     1.00     0.81     0.01     0.99     0.03
ATG + TTG      0.42     0.62     0.50     0.67     1.00     0.81     0.01     0.99     0.03
```

![ORF finder vs. GLIMMER 3 results](docs/results.png)

### Metric definitions

With true positives `TF`, false negatives `FN` (in GLIMMER but not predicted) and false positives `FP` (predicted but not in GLIMMER):

```text
Sn (sensitivity) = TF / (TF + FN)
Sp (precision)   = TF / (TF + FP)        # labelled Sp in the code, but it is precision
Fs (F-score)     = 2 * Sn * Sp / (Sn + Sp)
```

### What the numbers mean

- **Stop codons are very accurate** — every one of the 29 predicted stops matches a GLIMMER gene's stop (`Sn = 0.67`, `Sp = 1.00`, `Fs = 0.81`). The 14 missed stops are the 7 reverse-strand genes plus forward-strand genes not captured by the simple "first start codon" rule.
- **Start codons are harder** — only 17 (`ATG`) or 18 (`ATG + TTG`) of the 43 GLIMMER starts are matched exactly. A naive scan picks the **first in-frame start codon**, which is often upstream of the start GLIMMER chose, so the ORF is real but its start coordinate is too early.
- **Adding `TTG` helps slightly** — start sensitivity rises from `0.40` to `0.42` and the F-score from `0.47` to `0.50`.
- **Nucleotide-level scores look low for a scope reason** — `refXtractNucleo` counts every base of **all 5,581 GLIMMER genes genome-wide**, while predictions cover only the first ~50 kb, so the sensitivity denominator is the whole chromosome (~2.09 million coding bases) versus ~27–29 thousand overlapping bases. The nucleotide comparison also does not apply the `+1/+3` coordinate conversion used for start/stop scoring, so a few boundary bases show up as false positives.

---

## Project structure

```text
Genome-Sequence-Algorithm/
├── project.py                 # ORF finder, GLIMMER parser, metrics, report
├── NC_003997.txt              # Bacillus anthracis str. Ames genome (FASTA)
├── NC_003997.GLIMMER3.txt     # GLIMMER 3 reference gene predictions
├── prediction.ATG.txt         # Output: ATG-only experiment
├── prediction.XTG.txt         # Output: ATG + TTG experiment
├── docs/
│   ├── pipeline.png           # Algorithm flow diagram
│   └── results.png            # Benchmark results chart
└── README.md
```

### Key functions in `project.py`

| Function | Purpose |
| --- | --- |
| `readfile(filename, maxGenomeLength)` | Read FASTA, drop the header, return one sequence string |
| `find_start_codon(genome, start_pos, start_codons)` | First start codon at or after `start_pos` |
| `find_stop_codon(genome, start_pos)` | First in-frame stop codon at or after `start_pos` |
| `find_orf(genome, start_pos, start_codons)` | Pair `(start, stop)` for the next ORF |
| `is_valid_orf(orf)` | True when both coordinates were found |
| `run_experiment(xp_name, start_codons)` | Scan the genome and write `prediction.<name>.txt` |
| `refXtract` / `testXtract` | Extract reference / predicted start and stop positions in matching coordinates |
| `refXtractNucleo` / `testXtractNucleo` | Extract nucleotide positions covered by genes / predictions |
| `Performance(ref, test, name)` | Compute and print `TF`, `FN`, `FP`, `Sn`, `Sp`, `Fs` |
| `table(...)` | Print one formatted results row |

---

## Notes & limitations

- **First-start heuristic:** choosing the first in-frame start codon tends to predict starts too far upstream; GLIMMER uses coding-potential models and ribosome-binding-site signals to pick the true start.
- **Forward strand only:** reverse-complement genes are ignored, which accounts for most of the 14 missed stops.
- **Fixed window:** only the first 50,000 characters of the FASTA are read (49,210 bases), not the full 5.2 Mb chromosome. Change the `maxGenomeLength` argument at the bottom of `project.py` to analyze more.
- **Minimum length:** ORFs shorter than 300 bp are discarded; overlapping genes inside a kept ORF are skipped by advancing to `stop + 1`.
- **Coordinate offset in nucleotide scoring:** see the note under *Results*.
- **Overwrites output:** running `project.py` regenerates `prediction.ATG.txt` and `prediction.XTG.txt` in place.

## Possible next steps

- Search both strands by also scanning the reverse complement.
- Replace the first-start heuristic with a score based on start-codon type, ribosome-binding site (Shine–Dalgarno) motif and codon usage.
- Restrict the nucleotide evaluation to the same 50 kb window and use consistent coordinates.
- Compare against GLIMMER's own score column and add a precision–recall curve over ORF length thresholds.

---

## Data source

- **Genome:** *Bacillus anthracis* str. Ames chromosome, complete genome — NCBI RefSeq `NC_003997.3` (FASTA file `NC_003997.txt`).
- **Reference predictions:** GLIMMER 3 output (`NC_003997.GLIMMER3.txt`).
