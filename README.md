# Revelio 🪄 — Lightweight Methylation-Context Predictor

<table>
  <tr>
    <td width="260" valign="top" style="padding-right:16px;">
      <img src="revelio.png"
           alt="Revelio — Lightweight Methylation-Context Predictor"
           width="240">
    </td>
    <td valign="top">
      <strong>Revelio</strong> (HP charm for revealing hidden things) quickly scans
      FASTA/FASTQ to identify cytosine contexts <strong>CG / CHG / CHH</strong> and assigns a
      <strong>sequence-based prior probability</strong> to each candidate site (either a simple
      heuristic or a user-provided logistic <strong>k-mer</strong> weight table). It’s designed for
      <strong>fast triage</strong> and <strong>candidate region ranking</strong> before heavier
      signal-level methylation callers.
      <br><br>
      <blockquote>⚠️ Revelio uses <strong>sequence context only</strong> (no raw signal). For
      signal-level calling, use jasmine (PacBio HiFi) or Remora/Dorado, Megalodon, DeepSignal-plant (ONT); <code>revelio call</code> can then place those per-read calls on a locus or haplotype.</blockquote>
    </td>
  </tr>
</table>



[![CI](https://github.com/yykaya/Revelio/actions/workflows/ci.yml/badge.svg)](https://github.com/yykaya/Revelio/actions/workflows/ci.yml)

**Status:** research prototype (v0.4.0) • **Developer:** Yasin Kaya, MPIPZ (ykaya@mpipz.mpg.de | yyasinkkaya@gmail.com) • **License:** MIT

---

## Features

- **Fast, portable, single binary.** Streams large genomes/reads in one pass.
- **Both strands.** Reports cytosines on the + and − strand (`--strand both|+|-`).
- **Window profiles.** `--window`/`--step` summarise a genome or locus into chunks: context counts per strand, GC, CpG o/e and mean prior per window. `--per-record` gives one such row per contig of an assembly.
- **Alignment-free methylation calls.** `revelio call` places the 5mC calls of HiFi/ONT reads (SAM `MM`/`ML` tags) on a locus or haplotype with k-mers only, with no aligner.
- **Context-aware priors.** Pick a quick **heuristic** or supply your own **logistic k-mer weights** with per-context intercepts.
- **FASTA/FASTQ auto-detection.** Handles multi-line FASTA and 4-line FASTQ.
- **Practical TSV output**: `seq_id, pos_1based, context, strand, kmer, prob`.
- **Works from stdin.** Pipe compressed input via `zcat`/`pigz -dc` (`-i -` or `-i /dev/stdin`).

---

## Build

### Prerequisites
- A C++17 compiler (GCC ≥ 8, Clang ≥ 7, or MSVC ≥ 2019).

### Linux / macOS
```bash
g++ -std=c++17 -O3 -march=native -o revelio revelio.cpp
# or
clang++ -std=c++17 -O3 -march=native -o revelio revelio.cpp
```

### Windows (MSVC x64 Native Tools)
```bat
cl /std:c++17 /O2 /EHsc revelio.cpp /Fe:revelio.exe
```

### Makefile
```bash
make                # release build (-O3 -march=native)
make test           # regression tests
make debug          # build with address/UB sanitizers
make install        # to /usr/local/bin; override with PREFIX=
```

---

## Quick Start

Heuristic priors (no model):
```bash
./revelio -i genome.fa --heuristic > calls.tsv
```

FASTQ with a logistic weights table and 7-mer context:
```bash
./revelio -i reads.fq --model weights.tsv -k 7 --header --out calls.tsv
```

Filter by context (only CG and CHG):
```bash
./revelio -i genome.fa --heuristic --contexts CG,CHG > calls.tsv
```

Stream a gzipped FASTA:
```bash
zcat genome.fa.gz | ./revelio -i - --heuristic > calls.tsv
```

---

## Example

[`examples/col0_chr1_3631-4630.fa`](examples/) is 1 kb of the *Arabidopsis thaliana* Col-0 reference (TAIR10 Chr1:3,631–4,630, the 5' end of AT1G01010 / NAC001). Run it with the starter weights:

```bash
./revelio -i examples/col0_chr1_3631-4630.fa --model weights.tsv --header \
    -o examples/col0_chr1_3631-4630.model.tsv
python3 docs/make_example_figure.py   # redraws docs/example_sites.png (needs matplotlib >= 3.6)
```

![Revelio example: cytosine contexts on both strands and per-site prior probabilities](docs/example_sites.png)

**a.** A 36-bp stretch of the region. Revelio reads the top strand 5'→3' and the bottom strand 5'→3' as well (right to left here). Each highlighted base is a cytosine that Revelio reports, coloured by context. A CG is symmetric, so its C sits on both strands (positions 43/44 and 67/68). CHG and CHH sites are strand-specific. The CAG at 53 and the CTG at 55 are mirror images of each other.

**b.** Every reported site in the 1-kb region. + strand sites point up and − strand sites point down, and the stem height is the prior probability. The bundled `weights.tsv` is illustrative, so most k-mers are not in the table and score the intercept of their context (`BIAS_CG` ≈ 0.73, `BIAS_CHG` ≈ 0.38, `BIAS_CHH` ≈ 0.18). The few k-mers that are in the table stand out above that level. The region has 402 sites, 223 of them on the − strand, all of which a forward-only scan would miss. Coordinates in `seq_id` = `Chr1:3631-4630` are relative to the region (position 1 = Chr1:3,631).

---

## Usage
```text
revelio 0.4.0 — lightweight methylation context predictor
Usage:
  revelio -i <input.fa|fq|-> [--fasta|--fastq] [-k 5]
          [--heuristic | --model weights.tsv]
          [--contexts CG,CHG,CHH] [--strand both] [--header] [--out output.tsv]

Options:
  -i, --input <path>      Input FASTA/FASTQ; '-' or /dev/stdin reads stdin
      --fasta             Force FASTA (auto-detected by default)
      --fastq             Force FASTQ
  -k, --kmer <odd>        Centered k-mer size (default: 5; odd, >= 3)
      --heuristic         Use built-in heuristic priors (no weights table)
      --model <tsv>       Use logistic weights table
      --contexts <list>   Comma-separated subset (CG,CHG,CHH); default: all
      --strand <s>        both | + | - (default: both)
      --window <bp>       Write one profile row per window instead of one row per site
      --step <bp>         Window step (default: --window; --window must be a multiple)
      --per-record        Write one profile row per record (e.g. per contig of an assembly)
      --header            Print header line in TSV output
  -o, --out <path>        Write to file (default: stdout)
  -h, --help              Show help and exit
      --version           Show version and exit

Output columns (TSV): seq_id  pos_1based  context  strand  kmer  prob
With --window/--per-record: seq_id  start  end  n_acgt  gc  cpg_oe  CG_plus  CG_minus
                            CHG_plus  CHG_minus  CHH_plus  CHH_minus  p_CG  p_CHG  p_CHH

Subcommands:
  revelio call ...        Alignment-free 5mC calls from MM/ML-tagged reads (see revelio call --help)

Examples:
  revelio -i genome.fa --heuristic > calls.tsv
  zcat genome.fa.gz | revelio -i - --heuristic > calls.tsv
  revelio -i reads.fq --fastq --model weights.tsv -k 7 --header --out calls.tsv
  revelio -i genome.fa --heuristic --window 10000 --header > profile.tsv
  revelio -i assembly.fa --heuristic --per-record --header > contigs.tsv
```

**Output columns (TSV)**  
`seq_id  pos_1based  context  strand  kmer  prob`  
`seq_id` is the header text up to the first whitespace. Invalid options or inputs exit with a non-zero status.

Example (from [`examples/`](examples/)):
```text
Chr1:3631-4630  43      CG      +       ATCGG   0.731059
Chr1:3631-4630  44      CG      -       TCCGA   0.731059
Chr1:3631-4630  118     CG      -       ACCGT   0.937027
```

> Note: a minus-strand site is reported at the + strand coordinate of its **G** (the C on the reverse strand), and its `kmer` and context are read 5'→3' on the minus strand. A CG dinucleotide therefore gives two rows (C at `pos`, `+`; G at `pos+1`, `-`). Use `--strand +` for the v0.1 forward-only behaviour.

---

## Window profiles (`--window`)

For a quick, alignment-free scan of a genome or locus, `--window <bp>` writes one row per window instead of one row per site. `--step <bp>` makes windows overlap (`--window` must be a multiple of `--step`). The usual `--contexts`, `--strand`, `-k` and `--heuristic`/`--model` options apply. The site counts always equal the per-site rows of the same command.

```bash
./revelio -i examples/col0_chr1_3631-4630.fa --model weights.tsv --window 200 --header
```

```text
seq_id          start  end   n_acgt  gc      cpg_oe  CG_plus  CG_minus  CHG_plus  CHG_minus  CHH_plus  CHH_minus  p_CG      p_CHG     p_CHH
Chr1:3631-4630  0      200   200     0.4350  1.5135  14       14        7         8          16        28         0.754237  0.377541  0.185485
Chr1:3631-4630  200    400   200     0.4000  1.2788  10       10        8         6          16        30         0.754216  0.413342  0.182426
Chr1:3631-4630  400    600   200     0.4450  0.6494  6        6         8         9          19        41         0.748223  0.407024  0.183547
Chr1:3631-4630  600    800   200     0.3100  0.4167  2        2         6         6          22        24         0.731059  0.436800  0.187676
Chr1:3631-4630  800    1000  200     0.4200  0.3419  3        3         9         9          33        27         0.770500  0.404097  0.185846
```

| Column | Description |
|---|---|
| `start`, `end` | window, BED convention (0-based, half-open); the last window of a sequence can be shorter |
| `n_acgt`, `gc` | called (non-N) bases and their GC fraction |
| `cpg_oe` | CpG observed/expected = n(CG)·n_acgt / (n(C)·n(G)) (Gardiner-Garden & Frommer 1987); `NA` without C or G |
| `CG_plus` … `CHH_minus` | site counts per context and strand |
| `p_CG`, `p_CHG`, `p_CHH` | mean prior per context; `NA` when the window has no such site |

**Assemblies.** `--per-record` writes the same columns with one row per record, i.e. per contig or chromosome (`start` = 0, `end` = record length). This gives a quick per-contig summary for QC or for comparing assemblies. `end` − `n_acgt` is the number of N bases.

```bash
./revelio -i assembly.fa --heuristic --per-record --header > contigs.tsv
```

CpG o/e is a sequence-level footprint of methylation history: methylated CpGs mutate to TpG through deamination, so long-term CG methylation depletes CpG. In the example, o/e is high at the 5' end of AT1G01010 (CpG-rich promoter/TSS) and drops to ~0.34 further into the region. Like the per-site priors, it describes the sequence and not the methylation state of a sample.

---

## Alignment-free methylation calls (`revelio call`)

The priors above describe the **sequence**. To see whether a site is actually methylated in a sample, `revelio call` uses long reads that carry per-read 5mC calls: PacBio HiFi (jasmine) or ONT (Dorado), as SAM `MM`/`ML` tags. It places those calls on a reference with k-mers only. `POS`/`CIGAR` are never read, so unaligned BAMs work too.

```bash
samtools view reads.bam | ./revelio call -r locus.fa --header > calls.tsv
samtools view -F 0x900 unaligned.bam | ./revelio call -r my_haplotype.fa --min-cov 4 > calls.tsv
```

How a call is placed:

1. **Index.** Every k-mer (`-k`, default 21) of the reference is indexed on both strands; unique ones become anchors.
2. **Chain.** A read's anchors are chained collinearly: runs of equal diagonal, joined by DP. A read that crosses an inversion relative to the reference gets one chain per orientation. Small off-chain runs, such as a paralogue-specific k-mer carried over by gene conversion, are dropped.
3. **Place.** Each call goes to the position predicted by its nearest chain anchor (within `--max-dist`), snapped to the matching base within ±3 bp. It counts as `n_direct` when the k-mer centred on the call is itself unique and agrees with the chain, and as `n_chained` otherwise.
4. **Pool.** CpGs combine both strands at the + strand C (`strand` = `.`, like pb-CpG-tools; `--no-combine` keeps them apart). CHG/CHH sites, from all-context ONT models, stay strand-specific.

| Column | Description |
|---|---|
| `seq_id`, `pos_1based` | reference record and the + strand coordinate of the C (of the G for `-` sites) |
| `context`, `strand` | CG / CHG / CHH from the reference; `.` = CpG with strands pooled |
| `mod`, `tot`, `pct` | calls with probability ≥ 0.5, all calls, and 100·mod/tot |
| `mean_prob` | mean per-read 5mC probability |
| `n_direct`, `n_chained` | how the calls were placed (see above) |

**Use it on a locus, a haplotype or a small genome.** The index holds every k-mer of `-r` in memory. Because any sequence can be the reference, you can anchor reads to the sample's **own haplotype** or assembly. Sites inside SVs or TE insertions that are missing from the standard reference then get calls too.

**Validation.** On PacBio HiFi data (9 samples, one ~55 kb plant locus), the per-site methylation agreed with an aligned pb-CpG-tools pileup at r = 0.92–0.97 per sample. Coverage per site was the same (median ratio 0.98–1.01). Recall was ~94% of the aligned sites in unique sequence and lower in a near-identical inverted paralogue pair, where only ~20% of CpGs have a unique 21-mer even in the reference. The test suite checks placement against a synthetic data set with known truth: an inverted 99.4%-identical repeat, both strands, unaligned and reverse-complemented records, and sequencing errors (`tests/make_call_fixture.py`).

`--stats` writes how many reads and calls were placed, skipped (secondary/supplementary records, hard clips, `MN` mismatches) or left unplaced.

---

## Modes

### Heuristic mode (`--heuristic`)
A fixed prior per **context class** that follows the usual plant ordering: CG 0.85, CHG 0.55, CHH 0.25. The k-mer is not used. Intended for **fast ranking**, not calibrated probabilities.

### Logistic weights mode (`--model weights.tsv`)
Loads a user-provided **(context, k-mer) → weight** mapping and computes:
```
p = sigmoid( BIAS + BIAS_<context> + weight(context, kmer) )
sigmoid(x) = 1 / (1 + e^(-x))
```
- `-k` must be **odd** (e.g., 5, 7, 9) and the k-mer is centered on the cytosine.
- Missing terms count as 0: a `(context,kmer)` pair absent from the table scores `sigmoid(BIAS + BIAS_<context>)` (0.5 when neither row is given).
- Minus-strand sites are looked up with their minus-strand k-mer, so one table serves both strands.
- The table is validated on load: unknown contexts, non-ACGT k-mers, mixed k-mer lengths, or a k-mer length different from `-k` are errors.
- `--heuristic` and `--model` are mutually exclusive; an unreadable `--model` is an error (no silent fallback).

---

## Weights Table Format

A simple **TSV without header**:

```text
# optional global bias row
BIAS      0.0

# optional per-context intercepts
BIAS_CG   1.0
BIAS_CHG  -0.5
BIAS_CHH  -1.5

# context  kmer       weight
CG       AACGT       2.25
CHG      TTCAG       1.10
CHH      TACCA       0.30
```

Guidelines:
- `context ∈ {CG, CHG, CHH}`
- `kmer` length must equal `-k`, be DNA (A/C/G/T), and have the cytosine in the middle.
- Use **`BIAS`** to shift all logits up/down (a global intercept).
- Use **`BIAS_CG` / `BIAS_CHG` / `BIAS_CHH`** to give each context its own intercept, so unlisted k-mers keep the expected CG > CHG > CHH ordering. These rows need Revelio ≥ 0.2.0: older versions silently read them as the global `BIAS` (see [CHANGELOG](CHANGELOG.md)).
- The bundled [`weights.tsv`](weights.tsv) holds **illustrative** values for k = 5, not weights trained on methylation data.

---

## Input Notes

- **FASTA**: multi-line sequences supported; Windows (CRLF) line endings are handled.
- **FASTQ**: 4-line records, qualities ignored (sequence only).
- **Compression**: not handled internally—use shell pipes (`zcat | revelio -i /dev/stdin`).

---

## Output Schema (TSV)

| Column       | Description                                        |
|--------------|----------------------------------------------------|
| `seq_id`     | FASTA/FASTQ record identifier                      |
| `pos_1based` | 1-based + strand coordinate of the cytosine (for `-` sites, the G on the + strand) |
| `context`    | One of `CG`, `CHG`, `CHH`                          |
| `strand`     | `+` or `-` (strand of the cytosine)                |
| `kmer`       | Centered k-mer read 5'→3' on the C's strand (odd `-k`, C is the center) |
| `prob`       | Heuristic/logistic probability in **[0,1]**        |

---

## Performance Tips

- Compile with `-O3 -march=native` on a recent compiler.
- Prefer smaller odd `-k` (5 or 7) for speed; larger `k` can improve specificity but increases table size and cache pressure.
- Stream from disk or stdin. Records are processed one at a time, so peak memory is about the size of the largest sequence (e.g. one chromosome).
- `revelio call` is different: it indexes the whole `-r` reference, at about 190 bytes per base (~1.9 GB for 10 Mb). Keep `-r` to a locus, haplotype or small genome, and split larger targets by region.

---

## How Revelio fits in your pipeline

- Use Revelio to **pre-rank** CG/CHG/CHH sites or **flag hotspots** before signal-level callers.
- For **measured methylation**, call 5mC with **jasmine** (PacBio HiFi) or **Dorado/Remora** (ONT). Then either align and pile up as usual, or run `revelio call` on the modBAM to place the calls on a locus or the sample's own haplotype without an aligner.
- Compare `revelio call` output with the priors or window profiles of the same reference to see where the sequence-based expectation and the observed methylation differ.

---

## Roadmap

- Merge the two C's of a CpG into one row in the prior and window modes (`revelio call` already pools them)
- Optional BED/BEDMethyl output
- Native gzip input
- Pluggable k-mer featurizers (e.g., degeneracy, repeats)

---

## License

MIT. See [https://github.com/yykaya/Revelio/blob/main/LICENSE](LICENSE).

---

## Acknowledgements

Thanks to the plant epigenetics community for foundational work on CG/CHG/CHH methylation and to the ONT ecosystem for practical modified-base pipelines that complement Revelio.
