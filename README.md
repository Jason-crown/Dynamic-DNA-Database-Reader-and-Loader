# dnadb: a DNA sequence toolkit in C

`dnadb` is a small, dependency-free command-line tool for exploring DNA sequence
databases. It reads CSV or FASTA files and provides sequence statistics, motif
search, k-mer counting, translation, and pairwise alignment (Needleman-Wunsch
and Smith-Waterman).

It started as a CIS*1300 assignment (a dynamic array of DNA records with
add/delete) and grew into a modular toolkit.

## Build

Requires a C99 compiler and `make`.

```sh
make          # builds ./dnadb
make test     # builds and runs the unit tests
make sanitize # tests under AddressSanitizer + UBSan (Linux/macOS)
```

## Usage

```
dnadb <file> <command> [args...]
```

The file format is detected automatically: a file whose first non-blank
character is `>` is FASTA, anything else is CSV (`id,classification,sequence`).
Sequences are stored in upper case.

| Command | Description |
|---|---|
| `stats` | Record count, length and GC summary, per-classification table |
| `list [class]` | List records with length and GC% |
| `show <id>` | Base composition, GC%, and the full sequence |
| `validate` | Report sequences containing characters other than A/C/G/T/N |
| `revcomp <id>` | Reverse complement (IUPAC-aware) |
| `transcribe <id>` | DNA → RNA |
| `translate <id> [frame]` | Protein translation, frames 1–3 and −1 to −3 (reverse strand) |
| `motif <pattern>` | Find every occurrence, including overlaps; IUPAC codes allowed (e.g. `GRAWYC`, `TATAWAW`) |
| `kmers <k> [top]` | Most frequent k-mers across the database (k ≤ 12) |
| `align <id1> <id2> [--local] [--match N] [--mismatch N] [--gap N]` | Global or local pairwise alignment |
| `add <id> <class> <seq>` | Add a record and save the file |
| `delete <id>` | Delete a record and save the file |
| `convert <out.csv\|out.fa>` | Write the database in another format |

### Examples

```console
$ ./dnadb dna_db.csv stats
Records:          199
Total bases:      8303
Average length:   41.72
Longest:          ID050 (2082 bp)
...
Classification       Records    Avg len  Mean GC
Mammal                    25       47.9    46.3%
Reptile                   23      188.7    39.0%
...

$ ./dnadb dna_db.csv kmers 4 3
Top 3 4-mers (of 7706 counted):
  ATAT     1228  (15.94%)
  TATA     1223  (15.87%)
  AGAG      975  (12.65%)

$ ./dnadb dna_db.csv align ID001 ID004
Global (Needleman-Wunsch) alignment of ID001 (12 bp) vs ID004 (12 bp)
Score: 0   Length: 14   Identity: 9/14 (64.3%)   Gaps: 4

ID001          1 ACGTACGTACG--T 12
                 ||| ||| |||  .
ID004          1 ACG-ACG-ACGACG 12
```

## Project layout

```
src/
  dnadb.c/.h   record array: load/save CSV, find, add, delete, summary stats
  fasta.c/.h   FASTA reader (multi-line, comments) and writer (line wrapping)
  seq.c/.h     base counts, GC, reverse complement, translation, IUPAC motifs, k-mers
  align.c/.h   Needleman-Wunsch / Smith-Waterman with traceback
  util.c/.h    unbounded line reader and string helpers
  main.c       command-line interface
tests/
  test_dnadb.c unit tests (`make test`)
dna_db.csv     sample database (199 records)
```

## Implementation notes

- **No line-length limits.** Lines are read into a growing buffer, so long
  sequences and long FASTA records load correctly.
- **Amortised O(1) loading.** The record array doubles in size while a file is
  loaded, then shrinks to fit.
- **k-mers** are packed into 2 bits per base and counted in a `4^k` table with a
  rolling hash, so counting is a single linear pass. Windows that contain
  non-ACGT bases are skipped.
- **Alignment** uses a full O(n·m) score matrix with linear gap penalties.
  Inputs are capped at 25M matrix cells (about 100 MB).
