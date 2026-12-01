#ifndef DNADB_SEQ_H
#define DNADB_SEQ_H

#include <stddef.h>

/* Per-base tallies for a sequence (case-insensitive). */
struct BaseCounts {
    long a, c, g, t;
    long n;     /* N (unknown base) */
    long other; /* anything else, e.g. IUPAC ambiguity codes or invalid characters */
};

struct BaseCounts count_bases(const char *seq);

/* gc_content: fraction of A/C/G/T bases that are G or C (0.0 if there are none). */
double gc_content(const char *seq);

/* first_invalid_base: index of the first character that is not A/C/G/T/N, or -1 if all valid. */
long first_invalid_base(const char *seq);

/* complement_base: Watson-Crick complement, IUPAC-aware (R<->Y, K<->M, ...). Case is preserved. */
char complement_base(char b);

/* reverse_complement / transcribe: return newly malloc'd strings (NULL on failure). */
char *reverse_complement(const char *seq);
char *transcribe(const char *seq); /* DNA -> RNA (T -> U) */

/* translate:
 * Translates DNA to protein with the standard genetic code.
 * frame 1..3 reads the forward strand from offset frame-1;
 * frame -1..-3 reads the reverse complement the same way.
 * Stops are '*', codons containing non-ACGT bases become 'X'.
 * Returns a malloc'd protein string, or NULL on bad frame / allocation failure.
 */
char *translate(const char *seq, int frame);

/* iupac_match: 1 if `base` is one of the bases the IUPAC code `code` stands for. */
int iupac_match(char code, char base);

/* find_motif:
 * Finds every (overlapping) occurrence of motif in seq. The motif may use
 * IUPAC codes (e.g. "GAATTC", "TATAWAW", "GGNCC").
 * Returns the number of hits; if positions is non-NULL it receives a malloc'd
 * array of 0-based start positions (caller frees; NULL when there are no hits).
 * Returns -1 on allocation failure.
 */
int find_motif(const char *seq, const char *motif, int **positions);

/* ---- k-mer counting ----
 * k-mers are encoded as 2-bit-per-base integers (A=0 C=1 G=2 T=3), so a table
 * of 4^k counters covers every k-mer. Windows containing non-ACGT are skipped.
 */
#define KMER_MAX_K 12

size_t kmer_table_size(int k);                           /* 4^k, or 0 if k is out of range */
void kmer_count(const char *seq, int k, unsigned *table); /* adds this sequence's k-mers */
void kmer_decode(size_t code, int k, char *out);         /* out needs k+1 bytes */

#endif /* DNADB_SEQ_H */
