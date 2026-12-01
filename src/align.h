#ifndef DNADB_ALIGN_H
#define DNADB_ALIGN_H

#include <stddef.h>

enum AlignMode {
    ALIGN_GLOBAL, /* Needleman-Wunsch: align both sequences end to end */
    ALIGN_LOCAL   /* Smith-Waterman: best-scoring matching region */
};

/* Linear gap scoring scheme. */
struct AlignScoring {
    int match;    /* added for identical bases, e.g. +1 */
    int mismatch; /* added for differing bases, e.g. -1 */
    int gap;      /* added per gap position, e.g. -2 */
};

struct AlignResult {
    int score;
    char *aligned_a;  /* gapped copy of (part of) a, '-' for gaps */
    char *aligned_b;  /* gapped copy of (part of) b */
    char *markup;     /* '|' match, '.' mismatch, ' ' gap */
    size_t length;    /* alignment columns */
    size_t matches;
    size_t gaps;
    size_t start_a, start_b; /* 0-based start of the aligned region in a and b */
};

/* Largest len(a) * len(b) we will allocate a DP matrix for (~100 MB of ints). */
#define ALIGN_MAX_CELLS 25000000UL

/* align_sequences:
 * Aligns a and b (case-insensitive) with the given mode and scoring.
 * Returns 1 on success and fills *out (free with free_alignment);
 * 0 on bad input, sequences too large, or allocation failure.
 */
int align_sequences(const char *a, const char *b, enum AlignMode mode,
                    const struct AlignScoring *scoring, struct AlignResult *out);

void free_alignment(struct AlignResult *r);

/* Default scheme: match +1, mismatch -1, gap -2. */
struct AlignScoring default_scoring(void);

#endif /* DNADB_ALIGN_H */
