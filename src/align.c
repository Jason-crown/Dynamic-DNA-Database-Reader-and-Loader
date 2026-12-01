#include "align.h"

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

struct AlignScoring default_scoring(void) {
    struct AlignScoring s = {1, -1, -2};
    return s;
}

static int max2(int x, int y) { return x > y ? x : y; }

void free_alignment(struct AlignResult *r) {
    if (r == NULL) {
        return;
    }
    free(r->aligned_a);
    free(r->aligned_b);
    free(r->markup);
    memset(r, 0, sizeof(*r));
}

int align_sequences(const char *a, const char *b, enum AlignMode mode,
                    const struct AlignScoring *scoring, struct AlignResult *out) {
    struct AlignScoring sc;
    size_t n, m, cols, i, j, best_i, best_j, k;
    int *H;
    int best;
    char *ra, *rb, *mk;

    if (a == NULL || b == NULL || out == NULL) {
        return 0;
    }
    memset(out, 0, sizeof(*out));
    sc = (scoring != NULL) ? *scoring : default_scoring();
    n = strlen(a);
    m = strlen(b);
    if ((n + 1) > ALIGN_MAX_CELLS / (m + 1)) {
        return 0; /* matrix would be too large */
    }

    /* H is an (n+1) x (m+1) score matrix stored row-major */
    cols = m + 1;
    H = malloc((n + 1) * cols * sizeof(int));
    if (H == NULL) {
        return 0;
    }
#define CELL(r, c) H[(r) * cols + (c)]
#define SUB(r, c) ((toupper((unsigned char)a[(r) - 1]) == toupper((unsigned char)b[(c) - 1])) ? sc.match : sc.mismatch)

    /* first row/column: gaps for global, zeros for local */
    for (i = 0; i <= n; i++) {
        CELL(i, 0) = (mode == ALIGN_GLOBAL) ? (int)i * sc.gap : 0;
    }
    for (j = 0; j <= m; j++) {
        CELL(0, j) = (mode == ALIGN_GLOBAL) ? (int)j * sc.gap : 0;
    }

    best = 0;
    best_i = 0;
    best_j = 0;
    for (i = 1; i <= n; i++) {
        for (j = 1; j <= m; j++) {
            int v = max2(CELL(i - 1, j - 1) + SUB(i, j),
                         max2(CELL(i - 1, j) + sc.gap, CELL(i, j - 1) + sc.gap));
            if (mode == ALIGN_LOCAL) {
                v = max2(v, 0);
                if (v > best) {
                    best = v;
                    best_i = i;
                    best_j = j;
                }
            }
            CELL(i, j) = v;
        }
    }
    if (mode == ALIGN_GLOBAL) {
        best = CELL(n, m);
        best_i = n;
        best_j = m;
    }

    /* traceback writes the alignment backwards into buffers of the max possible length */
    ra = malloc(n + m + 1);
    rb = malloc(n + m + 1);
    mk = malloc(n + m + 1);
    if (ra == NULL || rb == NULL || mk == NULL) {
        free(ra);
        free(rb);
        free(mk);
        free(H);
        return 0;
    }

    i = best_i;
    j = best_j;
    k = 0;
    while (i > 0 || j > 0) {
        if (mode == ALIGN_LOCAL && CELL(i, j) == 0) {
            break; /* local alignment ends where the score drops to zero */
        }
        if (i > 0 && j > 0 && CELL(i, j) == CELL(i - 1, j - 1) + SUB(i, j)) {
            int same = toupper((unsigned char)a[i - 1]) == toupper((unsigned char)b[j - 1]);
            ra[k] = a[i - 1];
            rb[k] = b[j - 1];
            mk[k] = same ? '|' : '.';
            out->matches += (size_t)same;
            i--;
            j--;
        } else if (i > 0 && CELL(i, j) == CELL(i - 1, j) + sc.gap) {
            ra[k] = a[i - 1];
            rb[k] = '-';
            mk[k] = ' ';
            out->gaps++;
            i--;
        } else {
            ra[k] = '-';
            rb[k] = b[j - 1];
            mk[k] = ' ';
            out->gaps++;
            j--;
        }
        k++;
    }
#undef CELL
#undef SUB
    free(H);

    /* reverse the buffers into reading order */
    for (size_t x = 0; x < k / 2; x++) {
        char t;
        t = ra[x]; ra[x] = ra[k - 1 - x]; ra[k - 1 - x] = t;
        t = rb[x]; rb[x] = rb[k - 1 - x]; rb[k - 1 - x] = t;
        t = mk[x]; mk[x] = mk[k - 1 - x]; mk[k - 1 - x] = t;
    }
    ra[k] = rb[k] = mk[k] = '\0';

    out->score = best;
    out->aligned_a = ra;
    out->aligned_b = rb;
    out->markup = mk;
    out->length = k;
    out->start_a = i;
    out->start_b = j;
    return 1;
}
