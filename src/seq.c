#include "seq.h"

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

/* base_code: A=0 C=1 G=2 T/U=3, -1 for anything else. */
static int base_code(char b) {
    switch (toupper((unsigned char)b)) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T':
    case 'U': return 3;
    default:  return -1;
    }
}

struct BaseCounts count_bases(const char *seq) {
    struct BaseCounts c = {0, 0, 0, 0, 0, 0};

    if (seq == NULL) {
        return c;
    }
    for (; *seq != '\0'; seq++) {
        switch (toupper((unsigned char)*seq)) {
        case 'A': c.a++; break;
        case 'C': c.c++; break;
        case 'G': c.g++; break;
        case 'T': c.t++; break;
        case 'N': c.n++; break;
        default:  c.other++; break;
        }
    }
    return c;
}

double gc_content(const char *seq) {
    struct BaseCounts c = count_bases(seq);
    long acgt = c.a + c.c + c.g + c.t;

    return (acgt > 0) ? (double)(c.g + c.c) / (double)acgt : 0.0;
}

long first_invalid_base(const char *seq) {
    if (seq == NULL) {
        return -1;
    }
    for (long i = 0; seq[i] != '\0'; i++) {
        if (strchr("ACGTNacgtn", seq[i]) == NULL) {
            return i;
        }
    }
    return -1;
}

char complement_base(char b) {
    /* pairs of IUPAC codes and their complements */
    static const char from[] = "ACGTURYKMBDHVNSWacgturykmbdhvnsw";
    static const char to[]   = "TGCAAYRMKVHDBNSWtgcaayrmkvhdbnsw";
    const char *p = (b != '\0') ? strchr(from, b) : NULL;

    return (p != NULL) ? to[p - from] : b;
}

char *reverse_complement(const char *seq) {
    size_t len;
    char *out;

    if (seq == NULL) {
        return NULL;
    }
    len = strlen(seq);
    out = malloc(len + 1);
    if (out == NULL) {
        return NULL;
    }
    for (size_t i = 0; i < len; i++) {
        out[i] = complement_base(seq[len - 1 - i]);
    }
    out[len] = '\0';
    return out;
}

char *transcribe(const char *seq) {
    size_t len;
    char *out;

    if (seq == NULL) {
        return NULL;
    }
    len = strlen(seq);
    out = malloc(len + 1);
    if (out == NULL) {
        return NULL;
    }
    for (size_t i = 0; i <= len; i++) {
        out[i] = (seq[i] == 'T') ? 'U' : (seq[i] == 't') ? 'u' : seq[i];
    }
    return out;
}

char *translate(const char *seq, int frame) {
    /* Standard genetic code, indexed by 16*b1 + 4*b2 + b3 with A=0 C=1 G=2 T=3. */
    static const char code[] =
        "KNKNTTTTRSRSIIMI"  /* A.. */
        "QHQHPPPPRRRRLLLL"  /* C.. */
        "EDEDAAAAGGGGVVVV"  /* G.. */
        "*Y*YSSSS*CWCLFLF"; /* T.. */
    const char *src = seq;
    char *rc = NULL;
    char *protein;
    size_t len;
    size_t offset;
    size_t n_codons;

    if (seq == NULL || frame == 0 || frame < -3 || frame > 3) {
        return NULL;
    }
    if (frame < 0) {
        rc = reverse_complement(seq);
        if (rc == NULL) {
            return NULL;
        }
        src = rc;
        frame = -frame;
    }

    len = strlen(src);
    offset = (size_t)(frame - 1);
    n_codons = (len > offset) ? (len - offset) / 3 : 0;
    protein = malloc(n_codons + 1);
    if (protein != NULL) {
        for (size_t i = 0; i < n_codons; i++) {
            const char *codon = src + offset + 3 * i;
            int b1 = base_code(codon[0]);
            int b2 = base_code(codon[1]);
            int b3 = base_code(codon[2]);
            protein[i] = (b1 < 0 || b2 < 0 || b3 < 0) ? 'X' : code[16 * b1 + 4 * b2 + b3];
        }
        protein[n_codons] = '\0';
    }
    free(rc);
    return protein;
}

int iupac_match(char code, char base) {
    const char *allowed;

    base = (char)toupper((unsigned char)base);
    switch (toupper((unsigned char)code)) {
    case 'A': allowed = "A"; break;
    case 'C': allowed = "C"; break;
    case 'G': allowed = "G"; break;
    case 'T':
    case 'U': allowed = "TU"; break;
    case 'R': allowed = "AG"; break;
    case 'Y': allowed = "CTU"; break;
    case 'S': allowed = "GC"; break;
    case 'W': allowed = "ATU"; break;
    case 'K': allowed = "GTU"; break;
    case 'M': allowed = "AC"; break;
    case 'B': allowed = "CGTU"; break;
    case 'D': allowed = "AGTU"; break;
    case 'H': allowed = "ACTU"; break;
    case 'V': allowed = "ACG"; break;
    case 'N': return 1;
    default:  return toupper((unsigned char)code) == base;
    }
    return base != '\0' && strchr(allowed, base) != NULL;
}

int find_motif(const char *seq, const char *motif, int **positions) {
    size_t seq_len;
    size_t mot_len;
    int hits = 0;
    int cap = 0;
    int *pos = NULL;

    if (positions != NULL) {
        *positions = NULL;
    }
    if (seq == NULL || motif == NULL) {
        return 0;
    }
    seq_len = strlen(seq);
    mot_len = strlen(motif);
    if (mot_len == 0 || mot_len > seq_len) {
        return 0;
    }

    for (size_t i = 0; i + mot_len <= seq_len; i++) {
        size_t j = 0;
        while (j < mot_len && iupac_match(motif[j], seq[i + j])) {
            j++;
        }
        if (j < mot_len) {
            continue;
        }
        if (positions != NULL) {
            if (hits >= cap) {
                int new_cap = (cap > 0) ? cap * 2 : 8;
                int *tmp = realloc(pos, (size_t)new_cap * sizeof(int));
                if (tmp == NULL) {
                    free(pos);
                    return -1;
                }
                pos = tmp;
                cap = new_cap;
            }
            pos[hits] = (int)i;
        }
        hits++;
    }
    if (positions != NULL) {
        *positions = pos;
    }
    return hits;
}

size_t kmer_table_size(int k) {
    return (k >= 1 && k <= KMER_MAX_K) ? (size_t)1 << (2 * k) : 0;
}

void kmer_count(const char *seq, int k, unsigned *table) {
    size_t mask;
    size_t code = 0;
    int valid = 0; /* how many valid bases are in the current window */

    if (seq == NULL || table == NULL || kmer_table_size(k) == 0) {
        return;
    }
    mask = kmer_table_size(k) - 1;

    /* rolling 2-bit encoding: shift in each base, restart after an invalid one */
    for (; *seq != '\0'; seq++) {
        int b = base_code(*seq);
        if (b < 0) {
            valid = 0;
            code = 0;
            continue;
        }
        code = ((code << 2) | (size_t)b) & mask;
        if (++valid >= k) {
            table[code]++;
        }
    }
}

void kmer_decode(size_t code, int k, char *out) {
    static const char bases[] = "ACGT";

    for (int i = k - 1; i >= 0; i--) {
        out[i] = bases[code & 3];
        code >>= 2;
    }
    out[k] = '\0';
}
