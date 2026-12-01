/*
 * dnadb - a small command-line toolkit for DNA sequence databases (CSV or FASTA).
 *
 * Usage: dnadb <file> <command> [args...]
 */

#include "align.h"
#include "dnadb.h"
#include "seq.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define WRAP 60

static void usage(FILE *out) {
    fprintf(out,
        "Usage: dnadb <file> <command> [args...]\n"
        "\n"
        "<file> is a CSV (id,classification,sequence) or FASTA file; the format is auto-detected.\n"
        "\n"
        "Inspect:\n"
        "  stats                         summary + per-classification table\n"
        "  list [classification]         list records (optionally one class)\n"
        "  show <id>                     record details, base composition, GC%%\n"
        "  validate                      report sequences with non-ACGTN characters\n"
        "\n"
        "Analyse:\n"
        "  revcomp <id>                  reverse complement\n"
        "  transcribe <id>               DNA -> RNA\n"
        "  translate <id> [frame]        protein, frame 1..3 or -1..-3 (default 1)\n"
        "  motif <pattern>               find motif in all records (IUPAC codes allowed)\n"
        "  kmers <k> [top]               most frequent k-mers across the database (k<=%d)\n"
        "  align <id1> <id2> [options]   pairwise alignment\n"
        "        --local                 Smith-Waterman instead of Needleman-Wunsch\n"
        "        --match N --mismatch N --gap N   scoring (default 1 -1 -2)\n"
        "\n"
        "Modify (file is rewritten in its original format):\n"
        "  add <id> <classification> <sequence>\n"
        "  delete <id>\n"
        "  convert <output.csv|output.fa> write the database in another format\n",
        KMER_MAX_K);
}

/* print_wrapped: prints s in lines of `width` characters with an optional prefix. */
static void print_wrapped(const char *s, int width) {
    size_t len = strlen(s);

    if (len == 0) {
        printf("(empty)\n");
        return;
    }
    for (size_t i = 0; i < len; i += (size_t)width) {
        printf("%.*s\n", width, s + i);
    }
}

/* parse_int: strict integer parse. Returns 1 on success. */
static int parse_int(const char *s, int *out) {
    char *end;
    long v;

    if (s == NULL || *s == '\0') {
        return 0;
    }
    v = strtol(s, &end, 10);
    if (*end != '\0' || v < -1000000 || v > 1000000) {
        return 0;
    }
    *out = (int)v;
    return 1;
}

static struct DNARecord *require_record(struct DNARecord *db, int n, const char *id) {
    struct DNARecord *r = find_record(db, n, id);
    if (r == NULL) {
        fprintf(stderr, "dnadb: no record with id '%s'\n", id);
    }
    return r;
}

/* ------------------------------------------------------------------ */

static int cmd_stats(struct DNARecord *db, int n) {
    struct ClassStat {
        const char *name;
        int count;
        long bases;
        double gc_sum;
    } *stats = NULL;
    int n_classes = 0;
    int longest_len = 0;
    int shortest = -1;
    const char *longest_id = find_longest_sequence(db, n, &longest_len);
    long total_bases = 0;
    double gc_sum = 0.0;

    stats = calloc((size_t)n, sizeof(*stats)); /* at most one class per record */
    if (stats == NULL) {
        fprintf(stderr, "dnadb: out of memory\n");
        return 1;
    }

    for (int i = 0; i < n; i++) {
        int len = (int)strlen(db[i].sequence);
        double gc = gc_content(db[i].sequence);
        int c;

        total_bases += len;
        gc_sum += gc;
        if (shortest < 0 || len < (int)strlen(db[shortest].sequence)) {
            shortest = i;
        }
        for (c = 0; c < n_classes; c++) {
            if (strcmp(stats[c].name, db[i].classification) == 0) {
                break;
            }
        }
        if (c == n_classes) {
            stats[n_classes++].name = db[i].classification;
        }
        stats[c].count++;
        stats[c].bases += len;
        stats[c].gc_sum += gc;
    }

    printf("Records:          %d\n", n);
    printf("Total bases:      %ld\n", total_bases);
    printf("Average length:   %.2f\n", calculate_average_sequence_length(db, n));
    printf("Longest:          %s (%d bp)\n", longest_id, longest_len);
    printf("Shortest:         %s (%d bp)\n", db[shortest].id, (int)strlen(db[shortest].sequence));
    printf("Mean GC content:  %.1f%%\n\n", 100.0 * gc_sum / n);

    printf("%-20s %7s %10s %8s\n", "Classification", "Records", "Avg len", "Mean GC");
    printf("%-20s %7s %10s %8s\n", "--------------", "-------", "-------", "-------");
    for (int c = 0; c < n_classes; c++) {
        printf("%-20s %7d %10.1f %7.1f%%\n", stats[c].name, stats[c].count,
               (double)stats[c].bases / stats[c].count, 100.0 * stats[c].gc_sum / stats[c].count);
    }
    free(stats);
    return 0;
}

static int cmd_list(struct DNARecord *db, int n, const char *cls) {
    int shown = 0;

    printf("%-12s %-16s %7s %6s\n", "ID", "Classification", "Length", "GC%");
    for (int i = 0; i < n; i++) {
        if (cls != NULL && strcmp(db[i].classification, cls) != 0) {
            continue;
        }
        printf("%-12s %-16s %7d %5.1f%%\n", db[i].id, db[i].classification,
               (int)strlen(db[i].sequence), 100.0 * gc_content(db[i].sequence));
        shown++;
    }
    if (cls != NULL) {
        printf("(%d record%s with classification '%s')\n", shown, shown == 1 ? "" : "s", cls);
    }
    return 0;
}

static int cmd_show(struct DNARecord *db, int n, const char *id) {
    struct DNARecord *r = require_record(db, n, id);
    struct BaseCounts c;
    long len;

    if (r == NULL) {
        return 1;
    }
    c = count_bases(r->sequence);
    len = (long)strlen(r->sequence);
    printf("ID:             %s\n", r->id);
    printf("Classification: %s\n", r->classification);
    printf("Length:         %ld bp\n", len);
    printf("Composition:    A=%ld C=%ld G=%ld T=%ld", c.a, c.c, c.g, c.t);
    if (c.n > 0) {
        printf(" N=%ld", c.n);
    }
    if (c.other > 0) {
        printf(" other=%ld", c.other);
    }
    printf("\nGC content:     %.1f%%\n", 100.0 * gc_content(r->sequence));
    printf("Sequence:\n");
    print_wrapped(r->sequence, WRAP);
    return 0;
}

static int cmd_validate(struct DNARecord *db, int n) {
    int bad = 0;

    for (int i = 0; i < n; i++) {
        long pos = first_invalid_base(db[i].sequence);
        if (pos >= 0) {
            printf("%s: invalid character '%c' at position %ld\n", db[i].id, db[i].sequence[pos], pos + 1);
            bad++;
        }
    }
    if (bad == 0) {
        printf("All %d sequences contain only A, C, G, T, N.\n", n);
    } else {
        printf("%d of %d sequences have invalid characters.\n", bad, n);
    }
    return bad > 0 ? 1 : 0;
}

/* cmd_transform: shared body for revcomp / transcribe / translate. */
static int cmd_transform(struct DNARecord *db, int n, const char *id, const char *what, int frame) {
    struct DNARecord *r = require_record(db, n, id);
    char *out;

    if (r == NULL) {
        return 1;
    }
    if (strcmp(what, "revcomp") == 0) {
        out = reverse_complement(r->sequence);
    } else if (strcmp(what, "transcribe") == 0) {
        out = transcribe(r->sequence);
    } else {
        out = translate(r->sequence, frame);
    }
    if (out == NULL) {
        fprintf(stderr, "dnadb: %s failed\n", what);
        return 1;
    }
    if (strcmp(what, "translate") == 0) {
        printf(">%s frame %+d (%d aa)\n", r->id, frame, (int)strlen(out));
    } else {
        printf(">%s %s\n", r->id, what);
    }
    print_wrapped(out, WRAP);
    free(out);
    return 0;
}

static int cmd_motif(struct DNARecord *db, int n, const char *motif) {
    int total = 0;
    int records = 0;

    for (int i = 0; i < n; i++) {
        int *pos;
        int hits = find_motif(db[i].sequence, motif, &pos);
        if (hits < 0) {
            fprintf(stderr, "dnadb: out of memory\n");
            return 1;
        }
        if (hits == 0) {
            continue;
        }
        printf("%-12s %3d hit%s at", db[i].id, hits, hits == 1 ? " " : "s");
        for (int h = 0; h < hits && h < 10; h++) {
            printf(" %d", pos[h] + 1); /* report 1-based positions */
        }
        if (hits > 10) {
            printf(" ... (+%d more)", hits - 10);
        }
        printf("\n");
        free(pos);
        total += hits;
        records++;
    }
    printf("Motif '%s': %d hit%s in %d of %d records\n", motif, total, total == 1 ? "" : "s", records, n);
    return 0;
}

static int cmd_kmers(struct DNARecord *db, int n, int k, int top) {
    size_t size = kmer_table_size(k);
    unsigned *table;
    unsigned long total = 0;
    char kmer[KMER_MAX_K + 1];

    if (size == 0) {
        fprintf(stderr, "dnadb: k must be between 1 and %d\n", KMER_MAX_K);
        return 1;
    }
    table = calloc(size, sizeof(unsigned));
    if (table == NULL) {
        fprintf(stderr, "dnadb: out of memory\n");
        return 1;
    }
    for (int i = 0; i < n; i++) {
        kmer_count(db[i].sequence, k, table);
    }
    for (size_t code = 0; code < size; code++) {
        total += table[code];
    }

    printf("Top %d %d-mers (of %lu counted):\n", top, k, total);
    /* repeated selection of the max: fine for small `top`, needs no extra memory */
    for (int t = 0; t < top; t++) {
        size_t best = 0;
        for (size_t code = 1; code < size; code++) {
            if (table[code] > table[best]) {
                best = code;
            }
        }
        if (table[best] == 0) {
            break;
        }
        kmer_decode(best, k, kmer);
        printf("  %-*s %8u  (%.2f%%)\n", k, kmer, table[best], 100.0 * table[best] / (double)total);
        table[best] = 0;
    }
    free(table);
    return 0;
}

static int cmd_align(struct DNARecord *db, int n, int argc, char **argv) {
    struct AlignScoring sc = default_scoring();
    enum AlignMode mode = ALIGN_GLOBAL;
    struct DNARecord *ra;
    struct DNARecord *rb;
    struct AlignResult res;

    if (argc < 2) {
        fprintf(stderr, "dnadb: align needs two ids\n");
        return 2;
    }
    for (int i = 2; i < argc; i++) {
        int *target = NULL;
        if (strcmp(argv[i], "--local") == 0) {
            mode = ALIGN_LOCAL;
            continue;
        }
        if (strcmp(argv[i], "--match") == 0) target = &sc.match;
        else if (strcmp(argv[i], "--mismatch") == 0) target = &sc.mismatch;
        else if (strcmp(argv[i], "--gap") == 0) target = &sc.gap;
        if (target == NULL || i + 1 >= argc || !parse_int(argv[i + 1], target)) {
            fprintf(stderr, "dnadb: bad align option '%s'\n", argv[i]);
            return 2;
        }
        i++;
    }

    ra = require_record(db, n, argv[0]);
    rb = require_record(db, n, argv[1]);
    if (ra == NULL || rb == NULL) {
        return 1;
    }
    if (!align_sequences(ra->sequence, rb->sequence, mode, &sc, &res)) {
        fprintf(stderr, "dnadb: alignment failed (sequences too long or out of memory)\n");
        return 1;
    }

    printf("%s alignment of %s (%d bp) vs %s (%d bp)\n",
           mode == ALIGN_LOCAL ? "Local (Smith-Waterman)" : "Global (Needleman-Wunsch)",
           ra->id, (int)strlen(ra->sequence), rb->id, (int)strlen(rb->sequence));
    printf("Scoring: match %+d, mismatch %+d, gap %+d\n", sc.match, sc.mismatch, sc.gap);
    printf("Score: %d   Length: %lu   Identity: %lu/%lu (%.1f%%)   Gaps: %lu\n\n",
           res.score, (unsigned long)res.length, (unsigned long)res.matches,
           (unsigned long)res.length, res.length ? 100.0 * res.matches / res.length : 0.0,
           (unsigned long)res.gaps);

    {
        /* print in blocks with 1-based coordinates, like BLAST/EMBOSS output */
        size_t pa = res.start_a;
        size_t pb = res.start_b;
        for (size_t off = 0; off < res.length; off += WRAP) {
            int w = (int)((res.length - off < WRAP) ? res.length - off : WRAP);
            size_t na = 0;
            size_t nb = 0;
            for (int c = 0; c < w; c++) {
                na += res.aligned_a[off + c] != '-';
                nb += res.aligned_b[off + c] != '-';
            }
            printf("%-10s %5lu %.*s %lu\n", ra->id, (unsigned long)pa + 1, w, res.aligned_a + off, (unsigned long)(pa + na));
            printf("%-10s %5s %.*s\n", "", "", w, res.markup + off);
            printf("%-10s %5lu %.*s %lu\n\n", rb->id, (unsigned long)pb + 1, w, res.aligned_b + off, (unsigned long)(pb + nb));
            pa += na;
            pb += nb;
        }
    }
    free_alignment(&res);
    return 0;
}

/* ------------------------------------------------------------------ */

int main(int argc, char **argv) {
    const char *file;
    const char *cmd;
    struct DNARecord *db;
    int n = 0;
    int rc = 0;
    enum DBFormat fmt = DB_FORMAT_CSV;

    if (argc >= 2 && (strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0)) {
        usage(stdout);
        return 0;
    }
    if (argc < 3) {
        usage(stderr);
        return 2;
    }
    file = argv[1];
    cmd = argv[2];
    argc -= 3;
    argv += 3;

    db = load_any(file, &n, &fmt);
    if (db == NULL) {
        fprintf(stderr, "dnadb: could not load any records from '%s'\n", file);
        return 1;
    }

#define NEED(k) if (argc < (k)) { fprintf(stderr, "dnadb: '%s' needs %d argument%s\n", cmd, (k), (k) == 1 ? "" : "s"); rc = 2; }

    if (strcmp(cmd, "stats") == 0) {
        rc = cmd_stats(db, n);
    } else if (strcmp(cmd, "list") == 0) {
        rc = cmd_list(db, n, argc >= 1 ? argv[0] : NULL);
    } else if (strcmp(cmd, "show") == 0) {
        NEED(1) else rc = cmd_show(db, n, argv[0]);
    } else if (strcmp(cmd, "validate") == 0) {
        rc = cmd_validate(db, n);
    } else if (strcmp(cmd, "revcomp") == 0 || strcmp(cmd, "transcribe") == 0) {
        NEED(1) else rc = cmd_transform(db, n, argv[0], cmd, 0);
    } else if (strcmp(cmd, "translate") == 0) {
        int frame = 1;
        NEED(1)
        else if (argc >= 2 && (!parse_int(argv[1], &frame) || frame == 0 || frame < -3 || frame > 3)) {
            fprintf(stderr, "dnadb: frame must be 1, 2, 3, -1, -2 or -3\n");
            rc = 2;
        } else {
            rc = cmd_transform(db, n, argv[0], cmd, frame);
        }
    } else if (strcmp(cmd, "motif") == 0) {
        NEED(1) else rc = cmd_motif(db, n, argv[0]);
    } else if (strcmp(cmd, "kmers") == 0) {
        int k = 0;
        int top = 10;
        NEED(1)
        else if (!parse_int(argv[0], &k) || (argc >= 2 && (!parse_int(argv[1], &top) || top < 1))) {
            fprintf(stderr, "dnadb: usage: kmers <k> [top]\n");
            rc = 2;
        } else {
            rc = cmd_kmers(db, n, k, top);
        }
    } else if (strcmp(cmd, "align") == 0) {
        rc = cmd_align(db, n, argc, argv);
    } else if (strcmp(cmd, "add") == 0) {
        NEED(3)
        else if (first_invalid_base(argv[2]) >= 0 || argv[2][0] == '\0') {
            fprintf(stderr, "dnadb: sequence may only contain A, C, G, T, N\n");
            rc = 1;
        } else if (!add_record(&db, &n, argv[0], argv[1], argv[2])) {
            fprintf(stderr, "dnadb: could not add '%s' (duplicate id?)\n", argv[0]);
            rc = 1;
        } else if (!save_any(file, db, n, fmt)) {
            fprintf(stderr, "dnadb: failed to write '%s'\n", file);
            rc = 1;
        } else {
            printf("Added %s. Database now has %d records.\n", argv[0], n);
        }
    } else if (strcmp(cmd, "delete") == 0) {
        NEED(1)
        else if (!delete_record(&db, &n, argv[0])) {
            fprintf(stderr, "dnadb: no record with id '%s'\n", argv[0]);
            rc = 1;
        } else if (!save_any(file, db, n, fmt)) {
            fprintf(stderr, "dnadb: failed to write '%s'\n", file);
            rc = 1;
        } else {
            printf("Deleted %s. Database now has %d records.\n", argv[0], n);
        }
    } else if (strcmp(cmd, "convert") == 0) {
        NEED(1)
        else if (!save_any(argv[0], db, n, format_from_filename(argv[0]))) {
            fprintf(stderr, "dnadb: failed to write '%s'\n", argv[0]);
            rc = 1;
        } else {
            printf("Wrote %d records to %s (%s).\n", n, argv[0],
                   format_from_filename(argv[0]) == DB_FORMAT_FASTA ? "FASTA" : "CSV");
        }
    } else {
        fprintf(stderr, "dnadb: unknown command '%s'\n\n", cmd);
        usage(stderr);
        rc = 2;
    }
#undef NEED

    free_database(db, n);
    return rc;
}
