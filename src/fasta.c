#include "fasta.h"
#include "util.h"

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Growable buffer used to concatenate multi-line sequences. */
struct SeqBuf {
    char *data;
    size_t len;
    size_t cap;
};

/* seqbuf_append: appends the non-whitespace characters of s. Returns 0 on allocation failure. */
static int seqbuf_append(struct SeqBuf *b, const char *s) {
    for (; *s != '\0'; s++) {
        if (isspace((unsigned char)*s)) {
            continue;
        }
        if (b->len + 1 >= b->cap) {
            size_t new_cap = (b->cap > 0) ? b->cap * 2 : 256;
            char *tmp = realloc(b->data, new_cap);
            if (tmp == NULL) {
                return 0;
            }
            b->data = tmp;
            b->cap = new_cap;
        }
        b->data[b->len++] = *s;
    }
    return 1;
}

/* seqbuf_take: returns the buffer as a string (caller owns it) and resets b. */
static char *seqbuf_take(struct SeqBuf *b) {
    char *out = b->data;

    if (out == NULL) {
        out = str_dup("");
    } else {
        out[b->len] = '\0';
    }
    b->data = NULL;
    b->len = 0;
    b->cap = 0;
    return out;
}

/* split_header: splits ">ID rest" into id and classification (in place). */
static void split_header(char *header, char **id, char **cls) {
    char *p = skip_leading(header + 1); /* skip '>' */

    *id = p;
    while (*p != '\0' && !isspace((unsigned char)*p)) {
        p++;
    }
    if (*p != '\0') {
        *p++ = '\0';
    }
    *cls = skip_leading(p);
    strip_trailing(*cls);
    if (**cls == '\0') {
        *cls = "Unknown";
    }
}

struct DNARecord *load_fasta(const char *filename, int *record_count) {
    FILE *fp;
    char *line;
    char *header = NULL; /* current record's header line, owned */
    struct SeqBuf seq = {NULL, 0, 0};
    struct DNARecord *db = NULL;
    int count = 0;
    int capacity = 0;
    int ok = 1;

    if (record_count != NULL) {
        *record_count = 0;
    }
    if (filename == NULL || (fp = fopen(filename, "r")) == NULL) {
        return NULL;
    }

    /* At EOF, line == NULL is treated like one more header so the last record is flushed. */
    while (ok) {
        int at_eof;

        line = read_line(fp);
        at_eof = (line == NULL);
        if (!at_eof && line[0] == ';') {
            free(line); /* old-style FASTA comment line */
            continue;
        }
        if (at_eof || line[0] == '>') {
            /* flush the record collected so far */
            if (header != NULL) {
                char *id;
                char *cls;
                char *s = seqbuf_take(&seq);
                split_header(header, &id, &cls);
                if (s == NULL || !db_push(&db, &count, &capacity, id, cls, s)) {
                    ok = 0;
                }
                free(header);
                header = NULL;
            }
            header = line; /* NULL at EOF */
            if (at_eof) {
                break;
            }
        } else if (header != NULL) {
            if (!seqbuf_append(&seq, line)) {
                ok = 0;
            }
            free(line);
        } else {
            free(line); /* text before the first header is ignored */
        }
    }

    free(header);
    free(seq.data);
    fclose(fp);

    if (!ok || count == 0) {
        free_database(db, count);
        return NULL;
    }
    if (record_count != NULL) {
        *record_count = count;
    }
    return db;
}

int save_fasta(const char *filename, const struct DNARecord *database, int record_count, int line_width) {
    FILE *fp;
    int ok = 1;

    if (filename == NULL || (database == NULL && record_count > 0)) {
        return 0;
    }
    fp = fopen(filename, "w");
    if (fp == NULL) {
        return 0;
    }
    for (int i = 0; i < record_count && ok; i++) {
        const char *s = (database[i].sequence != NULL) ? database[i].sequence : "";
        size_t len = strlen(s);

        if (fprintf(fp, ">%s %s\n", database[i].id, database[i].classification) < 0) {
            ok = 0;
            break;
        }
        if (line_width <= 0) {
            ok = fprintf(fp, "%s\n", s) >= 0;
            continue;
        }
        for (size_t pos = 0; pos < len; pos += (size_t)line_width) {
            if (fprintf(fp, "%.*s\n", line_width, s + pos) < 0) {
                ok = 0;
                break;
            }
        }
    }
    if (fclose(fp) != 0) {
        ok = 0;
    }
    return ok;
}
