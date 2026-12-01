/*
 * dnadb.c - in-memory DNA record database.
 *
 * Started life as a CIS*1300 assignment. The original API
 * (load/find/count/average/add/delete/free) is kept; loading is now single-pass
 * with no line-length limit, and saving / FASTA support were added.
 */

#include "dnadb.h"
#include "fasta.h"
#include "util.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* set_count: writes n to *record_count when the pointer is valid. */
static void set_count(int *record_count, int n) {
    if (record_count != NULL) {
        *record_count = n;
    }
}

int db_push(struct DNARecord **db_ptr, int *record_count, int *capacity,
            const char *id, const char *classification, char *sequence) {
    struct DNARecord *rec;

    if (db_ptr == NULL || record_count == NULL || capacity == NULL ||
        id == NULL || classification == NULL || sequence == NULL) {
        free(sequence);
        return 0;
    }

    /* Check: array full, double it (amortised O(1) appends) */
    if (*record_count >= *capacity) {
        int new_cap = (*capacity > 0) ? *capacity * 2 : 16;
        struct DNARecord *tmp = realloc(*db_ptr, (size_t)new_cap * sizeof(struct DNARecord));
        if (tmp == NULL) {
            free(sequence);
            return 0;
        }
        *db_ptr = tmp;
        *capacity = new_cap;
    }

    rec = &(*db_ptr)[*record_count];
    copy_field(rec->id, sizeof(rec->id), id);
    copy_field(rec->classification, sizeof(rec->classification), classification);
    str_upper(sequence);
    rec->sequence = sequence;
    (*record_count)++;
    return 1;
}

/* load_database:
 * Purpose: Loads DNA records from a CSV file into a dynamically allocated array.
 * Blank lines and lines without three fields are skipped. We split on the first
 * two commas ourselves because strtok would merge ",," and shift the fields.
 * Returns: A pointer to the array on success, NULL on failure; Sets *record_count.
 */
struct DNARecord *load_database(const char *filename, int *record_count) {
    FILE *fp;
    char *line;
    struct DNARecord *db = NULL;
    int count = 0;
    int capacity = 0;

    set_count(record_count, 0);
    if (filename == NULL) {
        return NULL;
    }
    fp = fopen(filename, "r");
    if (fp == NULL) {
        return NULL;
    }

    while ((line = read_line(fp)) != NULL) {
        char *first = strchr(line, ',');
        char *second = (first != NULL) ? strchr(first + 1, ',') : NULL;

        /* Check: blank or malformed line, ignore it */
        if (is_blank(line) || second == NULL) {
            free(line);
            continue;
        }

        *first = '\0';
        *second = '\0';
        {
            char *id = skip_leading(line);
            char *cls = skip_leading(first + 1);
            char *seq = str_dup(skip_leading(second + 1));
            strip_trailing(id);
            strip_trailing(cls);
            strip_trailing(seq);

            if (seq == NULL || !db_push(&db, &count, &capacity, id, cls, seq)) {
                free(line);
                free_database(db, count);
                fclose(fp);
                return NULL;
            }
        }
        free(line);
    }
    fclose(fp);

    /* Check: no records */
    if (count == 0) {
        free(db);
        return NULL;
    }

    /* shrink to fit so later add/delete reallocs start from the exact size */
    {
        struct DNARecord *tmp = realloc(db, (size_t)count * sizeof(struct DNARecord));
        if (tmp != NULL) {
            db = tmp;
        }
    }
    set_count(record_count, count);
    return db;
}

enum DBFormat format_from_filename(const char *filename) {
    const char *dot;

    if (filename == NULL) {
        return DB_FORMAT_CSV;
    }
    dot = strrchr(filename, '.');
    if (dot != NULL &&
        (strcmp(dot, ".fa") == 0 || strcmp(dot, ".fasta") == 0 ||
         strcmp(dot, ".fna") == 0 || strcmp(dot, ".ffn") == 0)) {
        return DB_FORMAT_FASTA;
    }
    return DB_FORMAT_CSV;
}

/* sniff_format: FASTA if the first non-blank character is '>', CSV otherwise. */
static enum DBFormat sniff_format(const char *filename) {
    FILE *fp = fopen(filename, "r");
    int ch;
    enum DBFormat fmt = DB_FORMAT_CSV;

    if (fp == NULL) {
        return format_from_filename(filename);
    }
    while ((ch = fgetc(fp)) != EOF) {
        if (ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n') {
            continue;
        }
        if (ch == '>') {
            fmt = DB_FORMAT_FASTA;
        }
        break;
    }
    fclose(fp);
    return fmt;
}

struct DNARecord *load_any(const char *filename, int *record_count, enum DBFormat *format) {
    enum DBFormat fmt;

    set_count(record_count, 0);
    if (filename == NULL) {
        return NULL;
    }
    fmt = sniff_format(filename);
    if (format != NULL) {
        *format = fmt;
    }
    return (fmt == DB_FORMAT_FASTA) ? load_fasta(filename, record_count)
                                    : load_database(filename, record_count);
}

int save_database(const char *filename, const struct DNARecord *database, int record_count) {
    FILE *fp;
    int ok = 1;

    if (filename == NULL || (database == NULL && record_count > 0)) {
        return 0;
    }
    fp = fopen(filename, "w");
    if (fp == NULL) {
        return 0;
    }
    for (int i = 0; i < record_count; i++) {
        if (fprintf(fp, "%s,%s,%s\n", database[i].id, database[i].classification,
                    database[i].sequence != NULL ? database[i].sequence : "") < 0) {
            ok = 0;
            break;
        }
    }
    if (fclose(fp) != 0) {
        ok = 0;
    }
    return ok;
}

int save_any(const char *filename, const struct DNARecord *database, int record_count, enum DBFormat format) {
    return (format == DB_FORMAT_FASTA) ? save_fasta(filename, database, record_count, 60)
                                       : save_database(filename, database, record_count);
}

/* find_record:
 * Returns: pointer to the record with the given id, or NULL if not found.
 */
struct DNARecord *find_record(struct DNARecord *database, int record_count, const char *id) {
    if (database == NULL || id == NULL) {
        return NULL;
    }
    for (int i = 0; i < record_count; i++) {
        if (strcmp(database[i].id, id) == 0) {
            return &database[i];
        }
    }
    return NULL;
}

/* find_longest_sequence:
 * Returns: A pointer to the ID of the longest record (first one on ties); NULL if there are no records.
 */
char *find_longest_sequence(struct DNARecord *database, int record_count, int *longest_length) {
    int max_index = -1;
    int max_len = 0;

    if (longest_length != NULL) {
        *longest_length = 0;
    }
    if (database == NULL || record_count <= 0) {
        return NULL;
    }
    for (int i = 0; i < record_count; i++) {
        int len = (database[i].sequence != NULL) ? (int)strlen(database[i].sequence) : 0;
        /* Check: first record or new longest */
        if (max_index == -1 || len > max_len) {
            max_len = len;
            max_index = i;
        }
    }
    if (longest_length != NULL) {
        *longest_length = max_len;
    }
    return database[max_index].id;
}

/* count_by_classification:
 * Returns: Number of records that match the classification exactly; 0 for invalid input.
 */
int count_by_classification(struct DNARecord *database, int record_count, const char *classification) {
    int count = 0;

    if (database == NULL || record_count <= 0 || classification == NULL) {
        return 0;
    }
    for (int i = 0; i < record_count; i++) {
        if (strcmp(database[i].classification, classification) == 0) {
            count++;
        }
    }
    return count;
}

/* calculate_average_sequence_length:
 * Returns: Average length as a double; 0.0 for empty/invalid database.
 */
double calculate_average_sequence_length(struct DNARecord *database, int record_count) {
    long total_len = 0;

    if (database == NULL || record_count <= 0) {
        return 0.0;
    }
    for (int i = 0; i < record_count; i++) {
        if (database[i].sequence != NULL) {
            total_len += (long)strlen(database[i].sequence);
        }
    }
    return (double)total_len / (double)record_count;
}

/* free_database:
 * Frees every sequence and the array itself. The pointer is invalid afterwards.
 */
void free_database(struct DNARecord *database, int record_count) {
    if (database == NULL) {
        return;
    }
    for (int i = 0; i < record_count; i++) {
        free(database[i].sequence);
    }
    free(database);
}

/* add_record:
 * Purpose: Appends a new record (sequence is copied and upper-cased).
 * Returns: 1 on success; 0 on bad input, duplicate id, or allocation failure.
 */
int add_record(struct DNARecord **db_ptr, int *record_count, const char *id, const char *classification, const char *sequence) {
    int capacity;
    char *seq_copy;

    if (db_ptr == NULL || record_count == NULL || id == NULL || classification == NULL || sequence == NULL) {
        return 0;
    }
    /* Check: id already in use */
    if (find_record(*db_ptr, *record_count, id) != NULL) {
        return 0;
    }
    seq_copy = str_dup(sequence);
    if (seq_copy == NULL) {
        return 0;
    }
    /* capacity == count forces db_push to grow the exact-size array */
    capacity = *record_count;
    return db_push(db_ptr, record_count, &capacity, id, classification, seq_copy);
}

/* delete_record:
 * Purpose: Deletes the record with the specified ID and shrinks the array.
 * Returns: 1 if deletion was successful, 0 if the ID does not exist or inputs were bad.
 */
int delete_record(struct DNARecord **db_ptr, int *record_count, const char *id_to_delete) {
    struct DNARecord *db;
    struct DNARecord *target;
    int index;
    int count;

    if (db_ptr == NULL || *db_ptr == NULL || record_count == NULL || *record_count <= 0 || id_to_delete == NULL) {
        return 0;
    }
    db = *db_ptr;
    count = *record_count;
    target = find_record(db, count, id_to_delete);
    if (target == NULL) {
        return 0;
    }
    index = (int)(target - db);

    free(db[index].sequence);
    /* shift later records left in one move */
    memmove(&db[index], &db[index + 1], (size_t)(count - index - 1) * sizeof(struct DNARecord));

    count--;
    *record_count = count;
    if (count == 0) {
        free(db);
        *db_ptr = NULL;
        return 1;
    }
    {
        struct DNARecord *tmp = realloc(db, (size_t)count * sizeof(struct DNARecord));
        if (tmp != NULL) {
            *db_ptr = tmp;
        }
    }
    return 1;
}
