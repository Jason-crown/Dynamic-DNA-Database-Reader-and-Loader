#ifndef DNADB_H
#define DNADB_H

#include <stddef.h>

#define DNADB_ID_SIZE    32
#define DNADB_CLASS_SIZE 64

/*
 * struct DNARecord:
 * Holds the data for a single DNA record.
 *
 * id:             fixed-size string for the record ID (e.g., "ID001").
 * classification: fixed-size string for the classification (e.g., "Mammal").
 * sequence:       dynamically allocated, upper-case DNA sequence.
 */
struct DNARecord {
    char id[DNADB_ID_SIZE];
    char classification[DNADB_CLASS_SIZE];
    char *sequence;
};

/* File formats the database can be read from / written to. */
enum DBFormat {
    DB_FORMAT_CSV,
    DB_FORMAT_FASTA
};

/* ---- loading and saving ---- */

/* load_database: loads a CSV file (id,classification,sequence per line). */
struct DNARecord *load_database(const char *filename, int *record_count);

/* load_any: loads CSV or FASTA, detected from the file's first non-blank character.
 * Sets *format to the detected format when format is non-NULL. */
struct DNARecord *load_any(const char *filename, int *record_count, enum DBFormat *format);

/* save_database: writes records as CSV. Returns 1 on success, 0 on failure. */
int save_database(const char *filename, const struct DNARecord *database, int record_count);

/* save_any: writes records in the given format. Returns 1 on success, 0 on failure. */
int save_any(const char *filename, const struct DNARecord *database, int record_count, enum DBFormat format);

/* format_from_filename: FASTA for .fa/.fasta/.fna/.ffn, CSV otherwise. */
enum DBFormat format_from_filename(const char *filename);

void free_database(struct DNARecord *database, int record_count);

/* ---- queries ---- */

struct DNARecord *find_record(struct DNARecord *database, int record_count, const char *id);
char *find_longest_sequence(struct DNARecord *database, int record_count, int *longest_length);
int count_by_classification(struct DNARecord *database, int record_count, const char *classification);
double calculate_average_sequence_length(struct DNARecord *database, int record_count);

/* ---- modifications ---- */

/* add_record: appends a copy of the record. Fails (returns 0) on a duplicate id. */
int add_record(struct DNARecord **db_ptr, int *record_count, const char *id, const char *classification, const char *sequence);
int delete_record(struct DNARecord **db_ptr, int *record_count, const char *id_to_delete);

/* db_push: appends a record during bulk loading, growing *capacity geometrically.
 * Takes ownership of `sequence` on success (and frees it on failure).
 * Returns 1 on success, 0 on failure. */
int db_push(struct DNARecord **db_ptr, int *record_count, int *capacity,
            const char *id, const char *classification, char *sequence);

#endif /* DNADB_H */
