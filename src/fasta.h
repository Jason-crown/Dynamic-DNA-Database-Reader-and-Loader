#ifndef DNADB_FASTA_H
#define DNADB_FASTA_H

#include "dnadb.h"

/* load_fasta:
 * Reads a FASTA file. Each header ">ID description" becomes one record:
 * the first word is the id, the rest of the line is the classification
 * ("Unknown" if empty). Sequence lines are concatenated, whitespace removed.
 * Returns: the record array (NULL on failure or if empty); sets *record_count.
 */
struct DNARecord *load_fasta(const char *filename, int *record_count);

/* save_fasta: writes ">id classification" headers with sequences wrapped at
 * line_width characters (0 = no wrapping). Returns 1 on success, 0 on failure. */
int save_fasta(const char *filename, const struct DNARecord *database, int record_count, int line_width);

#endif /* DNADB_FASTA_H */
