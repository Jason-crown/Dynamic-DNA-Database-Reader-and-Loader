#ifndef DNADB_UTIL_H
#define DNADB_UTIL_H

#include <stdio.h>

/* read_line:
 * Reads one line of any length from fp.
 * Returns: a malloc'd string without the trailing newline, or NULL at EOF / on allocation failure.
 */
char *read_line(FILE *fp);

/* strip_trailing: removes trailing spaces, tabs, \r and \n in place. */
void strip_trailing(char *s);

/* skip_leading: returns a pointer to the first non-whitespace character of s. */
char *skip_leading(char *s);

/* is_blank: 1 if s is NULL or only whitespace, 0 otherwise. */
int is_blank(const char *s);

/* str_upper: converts s to upper case in place. */
void str_upper(char *s);

/* str_dup: portable strdup (strdup is not part of C99). Returns NULL on failure. */
char *str_dup(const char *s);

/* copy_field: copies src into a fixed-size buffer, always null-terminating. */
void copy_field(char *dst, size_t dst_size, const char *src);

#endif /* DNADB_UTIL_H */
