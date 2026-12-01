#include "util.h"

#include <ctype.h>
#include <stdlib.h>
#include <string.h>

char *read_line(FILE *fp) {
    size_t cap = 128;
    size_t len = 0;
    int ch;
    char *buf;

    if (fp == NULL) {
        return NULL;
    }
    buf = malloc(cap);
    if (buf == NULL) {
        return NULL;
    }

    while ((ch = fgetc(fp)) != EOF && ch != '\n') {
        /* grow the buffer geometrically so long sequences stay O(n) */
        if (len + 1 >= cap) {
            char *tmp = realloc(buf, cap * 2);
            if (tmp == NULL) {
                free(buf);
                return NULL;
            }
            buf = tmp;
            cap *= 2;
        }
        buf[len++] = (char)ch;
    }

    /* nothing read and end of file reached: no more lines */
    if (ch == EOF && len == 0) {
        free(buf);
        return NULL;
    }

    buf[len] = '\0';
    strip_trailing(buf);
    return buf;
}

void strip_trailing(char *s) {
    size_t len;

    if (s == NULL) {
        return;
    }
    len = strlen(s);
    while (len > 0 && isspace((unsigned char)s[len - 1])) {
        s[--len] = '\0';
    }
}

char *skip_leading(char *s) {
    if (s == NULL) {
        return NULL;
    }
    while (*s != '\0' && isspace((unsigned char)*s)) {
        s++;
    }
    return s;
}

int is_blank(const char *s) {
    if (s == NULL) {
        return 1;
    }
    for (; *s != '\0'; s++) {
        if (!isspace((unsigned char)*s)) {
            return 0;
        }
    }
    return 1;
}

void str_upper(char *s) {
    if (s == NULL) {
        return;
    }
    for (; *s != '\0'; s++) {
        *s = (char)toupper((unsigned char)*s);
    }
}

char *str_dup(const char *s) {
    size_t len;
    char *copy;

    if (s == NULL) {
        return NULL;
    }
    len = strlen(s);
    copy = malloc(len + 1);
    if (copy != NULL) {
        memcpy(copy, s, len + 1);
    }
    return copy;
}

void copy_field(char *dst, size_t dst_size, const char *src) {
    if (dst == NULL || dst_size == 0) {
        return;
    }
    if (src == NULL) {
        dst[0] = '\0';
        return;
    }
    strncpy(dst, src, dst_size - 1);
    dst[dst_size - 1] = '\0';
}
