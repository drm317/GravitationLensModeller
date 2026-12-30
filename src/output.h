#ifndef OUTPUT_H
#define OUTPUT_H
#include <stdbool.h>
#include <stdio.h>
FILE *open_output(const char *prefix, const char *suffix, const char *mode);
/* A null stream denotes an optional or unopened output. */
bool close_output(FILE *f);
#endif
