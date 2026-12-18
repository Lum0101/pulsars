#ifndef IO_LIB_H
#define IO_LIB_H

#include <stdio.h>
#include "config.h"

// Conventions for every function and program of the project:
//  - functions return 0 on success and -1 on error (read_candidates: a count or -1);
//  - file errors are reported with perror(path), other errors with "Error: ...",
//    non-fatal problems with "Warning: ...", always on stderr;
//  - programs return 0 on success, 1 on error, and free everything via `goto cleanup`.

// Search candidate: harmonic count h, spectrum bin k (P = T_OBS / k), -ln(p) score
typedef struct {
    int    h;
    int    k;
    double score;
} Cand;

// Reads FILE_DEDISP-like "i,amplitude" into x[N_UTIL]
int read_series(const char *path, double *x);

// Reads "h,k,score" into cand[] (at most max lines). Returns the number read, or -1
int read_candidates(const char *path, Cand *cand, int max);

// fclose() that reports delayed write errors (disk full...) on path. Returns 0 or -1
int close_out(FILE *f, const char *path);

#endif
