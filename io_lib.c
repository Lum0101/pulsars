#include <stdio.h>
#include "io_lib.h"

int read_series(const char *path, double *x){
    int   ret = -1;
    int   n_read = 0;
    int   i;
    double amplitude;
    char  header[100];
    FILE *f = fopen(path, "r");

    if (!f){
        perror(path);
        return -1;
    }
    if (!fgets(header, sizeof(header), f)){
        fprintf(stderr, "Error: %s is empty\n", path);
        goto cleanup;
    }
    while (fscanf(f, "%d,%lf", &i, &amplitude) == 2){
        if (i >= 0 && i < N_UTIL){
            x[i] = amplitude;
            n_read++;
        }
    }
    if (n_read == 0){
        fprintf(stderr, "Error: no valid sample in %s\n", path);
        goto cleanup;
    }
    if (n_read < N_UTIL)
        fprintf(stderr, "Warning: only %d/%d samples read from %s, the rest is 0\n",
                n_read, N_UTIL, path);
    ret = 0;

cleanup:
    fclose(f);
    return ret;
}

int read_candidates(const char *path, Cand *cand, int max){
    int   n = -1;
    char  header[100];
    FILE *f = fopen(path, "r");

    if (!f){
        perror(path);
        return -1;
    }
    if (!fgets(header, sizeof(header), f)){
        fprintf(stderr, "Error: %s is empty\n", path);
        goto cleanup;
    }
    n = 0;
    while (n < max && fscanf(f, "%d,%d,%lf", &cand[n].h, &cand[n].k, &cand[n].score) == 3)
        n++;
    if (n == 0)
        fprintf(stderr, "Error: no candidate in %s\n", path);

cleanup:
    fclose(f);
    return n;
}

int close_out(FILE *f, const char *path){
    if (fclose(f) != 0){
        perror(path);
        return -1;
    }
    return 0;
}
