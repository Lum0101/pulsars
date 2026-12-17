#include <stdio.h>
#include <stdlib.h>
#include "config.h"
#include "dedisp_lib.h"

int main(void)
{
    int     ret = 1;
    FILE   *dedispersed_file = NULL;

    float **signal      = calloc(N_CHANNEL, sizeof(float *));
    double *dedispersed = calloc(N_UTIL, sizeof(double));

    if (!signal || !dedispersed){
        fprintf(stderr, "Error: out of memory\n");
        goto cleanup;
    }
    for (int c = 0; c < N_CHANNEL; c++){
        signal[c] = calloc(N, sizeof(float));
        if (!signal[c]){
            fprintf(stderr, "Error: out of memory\n");
            goto cleanup;
        }
    }

    if (read_raw(FILE_SIGNAL, signal) != 0) goto cleanup;

    dedisperse(signal, DM, dedispersed);

    dedispersed_file = fopen(FILE_DEDISP, "w");
    if (!dedispersed_file){
        perror(FILE_DEDISP);
        goto cleanup;
    }
    fprintf(dedispersed_file, "i,amplitude\n");
    for (int t = 0; t < N_UTIL; t++)
        fprintf(dedispersed_file, "%d,%f\n", t, dedispersed[t]);

    ret = 0;

cleanup:
    if (dedispersed_file) fclose(dedispersed_file);
    if (signal){
        for (int c = 0; c < N_CHANNEL; c++) free(signal[c]);
        free(signal);
    }
    free(dedispersed);
    return ret;
}
