// Dedisperses FILE_SIGNAL at the nominal DM and sums the channels -> FILE_DEDISP
#include <stdio.h>
#include <stdlib.h>
#include "config.h"
#include "dedisp_lib.h"
#include "io_lib.h"

int main(void)
{
    int     ret = 1;
    FILE   *f   = NULL;
    float **signal      = alloc_signal();
    double *dedispersed = calloc(N_UTIL, sizeof(double));

    if (!signal || !dedispersed){
        fprintf(stderr, "Error: out of memory\n");
        goto cleanup;
    }

    if (read_raw(FILE_SIGNAL, signal) != 0) goto cleanup;

    dedisperse(signal, DM, dedispersed);

    f = fopen(FILE_DEDISP, "w");
    if (!f){
        perror(FILE_DEDISP);
        goto cleanup;
    }
    fprintf(f, "i,amplitude\n");
    for (int t = 0; t < N_UTIL; t++)
        fprintf(f, "%d,%f\n", t, dedispersed[t]);

    int rc = close_out(f, FILE_DEDISP);
    f = NULL;
    if (rc != 0) goto cleanup;

    ret = 0;

cleanup:
    if (f) fclose(f);
    free_signal(signal);
    free(dedispersed);
    return ret;
}
