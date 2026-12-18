// DM scan: dedisperses FILE_SIGNAL at many trial DMs and folds each result at the
// period of candidate k (refined at every DM, so nothing depends on the injected DM).
// Usage: ./dm_scan <k>      (k = bin of the best candidate, see candidates.csv)
// Writes FILE_DM_SNR ("dm,snr") and prints the best DM.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "config.h"
#include "dedisp_lib.h"
#include "fold_lib.h"
#include "io_lib.h"

#define DM_MIN_SCAN  0.0
#define DM_MAX_SCAN  200.0          // physical prior, not tied to the injected DM
#define OVERSAMPLE   2.0            // DM steps per "one-sample shift" of the lowest channel

int main(int argc, char **argv)
{
    // argc = number of words of the command line, argv[] = the words themselves:
    // for "./dm_scan 124", argc = 2, argv[0] = "./dm_scan", argv[1] = "124".
    if (argc != 2){
        fprintf(stderr, "Usage: %s <k of the best candidate>\n", argv[0]);
        return 1;
    }
    char *end;
    long  k = strtol(argv[1], &end, 10);
    if (*end != '\0' || k <= 0 || k >= N_FREQ){
        fprintf(stderr, "Error: invalid k '%s' (expected an integer in 1 ... %d)\n",
                argv[1], N_FREQ - 1);
        return 1;
    }

    int     ret = 1;
    FILE   *f   = NULL;
    Profile p;
    float **signal = alloc_signal();
    double *series = calloc(N_UTIL, sizeof(double));

    double best_dm  = 0.0;
    double best_P   = 0.0;
    double best_snr = -1e30;            // very low start value: the first SNR always wins

    if (!signal || !series){
        fprintf(stderr, "Error: out of memory\n");
        goto cleanup;
    }

    if (read_raw(FILE_SIGNAL, signal) != 0) goto cleanup;

    f = fopen(FILE_DM_SNR, "w");
    if (!f){
        perror(FILE_DM_SNR);
        goto cleanup;
    }
    fprintf(f, "dm,snr\n");

    // DM step: the DM change that shifts the lowest channel by one sample, / OVERSAMPLE
    double dm_step = DT / (K_DM * (1.0 / ((double)F_MIN * F_MIN)
                                 - 1.0 / ((double)F_REF * F_REF))) / OVERSAMPLE;

    for (double dm = DM_MIN_SCAN; dm <= DM_MAX_SCAN; dm += dm_step){
        dedisperse(signal, dm, series);
        double P = refine_period(series, N_UTIL, (int)k, &p);   // p = profile at the best P
        fprintf(f, "%f,%f\n", dm, p.snr);
        if (p.snr > best_snr){
            best_snr = p.snr;
            best_dm  = dm;
            best_P   = P;
        }
    }

    int rc = close_out(f, FILE_DM_SNR);
    f = NULL;
    if (rc != 0) goto cleanup;

    printf("Best DM = %.3f (SNR = %.1f), P = %.8f s, nominal DM = %.3f\n",
           best_dm, best_snr, best_P, (double)DM);

    ret = 0;

cleanup:
    if (f) fclose(f);
    free_signal(signal);
    free(series);
    return ret;
}
