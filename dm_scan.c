#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "config.h"
#include "dedisp_lib.h"
#include "fold_lib.h"

#define DM_MIN_SCAN  0.0
#define DM_MAX_SCAN  200.0              // physical prior, not tied to the injected DM
#define OVERSAMPLE   2.0                // DM steps per "one-sample shift"
#define FILE_DM_SNR  "dm_snr.csv"

int main(int argc, char **argv)
{
    // argc and argv are used to send arguments from the terminal, let's use the example ./dm_scan 124
    // argc contains the number of words in the command, here 2
    // argv contains the words of the command, here argv[0] = "./dm_scan" and argv[1] = "124"

    // 1. k from argv[1] (atoi), with a usage message if argc != 2
    // (atoi = ASCII To Integer)
    if (argc != 2){
        fprintf(stderr, "Usage: %s <k of the best candidate>\n", argv[0]);
        return 1;
    }
    int k = atoi(argv[1]);
    if (k <= 0){
        fprintf(stderr, "Error: invalid k\n");
        return 1;
    }

    // 2. Allocate signal (N_CHANNEL rows of N floats) and series (N_UTIL doubles)
    int     ret = 1;                    // 1 = error by default, set to 0 at the end
    Profile p;
    FILE   *out    = NULL;
    float **signal = calloc(N_CHANNEL, sizeof(float *));
    double *series = calloc(N_UTIL, sizeof(double));

    if (!signal || !series){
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

    out = fopen(FILE_DM_SNR, "w");
    if (!out){
        perror(FILE_DM_SNR);
        goto cleanup;
    }
    fprintf(out, "dm,snr\n");

    double best_dm  = 0.0;
    double best_P   = 0.0;
    double best_snr = -1e30;            // very low start value, so the first SNR always wins

    // 3. Read the raw signal
    if (read_raw(FILE_SIGNAL, signal) != 0) goto cleanup;

    // 4. DM step: DM change that shifts the lowest channel by one sample
    double dm_step = DT / (K_DM * (1.0 / ((double)F_MIN * F_MIN)
                             - 1.0 / ((double)F_REF * F_REF))) / OVERSAMPLE;

    // 5. Scan loop: the period is refined at EACH trial DM,
    //    so nothing depends on the injected DM anymore
    for (double dm = DM_MIN_SCAN; dm <= DM_MAX_SCAN; dm += dm_step){
        dedisperse(signal, dm, series);
        double P = refine_period(series, N_UTIL, k, &p);   // p = profile at the best P
        fprintf(out, "%f,%f\n", dm, p.snr);
        if (p.snr > best_snr){
            best_snr = p.snr;
            best_dm  = dm;
            best_P   = P;
        }
    }

    // 6. Print the result
    printf("Best DM = %.3f (SNR = %.1f), P = %.8f s, nominal DM = %.3f\n",
           best_dm, best_snr, best_P, (double)DM);

    ret = 0;

cleanup:
    if (out) fclose(out);

    if (signal){
        for (int c = 0; c < N_CHANNEL; c++)
            free(signal[c]);            // free(NULL) is harmless if allocation failed midway
        free(signal);
    }
    free(series);

    return ret;
}