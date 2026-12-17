#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "config.h"
#include "fold_lib.h"


// Candidate read from candidates.csv
typedef struct { int h; int k; double score; } Cand;


// Reads the time series (i,amplitude). Returns the number of samples, or -1 on error.
int read_signal(const char *path, double *x, int n_max){
    int    ret = -1;
    FILE  *signal_file = NULL;

    char   header[100];
    int    sample_idx;
    int    n_samples = 0;            // highest sample index seen + 1
    float  amplitude;

    // Samples missing from the file stay at 0
    memset(x, 0, n_max * sizeof(double));

    signal_file = fopen(path, "r");
    if (!FILE_DEDISP){
        perror(path);
        goto cleanup;
    }

    // Skip header
    if (!fgets(header, sizeof(header), signal_file)){
        fprintf(stderr, "Error: %s is empty\n", path);
        goto cleanup;
    }

    while (fscanf(signal_file, "%d,%f", &sample_idx, &amplitude) == 2){
        if (sample_idx >= 0 && sample_idx < n_max){
            x[sample_idx] = amplitude;
            if (sample_idx + 1 > n_samples) n_samples = sample_idx + 1;
        }
    }

    ret = n_samples;                 // 0 if the file has no data

cleanup:
    if (signal_file) fclose(signal_file);
    return ret;
}

// Reads candidates.csv (skips the header). Returns the number of candidates.
int read_candidates(const char *path, Cand *cand, int n_max){
    int    ret = -1;
    FILE  *cand_file = NULL;

    char   header[100];
    int    n = 0;

    cand_file = fopen(path, "r");
    if (!cand_file){
        perror(path);
        goto cleanup;
    }

    // Skip header
    if (!fgets(header, sizeof(header), cand_file)){
        fprintf(stderr, "Error: %s is empty\n", path);
        goto cleanup;
    }

    while (n < n_max && fscanf(cand_file, "%d,%d,%lf", &cand[n].h, &cand[n].k, &cand[n].score) == 3)
        n++;

    ret = n;

cleanup:
    if (cand_file) fclose(cand_file);
    return ret;
}


int main(void){
    int     ret = 1;
    int     n_samples, n_cand;
    char    name[64];
    Cand    cand[N_FOLD];
    Profile p;

    double *x = malloc(N_UTIL * sizeof(double));
    if (!x){
        fprintf(stderr, "Error: out of memory\n");
        goto cleanup;
    }

    // Read the signal
    n_samples = read_signal(FILE_DEDISP, x, N_UTIL);
    if (n_samples <= 0) goto cleanup;
    if (n_samples != N_UTIL)
        fprintf(stderr, "Warning: %d/%d samples read, P = T_OBS / k may be off\n", n_samples, N_UTIL);

    // Read the candidates
    n_cand = read_candidates(FILE_CAND, cand, N_FOLD);
    if (n_cand <= 0){
        fprintf(stderr, "Error: no candidate read\n");
        goto cleanup;
    }

    // Fold each candidate and write its profile (profile_k<k>_h<h>.csv)
    for (int c = 0; c < n_cand; c++){
        double P = period_from_k(cand[c].k);

        fold(x, n_samples, P, &p);
        profile_snr(&p);

        snprintf(name, sizeof(name), "profiles/profile_k%d_h%d.csv", cand[c].k, cand[c].h);
        if (write_profile(name, &p) != 0) goto cleanup;

        printf("h=%d, k=%d, P=%.6f s, peak=%d, SNR=%.1f -> %s\n", cand[c].h, cand[c].k, P, p.peak, p.snr, name);
    }
    
    // Computes best snr and P at which the snr s best
    double best_P = refine_period(x, n_samples, cand[0].k, &p);  
    printf("best k = %d (refined: %.2f), best P = %.8f s, SNR = %.1f\n",
       cand[0].k, T_OBS / best_P, best_P, p.snr);

    // p now holds the profile at best_P: save it
    if (write_profile("profiles/profile_refined.csv", &p) != 0) goto cleanup;

    ret = 0;

cleanup:
    free(x);
    return ret;
}
