#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "config.h"

#define NBINS        128                          // number of bins in the folded profile
#define T_OBS        ((double)N_UTIL * DT)        // total observation time (s)
#define SIGNAL_FILE  "signal.csv"                 // dedispersed time series (i,amplitude)
#define CAND_FILE    "candidates.csv"             // written by search.c (h,k,score)
#define MAX_CAND     16
#define PULSE_HALF   (NBINS / 10)                 // half-width of the pulse mask (bins)

// Candidate read from candidates.csv
typedef struct { int h; int k; double score; } Cand;

// Folded profile + measured quantities
typedef struct {
    double prof[NBINS];     // mean profile (after division by count)
    double baseline;        // mean of the off-pulse region
    double sigma;           // std dev of the off-pulse region
    double snr;             // signal-to-noise ratio of the profile
    int    peak;            // index of the maximum bin
} Profile;

// Period from the search bin: P = T_OBS / k
static inline double period_from_k(int k) { return T_OBS / (double)k; }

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
    if (!signal_file){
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

// Folds x (n samples) at period P (s) into p->prof.
// Must accumulate in prof[] and count[], then divide.
void fold(const double *x, int n, double P, Profile *p){
    // TODO
}

// Fills baseline, sigma, snr and peak from p->prof.
// Off-pulse = bins at a circular distance > PULSE_HALF from the peak.
void profile_snr(Profile *p){
    // TODO
}

int main(void)
{
    // TODO
    return 0;
}
