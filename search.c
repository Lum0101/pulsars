// Periodicity search: FILE_MAGNITUDES -> FILE_CAND
// Noise normalisation, harmonic summing, -ln(p) score, N_FOLD best candidates.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "config.h"
#include "io_lib.h"

#define N_STAGES      5             // harmonic counts tried: STAGES[]
#define N_CAND        8             // candidates kept per stage
#define SEP           3             // bins closer than SEP are the same peak
#define NORM_BLOCK    500           // block size (bins) of the noise normalisation
#define F_SEARCH_MIN  1.0           // lowest frequency searched (Hz)

static const int STAGES[N_STAGES] = {1, 2, 4, 8, 16};

static int cmp_double(const void *a, const void *b){
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

// Best score first
static int cmp_cand(const void *a, const void *b){
    double x = ((const Cand *)a)->score;
    double y = ((const Cand *)b)->score;
    return (x < y) - (x > y);
}

// -ln(p), p = probability that pure noise gives a sum >= S over h harmonics.
// S ~ Gamma(h, 1)  =>  p = exp(-S) * sum_{i<h} S^i / i!
static double neg_log_p(double S, int h){
    double term = 1.0, sum = 1.0;
    for (int i = 1; i < h; i++){
        term *= S / i;
        sum  += term;
    }
    return S - log(sum);
}

// Reads FILE_MAGNITUDES-like "freq,magnitudes" and stores the POWER in pw[N_FREQ]
static int read_power(const char *path, double *pw){
    int    ret = -1;
    int    n_read = 0;
    double freq, magnitude;
    char   header[100];
    FILE  *f = fopen(path, "r");

    if (!f){
        perror(path);
        return -1;
    }
    if (!fgets(header, sizeof(header), f)){
        fprintf(stderr, "Error: %s is empty\n", path);
        goto cleanup;
    }
    while (n_read < N_FREQ && fscanf(f, "%lf,%lf", &freq, &magnitude) == 2){
        pw[n_read++] = magnitude * magnitude;
    }
    if (n_read == 0){
        fprintf(stderr, "Error: no valid sample in %s\n", path);
        goto cleanup;
    }
    if (n_read < N_FREQ)
        fprintf(stderr, "Warning: only %d/%d samples read from %s, the rest is 0\n",
                n_read, N_FREQ, path);
    ret = 0;

cleanup:
    fclose(f);
    return ret;
}

int main(void)
{
    int    ret = 1;
    FILE  *f   = NULL;
    double *pw    = calloc(N_FREQ, sizeof(double));     // power spectrum, then normalised
    double *score = calloc(N_FREQ, sizeof(double));     // score of each bin k, for the current stage

    Cand all[N_STAGES * N_CAND];
    Cand sel[N_FOLD];
    int  n_all = 0, n_sel = 0;

    if (!pw || !score){
        fprintf(stderr, "Error: out of memory\n");
        goto cleanup;
    }

    if (read_power(FILE_MAGNITUDES, pw) != 0) goto cleanup;

    // ---- Noise normalisation ------------------------------------------------
    // Per block of NORM_BLOCK bins: for exponential noise of mean m the median
    // is m ln 2, so mean = median / ln 2. Dividing by it gives noise of mean 1
    // (robust to the peaks, unlike the plain mean).
    double tmp[NORM_BLOCK];
    for (int start = 0; start < N_FREQ; start += NORM_BLOCK){
        int len = (start + NORM_BLOCK <= N_FREQ) ? NORM_BLOCK : N_FREQ - start;

        memcpy(tmp, pw + start, len * sizeof(double));
        qsort(tmp, len, sizeof(double), cmp_double);
        double mean = tmp[len / 2] / log(2.0);

        for (int i = start; i < start + len; i++)
            pw[i] /= mean;
    }
    pw[0] = 0.0;                    // DC bin carries no periodicity

    // ---- Harmonic summing ---------------------------------------------------
    for (int s = 0; s < N_STAGES; s++){
        int h    = STAGES[s];
        int kmax = N_FREQ / h;                          // so that j * k < N_FREQ
        int kmin = (int)ceil(F_SEARCH_MIN * T_OBS);
        if (kmin < 1) kmin = 1;

        // 1. Score of each bin: -ln(p), corrected for the number of trials
        for (int k = kmin; k < kmax; k++){
            double S = 0.0;
            for (int j = 1; j <= h; j++)
                S += pw[j * k];
            score[k] = neg_log_p(S, h) - log((double)(kmax - kmin));
        }

        // 2. Keep the N_CAND best peaks. A peak spreads over several bins
        //    (Hann window): erase SEP bins on each side of each pick.
        for (int c = 0; c < N_CAND; c++){
            int best = kmin;
            for (int k = kmin; k < kmax; k++)
                if (score[k] > score[best]) best = k;

            all[n_all++] = (Cand){ .h = h, .k = best, .score = score[best] };

            for (int k = best - SEP; k <= best + SEP; k++)
                if (k >= kmin && k < kmax) score[k] = -1e30;    // very low: never picked again
        }
    }

    // ---- Final selection: best score first, no duplicates across stages -----
    qsort(all, n_all, sizeof(Cand), cmp_cand);
    for (int i = 0; i < n_all && n_sel < N_FOLD; i++){
        int dup = 0;
        for (int j = 0; j < n_sel; j++)
            if (abs(sel[j].k - all[i].k) <= SEP){
                dup = 1;
                break;
            }
        if (!dup) sel[n_sel++] = all[i];
    }

    // ---- Output (read by fold.c) --------------------------------------------
    f = fopen(FILE_CAND, "w");
    if (!f){
        perror(FILE_CAND);
        goto cleanup;
    }
    fprintf(f, "h,k,score\n");
    for (int i = 0; i < n_sel; i++)
        fprintf(f, "%d,%d,%.4f\n", sel[i].h, sel[i].k, sel[i].score);

    int rc = close_out(f, FILE_CAND);
    f = NULL;
    if (rc != 0) goto cleanup;

    ret = 0;

cleanup:
    if (f) fclose(f);
    free(pw);
    free(score);
    return ret;
}
