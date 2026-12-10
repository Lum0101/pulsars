#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "config.h"

#define NBINS        128                          // number of bins in the folded profile
#define T_OBS        ((double)N_UTIL * DT)        // total observation time (s)
#define SIGNAL_FILE  "dedispersed.csv"                 // dedispersed time series (i,amplitude)
#define CAND_FILE    "candidates.csv"             // written by search.c (h,k,score)
#define MAX_CAND     16
#define PULSE_HALF   (NBINS / 4)                 // half-width of the pulse mask (bins)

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
    int count[NBINS];
    int bin;
    double t;
    // Set prof[] and count[] to all 0
    memset(p->prof, 0, sizeof(p->prof));
    memset(count, 0, sizeof(count));

    for (int i = 0; i < n; i++){
        t = i * DT;
        bin = (int)(fmod(t,P) / P * NBINS);
        if (bin>=NBINS) bin = NBINS - 1;
        p->prof[bin] += x[i];
        count[bin]++;
    }

    for (int b = 0; b < NBINS; b++){
        if (count[b] > 0)
            p->prof[b] /= count[b];
    }
}

// Writes the profile as "bin,value" lines. Returns 0 on success, -1 on error.
int write_profile(const char *path, const Profile *p){
    FILE *f = fopen(path, "w");
    if (!f){
        perror(path);
        return -1;
    }
    for (int b = 0; b < NBINS; b++)
        fprintf(f, "%d,%f\n", b, p->prof[b]);
    fclose(f);
    return 0;
}

// Circular distance between two bins (the profile is periodic)
static inline int circ_dist(int a, int b){
    int d = abs(a - b);
    return (d > NBINS / 2) ? NBINS - d : d;
}

// Fills baseline, sigma, snr and peak from p->prof.
// Off-pulse = bins at a circular distance > PULSE_HALF from the peak.
void profile_snr(Profile *p){
    // 1. Peak : index of the largest bin
    int index_max = 0;
    double value_max  = p->prof[0];

    for (int b = 0; b < NBINS; b ++){
        if (p->prof[b] >= value_max){
            index_max = b;
            value_max = p->prof[b];
        }
    }
    p->peak = index_max;
    
    // 2. Baseline and sigma, computed on the OFF-Pulse bins only
    double sum = 0.0f;
    double sum2 = 0.0f;
    int count_off_pulse = 0;
    for (int b = 0; b < NBINS; b++){
        // Check if bin b is off-pulse
        if (circ_dist(b, p->peak) > PULSE_HALF){
            count_off_pulse++;
            sum  += p->prof[b];
            sum2 += p->prof[b] * p->prof[b];
       }
    }
    p->baseline = sum / count_off_pulse;
    double var  = sum2 / count_off_pulse - p->baseline * p->baseline;
    p->sigma    = (var > 0.0) ? sqrt(var) : 0.0;

    // 3. Pulse area
    double S = 0.0;
    int W    = 0;
    for (int b = 0; b < NBINS; b++){
        // Check if bin b if on-pulse
        if (circ_dist(b, p->peak) <= PULSE_HALF){
            S += p->prof[b] - p->baseline;
            W++;
        }
    }

    // 4. SNR
    p->snr = (p->sigma > 0.0) ?  S / (p->sigma * sqrt((double)W)) : 0.0;
}

int main(void)
{
    int     ret = 1;
    int     n_samples, n_cand;
    char    name[64];
    Cand    cand[MAX_CAND];
    Profile p;

    double *x = malloc(N_UTIL * sizeof(double));
    if (!x){
        fprintf(stderr, "Error: out of memory\n");
        goto cleanup;
    }

    // Read the signal
    n_samples = read_signal(SIGNAL_FILE, x, N_UTIL);
    if (n_samples <= 0) goto cleanup;
    if (n_samples != N_UTIL)
        fprintf(stderr, "Warning: %d/%d samples read, P = T_OBS / k may be off\n", n_samples, N_UTIL);

    // Read the candidates
    n_cand = read_candidates(CAND_FILE, cand, MAX_CAND);
    if (n_cand <= 0){
        fprintf(stderr, "Error: no candidate read\n");
        goto cleanup;
    }

    // Fold each candidate and write its profile (profile_k<k>_h<h>.csv)
    for (int c = 0; c < n_cand; c++){
        double P = period_from_k(cand[c].k);

        fold(x, n_samples, P, &p);
        profile_snr(&p);

        snprintf(name, sizeof(name), "profile_k%d_h%d.csv", cand[c].k, cand[c].h);
        if (write_profile(name, &p) != 0) goto cleanup;

        printf("h=%d, k=%d, P=%.6f s, peak=%d, SNR=%.1f -> %s\n", cand[c].h, cand[c].k, P, p.peak, p.snr, name);
    }
    ret = 0;

cleanup:
    free(x);
    return ret;
}
