#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "fold_lib.h"
#include "io_lib.h"

// Circular distance between two bins (the profile is periodic)
static inline int circ_dist(int a, int b){
    int d = abs(a - b);
    return (d > NBINS / 2) ? NBINS - d : d;
}

void fold(const double *x, int n, double P, Profile *p){
    int count[NBINS];

    memset(p->prof, 0, sizeof(p->prof));
    memset(count, 0, sizeof(count));

    // Accumulate each sample in the bin of its pulse phase
    for (int i = 0; i < n; i++){
        double t   = (double)i * DT;
        int    bin = (int)(fmod(t, P) / P * NBINS);
        if (bin >= NBINS) bin = NBINS - 1;      // guard against rounding
        p->prof[bin] += x[i];
        count[bin]++;
    }

    // Sum -> mean
    for (int b = 0; b < NBINS; b++)
        if (count[b] > 0)
            p->prof[b] /= count[b];
}

int write_profile(const char *path, const Profile *p){
    FILE *f = fopen(path, "w");
    if (!f){
        perror(path);
        return -1;
    }
    for (int b = 0; b < NBINS; b++)
        fprintf(f, "%d,%f\n", b, p->prof[b]);
    return close_out(f, path);
}

// Off-pulse = bins at a circular distance > PULSE_HALF from the peak.
// SNR = sum(prof - baseline) over the on-pulse bins / (sigma * sqrt(W)).
void profile_snr(Profile *p){
    // 1. Peak: index of the largest bin
    int    peak = 0;
    double value_max = p->prof[0];
    for (int b = 1; b < NBINS; b++){
        if (p->prof[b] > value_max){
            peak = b;
            value_max = p->prof[b];
        }
    }
    p->peak = peak;

    // 2. Baseline and sigma on the off-pulse bins
    double sum = 0.0, sum2 = 0.0;
    int    n_off = 0;
    for (int b = 0; b < NBINS; b++){
        if (circ_dist(b, peak) > PULSE_HALF){
            sum  += p->prof[b];
            sum2 += p->prof[b] * p->prof[b];
            n_off++;
        }
    }
    if (n_off == 0){                    // cannot happen with NBINS >= 4, kept as a guard
        p->baseline = p->sigma = p->snr = 0.0;
        return;
    }
    p->baseline = sum / n_off;
    double var  = sum2 / n_off - p->baseline * p->baseline;
    p->sigma    = (var > 0.0) ? sqrt(var) : 0.0;

    // 3. Pulse area above the baseline, over W on-pulse bins
    double area = 0.0;
    int    W    = 0;
    for (int b = 0; b < NBINS; b++){
        if (circ_dist(b, peak) <= PULSE_HALF){
            area += p->prof[b] - p->baseline;
            W++;
        }
    }

    // 4. SNR
    p->snr = (p->sigma > 0.0) ? area / (p->sigma * sqrt((double)W)) : 0.0;
}

double refine_period(const double *x, int n, int k, Profile *p){
    double best_P   = period_from_k(k);
    double best_snr = -1e30;            // very low start value: the first SNR always wins

    for (int j = -REFINE_HALF_RANGE; j <= REFINE_HALF_RANGE; j++){
        double P_try = T_OBS / (k + j * REFINE_STEP);
        fold(x, n, P_try, p);
        profile_snr(p);
        if (p->snr > best_snr){
            best_snr = p->snr;
            best_P   = P_try;
        }
    }

    // p must describe the BEST period, not the last one tried
    fold(x, n, best_P, p);
    profile_snr(p);
    return best_P;
}
