#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "fold_lib.h"


// Circular ditance between two bins (the profile is periodic)
static inline int circ_dist(int a, int b){
    int d = abs(a - b);
    return (d > NBINS / 2) ? NBINS - d : d;
}


//---------------------------------------------------------------------------//


// Folds x (n samples) at period P (s) into p->prof.
// Must accumulate in prof[] and count[], the devide.
void fold(const double *x, int n, double P, Profile *p){
    int count[NBINS];
    int bin;
    double t;

    // Set prof[] and count[] to all 0
    memset(p->prof, 0, sizeof(p->prof));
    memset(count, 0, sizeof(count));

    for (int i = 0; i < n; i++){
        t = (double)i * DT;
        bin = (int)(fmod(t,P) / P * NBINS);
        if (bin >= NBINS) bin = NBINS - 1;
        p->prof[bin] += x[i];
        count[bin]++;
    }

    for (int b = 0; b < NBINS; b++){
        if (count[b] > 0)
            p->prof[b] /= count[b];
    }
}


//---------------------------------------------------------------------------//


// Writes the profile as "bin,value" lines. Returns 0 on succes, -1 on error.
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


//---------------------------------------------------------------------------//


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


// ------------------------------------------------------------------------- //


// fold_lib.h
// Sweeps P around T_OBS / k (k - 0.5 ... k + 0.5) and returns the P with the best SNR.
double refine_period(const double *x, int n, int k, Profile *p){
    double best_P = period_from_k(k), best_snr = -1e30;

    for (int j = -10; j <= 10; j++){
        double P_try = T_OBS / (k + j * 0.05);
        fold(x, n, P_try, p);
        profile_snr(p);
        if (p->snr > best_snr){ best_snr = p->snr; best_P = P_try; }
    }

    // p must describe the BEST period, not the last one tried
    fold(x, n, best_P, p);
    profile_snr(p);

    return best_P;
}
