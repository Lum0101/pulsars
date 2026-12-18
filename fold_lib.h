#ifndef FOLD_LIB_H
#define FOLD_LIB_H

#include "config.h"

// Bins of the folded profile. Keep NBINS <~ P / DT: with more bins than samples
// per period, some bins stay empty (32 bins for the 33-sample simulated period).
#define NBINS        32
#define PULSE_HALF   (NBINS / 4)    // on-pulse region = bins within PULSE_HALF of the peak

// Refinement of the period around T_OBS / k: k + j * REFINE_STEP, |j| <= REFINE_HALF_RANGE
#define REFINE_STEP        0.05
#define REFINE_HALF_RANGE  10

// Folded profile + measured quantities
typedef struct {
    double prof[NBINS];     // mean profile (sum per bin / count per bin)
    double baseline;        // mean of the off-pulse bins
    double sigma;           // std dev of the off-pulse bins
    double snr;             // signal-to-noise ratio of the profile
    int    peak;            // index of the maximum bin
} Profile;

// Period from the search bin: P = T_OBS / k
static inline double period_from_k(int k){
    return T_OBS / (double)k;
}

// Folds x (n samples) at period P (s) into p->prof
void fold(const double *x, int n, double P, Profile *p);

// Fills peak, baseline, sigma and snr from p->prof
void profile_snr(Profile *p);

// Writes the profile as "bin,value" lines. Returns 0 or -1
int write_profile(const char *path, const Profile *p);

// Sweeps P = T_OBS / (k + j * REFINE_STEP) and returns the P with the best SNR;
// p describes the profile folded at that P
double refine_period(const double *x, int n, int k, Profile *p);

#endif
