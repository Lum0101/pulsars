#ifndef FOLD_LIB_H
#define FOLD_LIB_H

#include "config.h"

#define NBINS        32
#define PULSE_HALF   (NBINS / 4)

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

void fold(const double *x, int n, double P, Profile *p);
void profile_snr(Profile *p);
int  write_profile(const char *path, const Profile *p);
// fold_lib.h
// Sweeps P around T_OBS / k (k - 0.5 ... k + 0.5) and returns the P with the best SNR.
double refine_period(const double *x, int n, int k, Profile *p);

#endif
