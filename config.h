#ifndef CONFIG_H
#define CONFIG_H

#include <math.h>

// Simulation parameters
#define DT              1e-3f
#define N               4155    // = 4096 + MAX_DELAY (59), so that N_UTIL = 4096 (see the check below)
#define FIRST_PULSE_POS 5
#define PULSE_SIGMA 3.5f    // Gaussian standard deviation (samples), FWHM ≈ 2.355 * sigma
#define N_CHANNEL       64

#define F_MIN           1200.0f
#define F_MAX           1500.0f
#define F_REF           F_MAX

#define K_DM            4148.8f
#define DM              56.8f

#define SEED            42

#define PERIOD          0.033f
#define PERIOD_INDEX    ((int)(PERIOD / DT + 0.5f))

#ifndef NOISE_AMPLITUDE
#define NOISE_AMPLITUDE 1.0f
#endif

#define DELAY_SPAN_S   (K_DM * DM * (1.0f / \
            (F_MIN * F_MIN) - 1.0f / (F_MAX * F_MAX)))
// Total dispersion delay across the band, in samples.
// MAX_DELAY is rounded UP (ceilf), while each channel shift in generate.c and
// dedispersion.c is TRUNCATED ((int) cast). Every shift is therefore <= MAX_DELAY,
// and since t < N - MAX_DELAY, the read index t + shift never exceeds N - 1.
// This holds even if DM or the band change. Cost: at most one usable sample.
#define MAX_DELAY      ((int)ceilf(DELAY_SPAN_S / DT))

// Useful observation window (MAX_UTIL is exclusive)
#define MIN_UTIL       0
#define MAX_UTIL       (N - MAX_DELAY)
#define N_UTIL         (MAX_UTIL - MIN_UTIL)

// N is kept a plain literal (usable for file-scope array sizes). If DM, the band
// or DT change, MAX_DELAY changes too: this check then fails at compile time and
// tells which N to use, so that N_UTIL stays a power of 2.
_Static_assert(N_UTIL > 0 && (N_UTIL & (N_UTIL - 1)) == 0,
               "N_UTIL = N - MAX_DELAY must be a power of 2: set N = 2^m + MAX_DELAY");

#ifndef PI
#define PI 3.14159265358979323846
#endif

#define T_OBS     ((double)N_UTIL * DT)
#define N_HALF    (N_UTIL / 2)        // remplace M
#define N_FREQ    (N_HALF + 1)        // remplace NB_K

#define N_FOLD    10                  // nombre de candidats gardés

#define FILE_SIGNAL      "signal.csv"
#define FILE_DEDISP      "dedispersed.csv"
#define FILE_MAGNITUDES  "magnitudes.csv"
#define FILE_CAND        "candidates.csv"

// Dispersion shift of channel c for a given DM, in samples (truncated).
// Single definition shared by generate.c, dedispersion.c and dm_scan.c.
static inline int channel_shift(int c, double dm){
    double f_c     = F_MIN + c * (F_MAX - F_MIN) / (N_CHANNEL - 1);
    double delta_t = K_DM * dm * (1.0 / (f_c * f_c) - 1.0 / ((double)F_REF * F_REF));
    return (int)(delta_t / DT);
}


#endif