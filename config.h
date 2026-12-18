#ifndef CONFIG_H
#define CONFIG_H

#include <math.h>

// ========================================================================== //
//  Shared parameters of the whole pipeline.
//  After any change here: `make clean && make` (every program depends on it).
// ========================================================================== //

// ---- Simulated observation -------------------------------------------------
#define DT               1e-3       // sampling time (s)
#define N                4155       // samples per channel = N_UTIL + MAX_DELAY (checked below)
#define N_CHANNEL        64
#define SEED             42         // fixed seed: the simulation is reproducible

#ifndef NOISE_AMPLITUDE             // can be overridden with -DNOISE_AMPLITUDE=...
#define NOISE_AMPLITUDE  1.0        // std dev of the Gaussian noise (per channel, per sample)
#endif

// ---- Simulated pulsar ------------------------------------------------------
#define PERIOD           0.033      // rotation period (s)
#define PERIOD_INDEX     ((int)(PERIOD / DT + 0.5))   // period in samples
#define FIRST_PULSE_POS  5          // position of the first pulse in the reference channel (samples)
#define PULSE_SIGMA      3.5        // Gaussian pulse std dev (samples), FWHM ~ 2.355 * sigma

// ---- Observing band and dispersion -----------------------------------------
#define F_MIN            1200.0     // lowest channel frequency (MHz)
#define F_MAX            1500.0     // highest channel frequency (MHz)
#define F_REF            F_MAX      // reference frequency: its delay is 0 (MHz)
#define K_DM             4148.8     // dispersion constant (MHz^2 pc^-1 cm^3 s)
#define DM               56.8       // injected dispersion measure (pc cm^-3)

// ---- Derived quantities ----------------------------------------------------
// Delay between F_MIN and F_REF at the injected DM (s), then in samples.
// MAX_DELAY is rounded UP, while channel_shift() TRUNCATES: every shift is
// therefore <= MAX_DELAY, and since t < N - MAX_DELAY the read index
// t + shift never exceeds N - 1 (even if DM or the band change).
#define DELAY_SPAN_S     (K_DM * DM * (1.0 / (F_MIN * F_MIN) - 1.0 / (F_REF * F_REF)))
#define MAX_DELAY        ((int)ceil(DELAY_SPAN_S / DT))

// Usable window after dedispersion (MAX_UTIL is exclusive)
#define MIN_UTIL         0
#define MAX_UTIL         (N - MAX_DELAY)
#define N_UTIL           (MAX_UTIL - MIN_UTIL)

// The radix-2 FFT needs a power of 2. N stays a plain literal; if DM, the band
// or DT change, this check fails at compile time and tells how to fix N.
_Static_assert(N_UTIL >= 4 && (N_UTIL & (N_UTIL - 1)) == 0,
               "N_UTIL = N - MAX_DELAY must be a power of 2 (>= 4): set N = 2^m + MAX_DELAY");

#define T_OBS            ((double)N_UTIL * DT)   // usable observation time (s)
#define N_HALF           (N_UTIL / 2)            // size of the complex FFT
#define N_FREQ           (N_HALF + 1)            // independent bins of the spectrum (0 ... N_HALF)

#ifndef PI
#define PI               3.14159265358979323846
#endif

// ---- Search ----------------------------------------------------------------
#define N_FOLD           10         // candidates kept by search.c and folded by fold.c

// ---- Files -----------------------------------------------------------------
#define FILE_SIGNAL      "signal.csv"        // channel,i,amplitude   (generate)
#define FILE_DEDISP      "dedispersed.csv"   // i,amplitude           (dedispersion)
#define FILE_MAGNITUDES  "magnitudes.csv"    // freq,magnitudes       (dft)
#define FILE_CAND        "candidates.csv"    // h,k,score             (search)
#define FILE_DM_SNR      "dm_snr.csv"        // dm,snr                (dm_scan)
#define DIR_PROFILES     "profiles"          // profile_k<k>_h<h>.csv (fold)

// ---- Channels --------------------------------------------------------------
// Frequency of channel c (MHz); channel 0 = F_MIN, channel N_CHANNEL-1 = F_MAX.
static inline double channel_freq(int c){
    return F_MIN + c * (F_MAX - F_MIN) / (N_CHANNEL - 1);
}

// Dispersion delay of channel c at a given DM, in samples (truncated).
// Single definition shared by generate.c and dedisperse() (dedispersion, dm_scan).
static inline int channel_shift(int c, double dm){
    double f       = channel_freq(c);
    double delta_t = K_DM * dm * (1.0 / (f * f) - 1.0 / (F_REF * F_REF));
    return (int)(delta_t / DT);
}

#endif
