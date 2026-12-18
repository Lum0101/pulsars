// Simulates a dispersed multi-channel pulsar signal with Gaussian noise -> FILE_SIGNAL
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "config.h"
#include "dedisp_lib.h"
#include "io_lib.h"

// Standard normal sample (Box-Muller)
static double gauss(void){
    double u1 = (rand() + 1.0) / (RAND_MAX + 2.0);      // in ]0, 1[: log(u1) is finite
    double u2 = (rand() + 1.0) / (RAND_MAX + 2.0);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * PI * u2);
}

int main(void)
{
    int    ret = 1;
    FILE  *f   = NULL;
    float **signal = alloc_signal();
    if (!signal) goto cleanup;

    srand(SEED);

    // Pulses emitted before the observation can still arrive in it (dispersion),
    // so the pulse train starts before sample 0.
    const int pre_margin = (MAX_DELAY + FIRST_PULSE_POS + PERIOD_INDEX - 1) / PERIOD_INDEX;

    // A Gaussian is negligible (~1.5e-8) beyond 6 sigma, far below the noise:
    // each pulse is only evaluated on +-half samples.
    const int half = (int)ceil(6.0 * PULSE_SIGMA);

    for (int c = 0; c < N_CHANNEL; c++){
        int shift = channel_shift(c, DM);

        // Pulse train, delayed by the dispersion of this channel
        for (int p = -pre_margin; FIRST_PULSE_POS + p * PERIOD_INDEX < N; p++){
            int center = FIRST_PULSE_POS + shift + p * PERIOD_INDEX;
            int i_min  = center - half;
            int i_max  = center + half;             // exclusive
            if (i_min < 0) i_min = 0;
            if (i_max > N) i_max = N;

            for (int i = i_min; i < i_max; i++){
                double x = (i - center) / PULSE_SIGMA;
                signal[c][i] += (float)exp(-0.5 * x * x);
            }
        }

        // Gaussian noise
        for (int i = 0; i < N; i++)
            signal[c][i] += (float)(NOISE_AMPLITUDE * gauss());
    }

    f = fopen(FILE_SIGNAL, "w");
    if (!f){
        perror(FILE_SIGNAL);
        goto cleanup;
    }
    fprintf(f, "channel,i,amplitude\n");
    for (int c = 0; c < N_CHANNEL; c++)
        for (int i = 0; i < N; i++)
            fprintf(f, "%d,%d,%f\n", c, i, signal[c][i]);

    int rc = close_out(f, FILE_SIGNAL);
    f = NULL;
    if (rc != 0) goto cleanup;

    ret = 0;

cleanup:
    if (f) fclose(f);
    free_signal(signal);
    return ret;
}
