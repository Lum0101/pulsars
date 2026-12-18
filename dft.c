// Spectrum of FILE_DEDISP -> FILE_MAGNITUDES
// Hann window + real-input FFT through ONE complex radix-2 FFT of size N/2
// (N_UTIL and N_UTIL/2 are powers of 2: checked at compile time in config.h).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include "config.h"
#include "io_lib.h"

int main(void)
{
    int    ret = 1;
    FILE  *f   = NULL;

    double *series     = calloc(N_UTIL, sizeof(double));            // dedispersed signal
    double *magnitudes = calloc(N_FREQ, sizeof(double));            // output spectrum |X[k]|
    double *w          = calloc(N_UTIL, sizeof(double));            // Hann weights
    double complex *x       = calloc(N_HALF, sizeof(double complex));   // packed signal, then spectrum (in place)
    double complex *twiddle = calloc(N_HALF, sizeof(double complex));   // W_N^k = exp(-2 pi i k / N), k < N/2

    double data_hann_product = 0.0;
    double hann_sum          = 0.0;

    if (!series || !magnitudes || !w || !x || !twiddle){
        fprintf(stderr, "Error: out of memory\n");
        goto cleanup;
    }

    if (read_series(FILE_DEDISP, series) != 0) goto cleanup;

    // Hann window, and Hann-weighted mean of the signal. Subtracting THIS mean
    // (not the plain one) makes sum(x') = 0, hence no residual 0 Hz component.
    for (int n = 0; n < N_UTIL; n++){
        w[n] = 0.5 * (1.0 - cos(2.0 * PI * n / (N_UTIL - 1)));
        data_hann_product += series[n] * w[n];
        hann_sum          += w[n];
    }
    double hann_mean = data_hann_product / hann_sum;

    // Windowed signal, packed directly: z[m] = x[2m] + i * x[2m+1]
    for (int m = 0; m < N_HALF; m++){
        double re = (series[2 * m]     - hann_mean) * w[2 * m];
        double im = (series[2 * m + 1] - hann_mean) * w[2 * m + 1];
        x[m] = re + I * im;
    }

    // ---- FFT of size N_HALF -------------------------------------------------

    for (int k = 0; k < N_HALF; k++)
        twiddle[k] = cexp(-2.0 * I * PI * (double)k / (double)N_UTIL);

    // Bit-reversal: the successive even/odd splittings leave the samples in the
    // order given by reversing the bits of their index.
    for (int i = 1, j = 0; i < N_HALF; i++){
        int bit = N_HALF >> 1;
        for (; j & bit; bit >>= 1)
            j ^= bit;
        j ^= bit;
        if (i < j){
            double complex t = x[i];
            x[i] = x[j];
            x[j] = t;
        }
    }

    // Butterflies: len = 2, 4, 8, ..., N_HALF
    for (int len = 2; len <= N_HALF; len <<= 1){
        int half   = len / 2;
        int stride = N_UTIL / len;      // W_len^k = W_N^(k * N/len): k * stride < N/2, always in the table
        for (int i = 0; i < N_HALF; i += len){
            for (int k = 0; k < half; k++){
                double complex u = x[i + k];
                double complex v = x[i + k + half] * twiddle[k * stride];
                x[i + k]        = u + v;
                x[i + k + half] = u - v;
            }
        }
    }

    // ---- Unpacking: spectrum of the real signal from Z = FFT(z) -------------
    // E[k] = (Z[k] + conj(Z[N_HALF-k])) / 2       (spectrum of the even samples)
    // O[k] = (Z[k] - conj(Z[N_HALF-k])) / (2i)    (spectrum of the odd samples)
    // X[k] = E[k] + W_N^k O[k]  and  X[N_HALF-k] = conj(E[k] - W_N^k O[k]),
    // so |X[k]| and |X[N_HALF-k]| share e and t: only k = 1 ... N_HALF/2 is visited.

    // k = 0 and k = N_HALF: purely real bins
    magnitudes[0]      = fabs(creal(x[0]) + cimag(x[0]));
    magnitudes[N_HALF] = fabs(creal(x[0]) - cimag(x[0]));

    for (int k = 1; k <= N_HALF / 2; k++){
        double complex zk = x[k];
        double complex zc = conj(x[N_HALF - k]);
        double complex e  = 0.5 * (zk + zc);
        double complex t  = twiddle[k] * (-0.5 * I * (zk - zc));    // W_N^k O[k], 1/(2i) = -i/2
        magnitudes[k]          = cabs(e + t);
        magnitudes[N_HALF - k] = cabs(e - t);
    }

    // ---- Output -------------------------------------------------------------
    f = fopen(FILE_MAGNITUDES, "w");
    if (!f){
        perror(FILE_MAGNITUDES);
        goto cleanup;
    }
    fprintf(f, "freq,magnitudes\n");
    for (int k = 0; k < N_FREQ; k++)
        fprintf(f, "%f,%f\n", (double)k / T_OBS, magnitudes[k]);

    int rc = close_out(f, FILE_MAGNITUDES);
    f = NULL;
    if (rc != 0) goto cleanup;

    ret = 0;

cleanup:
    if (f) fclose(f);
    free(series);
    free(magnitudes);
    free(w);
    free(x);
    free(twiddle);
    return ret;
}
