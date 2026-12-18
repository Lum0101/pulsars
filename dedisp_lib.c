#include <stdio.h>
#include <stdlib.h>
#include "dedisp_lib.h"

float **alloc_signal(void){
    float **signal = calloc(N_CHANNEL, sizeof(float *));
    if (signal){
        for (int c = 0; c < N_CHANNEL; c++){
            signal[c] = calloc(N, sizeof(float));
            if (!signal[c]){
                free_signal(signal);
                signal = NULL;
                break;
            }
        }
    }
    if (!signal)
        fprintf(stderr, "Error: out of memory\n");
    return signal;
}

void free_signal(float **signal){
    if (!signal) return;
    for (int c = 0; c < N_CHANNEL; c++)
        free(signal[c]);                // free(NULL) is harmless
    free(signal);
}

int read_raw(const char *path, float **signal){
    int   ret = -1;
    int   n_read = 0;
    int   channel, i;
    float amplitude;
    char  header[100];
    FILE *f = fopen(path, "r");

    if (!f){
        perror(path);
        return -1;
    }
    if (!fgets(header, sizeof(header), f)){
        fprintf(stderr, "Error: %s is empty\n", path);
        goto cleanup;
    }
    while (fscanf(f, "%d,%d,%f", &channel, &i, &amplitude) == 3){
        if (channel >= 0 && channel < N_CHANNEL && i >= 0 && i < N){
            signal[channel][i] = amplitude;
            n_read++;
        }
    }
    if (n_read == 0){
        fprintf(stderr, "Error: no valid sample in %s\n", path);
        goto cleanup;
    }
    if (n_read < N_CHANNEL * N)
        fprintf(stderr, "Warning: only %d/%d samples read from %s, the rest is 0\n",
                n_read, N_CHANNEL * N, path);
    ret = 0;

cleanup:
    fclose(f);
    return ret;
}

void dedisperse(float **signal, double dm, double *out){
    for (int t = 0; t < N_UTIL; t++)
        out[t] = 0.0;

    for (int c = 0; c < N_CHANNEL; c++){
        int shift = channel_shift(c, dm);       // computed once per channel

        for (int t = MIN_UTIL; t < MAX_UTIL; t++){
            int idx = t + shift;
            if (idx >= 0 && idx < N)
                out[t - MIN_UTIL] += signal[c][idx];
        }
    }
}
