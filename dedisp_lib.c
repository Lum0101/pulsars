#include <stdio.h>
#include "dedisp_lib.h"

int read_raw(const char *path, float **signal){
    int   ret = -1;
    FILE *f = fopen(path, "r");
    if (!f){
        perror(path);
        return -1;
    }

    char  header[100];
    int   channel, i;
    float amplitude;

    if (!fgets(header, sizeof(header), f)){
        fprintf(stderr, "Error: %s is empty\n", path);
        goto cleanup;
    }
    while (fscanf(f, "%d,%d,%f", &channel, &i, &amplitude) == 3){
        if (channel >= 0 && channel < N_CHANNEL && i >= 0 && i < N)
            signal[channel][i] = amplitude;
    }
    ret = 0;

cleanup:
    fclose(f);
    return ret;
}

void dedisperse(float **signal, double dm, double *out){
    for (int t = 0; t < N_UTIL; t++) out[t] = 0.0;

    for (int c = 0; c < N_CHANNEL; c++){
        int shift = channel_shift(c, dm);       // computed once per channel

        for (int t = MIN_UTIL; t < MAX_UTIL; t++){
            int idx = t + shift;
            if (idx >= 0 && idx < N)
                out[t - MIN_UTIL] += signal[c][idx];
        }
    }
}