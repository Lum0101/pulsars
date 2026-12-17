#ifndef DEDISP_LIB_H
#define DEDISP_LIB_H

#include "config.h"

// Reads signal.csv (channel,i,amplitude) into signal[N_CHANNEL][N]. Returns 0 on success.
int  read_raw(const char *path, float **signal);

// Dedisperses at a trial DM: out[t - MIN_UTIL] = sum over channels of signal[c][t + shift_c]
void dedisperse(float **signal, double dm, double *out);

#endif