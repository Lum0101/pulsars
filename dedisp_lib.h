#ifndef DEDISP_LIB_H
#define DEDISP_LIB_H

#include "config.h"

// Allocates a zeroed signal[N_CHANNEL][N]. Returns NULL on error (message printed)
float **alloc_signal(void);

// Frees what alloc_signal() returned (NULL and partial allocations are fine)
void free_signal(float **signal);

// Reads FILE_SIGNAL-like "channel,i,amplitude" into signal[N_CHANNEL][N]. Returns 0 or -1
int read_raw(const char *path, float **signal);

// Dedisperses at a trial DM: out[t - MIN_UTIL] = sum over channels of signal[c][t + shift_c]
// out must hold N_UTIL doubles
void dedisperse(float **signal, double dm, double *out);

#endif
