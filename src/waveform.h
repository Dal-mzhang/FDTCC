#ifndef FDTCC_WAVEFORM_H
#define FDTCC_WAVEFORM_H
#include <stdlib.h>
typedef struct { float delta; int npts; } WaveHeader;
typedef float *(*WaveReader)(const char *, double, double, float *, int *);
void fdtcc_set_reader(WaveReader reader);
float *fdtcc_alloc_samples(int count);
float *read_waveform(const char *path, WaveHeader *header, double begin, double end);
#endif
