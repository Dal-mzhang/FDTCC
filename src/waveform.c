#include "waveform.h"
#include <math.h>
#include <string.h>
static WaveReader waveform_reader = NULL;
void fdtcc_set_reader(WaveReader reader) { waveform_reader = reader; }
float *fdtcc_alloc_samples(int count)
{
    if (count <= 0) return NULL;
    return malloc((size_t)count * sizeof(float));
}
float *read_waveform(const char *path, WaveHeader *header, double begin, double end)
{
    memset(header, 0, sizeof(*header));
    if (!waveform_reader || !isfinite(begin) || !isfinite(end) || end <= begin)
        return NULL;
    return waveform_reader(path, begin, end, &header->delta, &header->npts);
}
