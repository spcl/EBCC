#ifndef EBCC_FILL_H
#define EBCC_FILL_H
#include "ebcc_codec.h"
#include <math.h>

static inline int ebcc_is_fill(float value, float fill) {
    return value == fill || (isnan(value) && isnan(fill));
}

int ebcc_resolve_fill(const codec_config_t *config, float *fill);
float *ebcc_replace_fill(const float *data, const size_t dims[NDIMS], float fill);
size_t ebcc_append_fill_mask(uint8_t **stream, size_t size, const float *data, size_t count, float fill);
int ebcc_restore_fill(const uint8_t *trailer, size_t size, float *data, size_t count);
#endif
