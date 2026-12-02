#include "ebcc_fill.h"
#include "ebcc_internal.h"
#include "log.h"
#include "zstd.h"
#include <ctype.h>
#include <errno.h>
#include <stdlib.h>

int ebcc_resolve_fill(const codec_config_t *config, float *fill) {
    const char *env = getenv("EBCC_FILL_VALUE");
    if (env) {
        char *end;
        errno = 0;
        float parsed = strtof(env, &end);
        if (end != env) {
            while (isspace((unsigned char)*end)) ++end;
            if (!*end && !(errno == ERANGE && (isinf(parsed) || parsed == 0))) {
                if (config->has_fill_value)
                    log_warn("EBCC_FILL_VALUE overrides the configured fill value for compression");
                *fill = parsed;
                return 1;
            }
        }
        log_warn("Ignoring invalid EBCC_FILL_VALUE '%s'", env);
    }
    if (!config->has_fill_value) return 0;
    *fill = config->fill_value;
    return 1;
}

/* The separable city-block distance transform carries the nearest sample
 * along with its distance. The largest possible distance is below 4220. */
float *ebcc_replace_fill(const float *data, const size_t dims[NDIMS], float fill) {
    size_t count = dims[0] * dims[1] * dims[2];
    float *values = malloc(count * sizeof(*values));
    uint16_t *distance = malloc(count * sizeof(*distance));
    if (!values || !distance) {
        free(values);
        free(distance);
        return NULL;
    }
    memcpy(values, data, count * sizeof(*values));
    for (size_t i = 0; i < count; ++i)
        distance[i] = ebcc_is_fill(data[i], fill) ? UINT16_MAX : 0;

    size_t stride = 1;
    for (size_t axis = NDIMS; axis-- > 0;) {
        size_t span = dims[axis] * stride;
        for (size_t start = 0; start < count; start += span) {
            for (size_t i = start + stride; i < start + span; ++i) {
                if (distance[i - stride] + 1 < distance[i]) {
                    distance[i] = distance[i - stride] + 1;
                    values[i] = values[i - stride];
                }
            }
            for (size_t i = start + span - stride; i-- > start;) {
                if (distance[i + stride] + 1 < distance[i]) {
                    distance[i] = distance[i + stride] + 1;
                    values[i] = values[i + stride];
                }
            }
        }
        stride = span;
    }
    free(distance);
    return values;
}

/* The ordinary EBCC payload lengths locate this optional trailer:
 * float32 fill value, then one Zstd frame of ceil(count / 8) LSB-first bits. */
size_t ebcc_append_fill_mask(uint8_t **stream, size_t size, const float *data, size_t count, float fill) {
    size_t bytes = (count + 7) / 8;
    size_t bound = ZSTD_compressBound(bytes);
    if (size > SIZE_MAX - sizeof(fill) || bound > SIZE_MAX - size - sizeof(fill)) return 0;
    uint8_t *mask = calloc(bytes, 1);
    if (!mask) return 0;
    for (size_t i = 0; i < count; ++i)
        if (ebcc_is_fill(data[i], fill)) mask[i / 8] |= 1u << (i % 8);

    uint8_t *out = realloc(*stream, size + sizeof(fill) + bound);
    if (!out) {
        free(mask);
        return 0;
    }
    *stream = out;
    memcpy(out + size, &fill, sizeof(fill));
    size_t packed = ZSTD_compress(out + size + sizeof(fill), bound, mask, bytes, 1);
    free(mask);
    if (ZSTD_isError(packed)) return 0;
    uint64_t mask_payload_size = sizeof(fill) + packed;
    memcpy(out + offsetof(ebcc_header_t, mask_payload_size), &mask_payload_size, sizeof(mask_payload_size));
    out[offsetof(ebcc_header_t, flags)] |= EBCC_HEADER_FLAG_FILL_MASK;
    return size + (size_t)mask_payload_size;
}

int ebcc_restore_fill(const uint8_t *trailer, size_t size, float *data, size_t count) {
    float fill;
    if (size <= sizeof(fill)) return 0;
    memcpy(&fill, trailer, sizeof(fill));
    size_t bytes = (count + 7) / 8;
    uint8_t *mask = malloc(bytes);
    if (!mask) return 0;
    size_t unpacked = ZSTD_decompress(mask, bytes, trailer + sizeof(fill), size - sizeof(fill));
    if (unpacked == bytes) {
        for (size_t i = 0; i < count; ++i)
            if (mask[i / 8] & (1u << (i % 8))) data[i] = fill;
    }
    free(mask);
    return unpacked == bytes;
}
