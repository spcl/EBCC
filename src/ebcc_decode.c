/* Version-2 and version-3 decoding and public stream-version dispatch. */
#include "ebcc_internal.h"
#include "ebcc_fill.h"
#include "ebcc_base.h"
#include "ebcc_residual.h"
#include "zstd.h"
#include "log.h"
#include <math.h>
#include <stdlib.h>

static int ebcc_validate_residual_header(const residual_header_t *header, size_t available) {
    return header->size <= available && header->raw_size <= SIZE_MAX &&
        ((!header->size && !header->raw_size && header->step == 0) ||
         (header->size && header->raw_size && isfinite(header->step) && header->step > 0));
}

static int ebcc_validate_header(ebcc_header_t *header, size_t payload_size, float lo, float hi) {
    if (header->version == 2) {
        header->mask_payload_size = 0; /* Raw residual size in v2. */
    } else if (header->version != EBCC_HEAD_VERSION) {
        log_error("Unsupported EBCC header version: %u", header->version);
        return 0;
    }
    if (header->flags & ~EBCC_HEADER_FLAGS_MASK) return 0;
    if (header->residual_payload_size > payload_size ||
            header->base_payload_size > payload_size - header->residual_payload_size ||
            header->mask_payload_size != payload_size - header->residual_payload_size - header->base_payload_size)
        return 0;
    if (header->flags & EBCC_HEADER_FLAG_FILL_MASK) {
        if (header->mask_payload_size <= sizeof(float)) return 0;
    } else if (header->mask_payload_size) return 0;

    size_t n = header->reserved;
    if (!n || n > EBCC_MAX_MCT_COMPONENTS || !isfinite(lo) || !isfinite(hi)) return 0;
    if (header->flags & EBCC_HEADER_FLAG_CONST_FIELD)
        return !(header->flags & ~(EBCC_HEADER_FLAG_CONST_FIELD | EBCC_HEADER_FLAG_FILL_MASK)) &&
                lo == hi && !header->residual_minval_bits && !header->residual_maxval_bits &&
                !header->residual_payload_size && header->base_payload_size == sizeof(uint64_t);
    if (!(hi > lo) || !isfinite(hi - lo) || !header->base_payload_size) return 0;
    return n == 1 || (header->residual_payload_size >= n * sizeof(residual_header_t) &&
            !header->residual_minval_bits && !header->residual_maxval_bits);
}

static size_t decode_field(const uint8_t *data, ebcc_header_t header, float lo, float hi, float **output) {
    size_t n = header.reserved;
    if (header.flags & EBCC_HEADER_FLAG_CONST_FIELD) {
        uint64_t count;
        memcpy(&count, data + sizeof(header), sizeof(count));
        if (count < n * EBCC_MIN_INTERNAL_IMAGE_DIM * EBCC_MIN_INTERNAL_IMAGE_DIM ||
                count > n * EBCC_MAX_INTERNAL_IMAGE_DIM * EBCC_MAX_INTERNAL_IMAGE_DIM ||
                count % n || count > SIZE_MAX / sizeof(float)) return 0;
        if (!*output) *output = malloc((size_t)count * sizeof(float));
        if (!*output) return 0;
        for (size_t i = 0; i < (size_t)count; ++i) (*output)[i] = lo;
        return (size_t)count;
    }
    size_t residual_end = sizeof(header) + (size_t)header.residual_payload_size;
    size_t directory_size = n > 1 ? n * sizeof(residual_header_t) : 0;

    size_t offset = sizeof(header) + directory_size;
    ebcc_residual_t residuals[EBCC_MAX_MCT_COMPONENTS] = {{0}};
    for (size_t c = 0; c < n; ++c) {
        residual_header_t rh = {0};
        if (n == 1) {
            rh.size = header.residual_payload_size;
            memcpy(&rh.step, &header.residual_minval_bits, sizeof(rh.step));
            if (rh.size) {
                size_t prefix = header.flags & EBCC_HEADER_FLAG_RESIDUAL_SAMPLE ? sizeof(double) : 0;
                if (rh.size <= prefix) return 0;
                rh.raw_size = ZSTD_getFrameContentSize(data + offset + prefix, (size_t)rh.size - prefix);
                if (rh.raw_size == ZSTD_CONTENTSIZE_ERROR || rh.raw_size == ZSTD_CONTENTSIZE_UNKNOWN) return 0;
            }
        } else {
            memcpy(&rh, data + sizeof(header) + c * sizeof(rh), sizeof(rh));
        }
        if (!ebcc_validate_residual_header(&rh, residual_end - offset)) return 0;
        residuals[c] = (ebcc_residual_t){(uint8_t *)data + offset,
                (size_t)rh.size, (size_t)rh.raw_size, rh.step};
        offset += (size_t)rh.size;
    }
    if (offset != residual_end) return 0;

    float *field = NULL;
    size_t h = 0, w = 0;
    int ok = ebcc_base_decode_components(data + residual_end, (size_t)header.base_payload_size,
            n, lo, hi, &field, &h, &w, (header.flags & EBCC_HEADER_FLAG_BASE_FIXED_QUANTIZATION) != 0);
    size_t dims[3] = {n, h, w}, plane = h * w;
    ok = ok && ebcc_dims_valid(dims);
    for (size_t c = 0; ok && c < n; ++c)
        ok = ebcc_residual_decode_mode(&residuals[c], h, w, field + c * plane,
                (header.flags & EBCC_HEADER_FLAG_RESIDUAL_SAMPLE) != 0);
    if (!ok) {
        free(field);
        return 0;
    }
    if (*output) {
        memcpy(*output, field, n * plane * sizeof(float));
        free(field);
    } else {
        *output = field;
    }
    return n * plane;
}

size_t ebcc_decode(uint8_t *data, size_t size, float **output) {
    assert_endianness();
    ebcc_header_t header;
    if (!data || !output || size < sizeof(header.magic)) return 0;
    if (memcmp(data, EBCC_HEADER_MAGIC, sizeof(header.magic)) != 0)
        return ebcc_decode_ver_0_1(data, size, output);
    if (size < sizeof(header)) return 0;
    memcpy(&header, data, sizeof(header));
    if (header.version == 1) return ebcc_decode_ver_0_1(data, size, output);
    float lo, hi;
    memcpy(&lo, &header.minval_bits, sizeof(lo));
    memcpy(&hi, &header.maxval_bits, sizeof(hi));
    if (!ebcc_validate_header(&header, size - sizeof(header), lo, hi)) return 0;
    if (!header.mask_payload_size) return decode_field(data, header, lo, hi, output);

    size_t mask_size = (size_t)header.mask_payload_size;
    float *field = NULL;
    size_t count = decode_field(data, header, lo, hi, &field);
    if (!count || !ebcc_restore_fill(data + (size - mask_size), mask_size, field, count)) {
        free(field);
        return 0;
    }
    if (*output) {
        memcpy(*output, field, count * sizeof(float));
        free(field);
    } else {
        *output = field;
    }
    return count;
}
