#include "h5z_ebcc.h"
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#include "log.h"

static size_t H5Z_filter_ebcc(unsigned int flags, size_t cd_nelmts, const unsigned int cd_values[], size_t nbytes, size_t *buf_size, void **buf);

/*static htri_t can_apply_ebcc(hid_t dcpl_id, hid_t type_id, hid_t space_id);*/


const H5Z_class2_t H5Z_EBCC[1] = {{
    H5Z_CLASS_T_VERS,               /* H5Z_class_t version */
    (H5Z_filter_t) H5Z_FILTER_EBCC,  /* Filter id number             */
    1,                              /* encoder_present flag (set to true) */
    1,                              /* decoder_present flag (set to true) */
    "HDF5 EBCC filter L&L",         /* Filter name for debugging    */
    NULL,                           /* The "can apply" callback     */
#ifdef EBCC_HDF5_ENHANCED
    ebcc_set_local,
#else
    NULL,                           /* The "set local" callback     */
#endif
    (H5Z_func_t) H5Z_filter_ebcc,    /* The actual filter function   */
}};



EBCC_API H5PL_type_t H5PLget_plugin_type(void) { return H5PL_TYPE_FILTER; }
EBCC_API const void *H5PLget_plugin_info(void) { return H5Z_EBCC; }

float uint_ptr_to_float(const unsigned int *ptr) {
    return *((float *) ptr);
}

float uint_ptr_to_double(const unsigned int *ptr) {
    return *((double *) ptr);
}

EBCC_API void populate_config(codec_config_t *config, size_t cd_nelmts, const unsigned int cd_values[], size_t buf_size) {
    size_t user_count = ebcc_user_cd_count(cd_nelmts, cd_values);
    if (!user_count) {
        log_error("Invalid EBCC filter arguments");
        memset(config, 0, sizeof(*config));
        return;
    }
    config->has_fill_value = cd_nelmts > user_count;
    config->fill_value = 0;
    if (config->has_fill_value)
        memcpy(&config->fill_value, &cd_values[user_count], sizeof(config->fill_value));

    for (size_t i = 0; i < NDIMS; ++i) {
        config->chunk_dims[i] = 0;
    }

    size_t tile_height = cd_values[0];
    size_t tile_width = cd_values[1];

    if (tile_height < EBCC_MIN_INTERNAL_IMAGE_DIM || tile_width < EBCC_MIN_INTERNAL_IMAGE_DIM ||
            tile_height > EBCC_MAX_INTERNAL_IMAGE_DIM ||
            tile_width > EBCC_MAX_INTERNAL_IMAGE_DIM) {
        log_fatal("Tile size %lu x %lu is invalid, each dimension must be between %d and %d",
                tile_height, tile_width, EBCC_MIN_INTERNAL_IMAGE_DIM, EBCC_MAX_INTERNAL_IMAGE_DIM);
        exit(1);
    }

    size_t tile_size = tile_height * tile_width;
    config->dims[0] = buf_size / sizeof(float);
    if (config->dims[0] < tile_size) {
        log_fatal("Buffer size %lu is smaller than the tile size %lu x %lu = %lu", config->dims[0], tile_height, tile_width, tile_size);
        exit(1);
    }
    if (config->dims[0] % tile_size != 0) {
        log_fatal("Buffer size %lu is not divisible by the tile size %lu x %lu = %lu", config->dims[0], tile_height, tile_width, tile_size);
        exit(1);
    }
    for (size_t i = 0; i < 2; ++i) {
        size_t cur = cd_values[i];
        config->dims[0] /= cur;
        config->dims[i + 1] = cur;
    }
    if (config->dims[0] > EBCC_MAX_MCT_COMPONENTS) {
        log_fatal("EBCC MCT supports at most %d leading components per chunk", EBCC_MAX_MCT_COMPONENTS);
        exit(1);
    }

    config->base_cr = uint_ptr_to_float(&cd_values[2]);
    config->residual_compression_type = (residual_t) cd_values[3];
    switch (config->residual_compression_type) {
        case FIXED_CR:
            assert(user_count == 4);
            break;
        case MAX_ERROR:
        case RELATIVE_ERROR:
            assert(user_count == 5);
            config->error = uint_ptr_to_float(&cd_values[4]);
            break;
    }
}

/* can_apply func*/
/* need hdf5_dl.c from hdf5plugins*/
/*
static htri_t can_apply_ebcc(hid_t dcpl_id, hid_t type_id, hid_t space_id) {
    H5D_layout_t layout;
    H5T_class_t class;
    htri_t is_float;
    htri_t not_1d;
    htri_t is_chunked;

    layout = H5Pget_layout(dcpl_id);
    is_chunked = (layout == H5D_CHUNKED);
    class = H5Tget_class(type_id);
    is_float = (class == H5T_FLOAT);
    not_1d = (H5Sget_simple_extent_ndims(space_id) >= 2);

    return is_float && not_1d && is_chunked;
}

*/

/**
 * cd_values:
 *  rows
 *  columns
 *  base compression ratio (as float bits)
 *  mode: fixed_cr=0, max_error=1, relative_error=2
 *  error bound (as float bits; omitted for fixed_cr)
 *  optional dataset fill value (appended by the enhanced plugin)
*/
static size_t H5Z_filter_ebcc(unsigned int flags, size_t cd_nelmts, const unsigned int cd_values[], size_t nbytes, size_t *buf_size, void **buf) {
    if (cd_nelmts > EBCC_MAX_CD_VALUES) return 0;

    if (flags & H5Z_FLAG_REVERSE) {
        // decompress data

        float *out_buffer = NULL;
        size_t count = ebcc_decode(*buf, nbytes, &out_buffer);
        if (!count || count > SIZE_MAX / sizeof(float)) { free_buffer(out_buffer); return 0; }
        *buf_size = count * sizeof(float);

        free_buffer(*buf);
        *buf = out_buffer;

        return *buf_size;
    } else {
        codec_config_t config;

        populate_config(&config, cd_nelmts, cd_values, nbytes);

        uint8_t *out_buffer = NULL;
        size_t encoded_size = ebcc_encode(*buf, &config, &out_buffer);
        if (!encoded_size) { free_buffer(out_buffer); return 0; }
        *buf_size = encoded_size;

        free_buffer(*buf);
        *buf = out_buffer;

        return *buf_size;
    }
}
