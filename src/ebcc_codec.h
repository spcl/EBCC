#ifndef EBCC_CODEC_H
#define EBCC_CODEC_H

#include <stdint.h>
#include <stddef.h>

#ifndef EBCC_API
#if defined(_WIN32) && defined(EBCC_DLL_EXPORTS)
#define EBCC_API __declspec(dllexport)
#else
#define EBCC_API
#endif
#endif

#define NDIMS 3
#define EBCC_MIN_INTERNAL_IMAGE_DIM 32
#define EBCC_MAX_INTERNAL_IMAGE_DIM 2047
#define EBCC_VERSION_MAJOR 0
#define EBCC_VERSION_MINOR 2
/* One format for all layer combinations; version 1 remains decode-only. */
#define EBCC_HEAD_VERSION 3
#define EBCC_MAX_MCT_COMPONENTS 127 /* dense float matrix fits one MCT marker */
/* Layer selectors occupy two bits of the flags byte. Zero selects defaults. */
#define EBCC_HEADER_FLAG_CONST_FIELD 0x01
#define EBCC_HEADER_FLAG_BASE_FIXED_QUANTIZATION 0x02
#define EBCC_HEADER_FLAG_RESIDUAL_SAMPLE 0x04
#define EBCC_HEADER_FLAG_FILL_MASK 0x08
#define EBCC_HEADER_FLAGS_MASK 0x0f
#define EBCC_HEADER_MAGIC "EBCC"
#define EBCC_CHUNKING_HEADER_VERSION 1
#define EBCC_CHUNKING_HEADER_MAGIC "EBCK"

/** Compression target for an input field. */
typedef enum {
    FIXED_CR = 0,  /**< Encode only the base layer at the requested compression ratio. */
    MAX_ERROR,     /**< Bound the absolute error of each non-fill value. */
    RELATIVE_ERROR /**< Scale the absolute error bound by the non-fill data range. */
} residual_t;


/** Encoding options for a contiguous, row-major float32 array. */
typedef struct {
    size_t dims[NDIMS];                  /**< Array shape in components, rows, columns. */
    float base_cr;                       /**< Positive finite target ratio for FIXED_CR. */
    residual_t residual_compression_type; /**< Selects the compression target. */
    float error;                         /**< Absolute tolerance or fraction of the data range. */
    size_t chunk_dims[NDIMS];            /**< Chunk shape, or all zeros for the encoder default. */
    int has_fill_value;                  /**< Set to nonzero to enable fill_value. */
    float fill_value;                    /**< Missing-value marker. A valid EBCC_FILL_VALUE overrides it. */
} codec_config_t;

/**
 * Encode a single EBCC stream. The shape must
 * have 1 to EBCC_MAX_MCT_COMPONENTS components and each spatial dimension must
 * be between EBCC_MIN_INTERNAL_IMAGE_DIM and EBCC_MAX_INTERNAL_IMAGE_DIM inclusive.
 * @param data Contiguous float array in component, row, column order.
 * @param config Array dimensions and compression settings.
 * @param[out] out_buffer Receives the allocated stream. Release it with free_buffer().
 * @return Encoded size in bytes, or zero on failure.
 */
EBCC_API size_t ebcc_encode(float *data, codec_config_t *config, uint8_t **out_buffer);

/**
 * Decode a single EBCC stream.
 * @param data Encoded input stream.
 * @param data_size Length of the input stream in bytes.
 * @param[in,out] out_buffer Set *out_buffer to NULL to allocate the result, or
 * supply storage for the full decoded array. Release codec-allocated storage
 * with free_buffer().
 * @return Number of decoded float values, or zero on failure.
 */
EBCC_API size_t ebcc_decode(uint8_t *data, size_t data_size, float **out_buffer);

/**
 * Encode data as an EBCK stream of independently compressed chunks. All-zero
 * chunk_dims selects one full-array chunk. Each chunk must satisfy the shape
 * limits of ebcc_encode(). RELATIVE_ERROR uses each chunk's own data range.
 * @param data Contiguous float array in component, row, column order.
 * @param config Array dimensions, chunk dimensions, and compression settings.
 * @param[out] out_buffer Receives the allocated stream. Release it with free_buffer().
 * @return Encoded size in bytes, or zero on failure.
 */
EBCC_API size_t ebcc_encode_chunking(float *data, codec_config_t *config, uint8_t **out_buffer);

/**
 * Encode an EBCK stream using the whole-array non-fill range for RELATIVE_ERROR.
 * When chunk_dims is all zeros, start with the array shape,
 * cap the component count at EBCC_MAX_MCT_COMPONENTS, and use 1024 for each
 * spatial dimension that exceeds EBCC_MAX_INTERNAL_IMAGE_DIM.
 * @param data Contiguous float array in component, row, column order.
 * @param config Array dimensions, optional chunk dimensions, and compression settings.
 * @param[out] out_buffer Receives the allocated stream. Release it with free_buffer().
 * @return Encoded size in bytes, or zero on failure.
 */
EBCC_API size_t ebcc_encode_chunking_compat(float *data, codec_config_t *config, uint8_t **out_buffer);

/**
 * Decode an EBCK or plain EBCC stream into the original
 * array shape, discarding any chunk padding.
 * @param data Encoded input stream.
 * @param data_size Length of the input stream in bytes.
 * @param[in,out] out_buffer Set *out_buffer to NULL for allocation by the codec,
 * or supply storage for the full array. Release codec-allocated storage with free_buffer().
 * @return Number of decoded float values, or zero on failure.
 */
EBCC_API size_t ebcc_decode_chunking(uint8_t *data, size_t data_size, float **out_buffer);

/** Release a codec-allocated buffer. Passing NULL is safe. */
EBCC_API void free_buffer(void *buffer);

/** Log the array and chunk shapes and compression settings at INFO level. */
EBCC_API void print_config(codec_config_t *config);

/** Set the log threshold from EBCC_LOG_LEVEL (0 to 5, TRACE to FATAL).
 *  The default is TRACE in DEBUG builds and WARN otherwise.
 */
EBCC_API void log_set_level_from_env(void);

#endif // EBCC_CODEC_H
