#ifndef HDF5_STUB_H
#define HDF5_STUB_H

/* Subset of the public HDF5 filter ABI used by the two EBCC plugins. */

#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32) && defined(EBCC_DLL_EXPORTS)
#define EBCC_API __declspec(dllexport)
#else
#define EBCC_API
#endif

/* Filter types and constants */
typedef int64_t hid_t;
typedef int herr_t;
typedef int htri_t;
typedef int H5Z_filter_t;

/* Filter flags */
/**
 * reverse direction; read
 */
#define H5Z_FLAG_REVERSE 0x0100

/* Filter class version */
#define H5Z_CLASS_T_VERS 1

/* Filter function type */
typedef htri_t (*H5Z_can_apply_func_t)(hid_t dcpl_id, hid_t type_id, hid_t space_id);
typedef herr_t (*H5Z_set_local_func_t)(hid_t dcpl_id, hid_t type_id, hid_t space_id);
typedef size_t (*H5Z_func_t)(unsigned int flags, size_t cd_nelmts, 
                             const unsigned int cd_values[], size_t nbytes, 
                             size_t *buf_size, void **buf);

/* Filter class structure */
typedef struct H5Z_class2_t {
    int                  version;         /* Version number of the H5Z_class_t struct */
    H5Z_filter_t         id;              /* Filter ID number */
    unsigned             encoder_present; /* Does this filter have an encoder? */
    unsigned             decoder_present; /* Does this filter have a decoder? */
    const char          *name;            /* Filter name for debugging */
    H5Z_can_apply_func_t can_apply;       /* The "can apply" callback */
    H5Z_set_local_func_t set_local;       /* The "set local" callback */
    H5Z_func_t           filter;          /* The actual filter function */
} H5Z_class2_t;

/* Plugin type enumeration */
typedef enum H5PL_type_t {
    H5PL_TYPE_ERROR  = -1, /* Error */
    H5PL_TYPE_FILTER = 0,  /* Filter */
    H5PL_TYPE_VOL    = 1,  /* VOL connector */
    H5PL_TYPE_VFD    = 2,  /* VFD */
    H5PL_TYPE_NONE   = 3   /* Sentinel: This must be last! */
} H5PL_type_t;

#ifdef EBCC_HDF5_ENHANCED
typedef uint64_t hsize_t;
#define H5S_MAX_RANK 32

typedef enum H5D_fill_value_t {
    H5D_FILL_VALUE_ERROR = -1,
    H5D_FILL_VALUE_UNDEFINED = 0,
    H5D_FILL_VALUE_DEFAULT = 1,
    H5D_FILL_VALUE_USER_DEFINED = 2
} H5D_fill_value_t;

#ifdef _WIN32
#define EBCC_HDF5_IMPORT __declspec(dllimport)
#else
#define EBCC_HDF5_IMPORT
#endif

/* HDF5 initializes its predefined datatype IDs before calling set_local. */
extern EBCC_HDF5_IMPORT hid_t H5T_IEEE_F32LE_g;
#define H5T_IEEE_F32LE H5T_IEEE_F32LE_g

EBCC_HDF5_IMPORT htri_t H5Tequal(hid_t type1_id, hid_t type2_id);
EBCC_HDF5_IMPORT int H5Pget_chunk(hid_t plist_id, int max_ndims, hsize_t dims[]);
EBCC_HDF5_IMPORT herr_t H5Pget_filter_by_id2(hid_t plist_id, H5Z_filter_t filter_id,
        unsigned *flags, size_t *cd_nelmts, unsigned cd_values[], size_t namelen,
        char name[], unsigned *filter_config);
EBCC_HDF5_IMPORT herr_t H5Pfill_value_defined(hid_t plist_id, H5D_fill_value_t *status);
EBCC_HDF5_IMPORT herr_t H5Pget_fill_value(hid_t plist_id, hid_t type_id, void *value);
EBCC_HDF5_IMPORT herr_t H5Pmodify_filter(hid_t plist_id, H5Z_filter_t filter_id,
        unsigned flags, size_t cd_nelmts, const unsigned cd_values[]);
#endif

#endif /* HDF5_STUB_H */
