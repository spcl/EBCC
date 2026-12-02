#include "h5z_ebcc.h"
#include "log.h"

/* Validate the caller's filter arguments against the dataset properties. */
herr_t ebcc_set_local(hid_t dcpl, hid_t type, hid_t space) {
    (void)space;
    if (H5Tequal(type, H5T_IEEE_F32LE) <= 0) {
        log_error("EBCC requires a little-endian float32 HDF5 dataset");
        return -1;
    }
    hsize_t chunks[H5S_MAX_RANK];
    int rank = H5Pget_chunk(dcpl, H5S_MAX_RANK, chunks);
    if (rank < 2 || rank > H5S_MAX_RANK) return -1;
    for (int i = rank - 2; i < rank; ++i)
        if (chunks[i] < EBCC_MIN_INTERNAL_IMAGE_DIM || chunks[i] > EBCC_MAX_INTERNAL_IMAGE_DIM)
            return -1;
    hsize_t components = 1;
    for (int i = 0; i < rank - 2; ++i) {
        if (!chunks[i] || chunks[i] > EBCC_MAX_MCT_COMPONENTS / components) return -1;
        components *= chunks[i];
    }

    unsigned flags, cd[EBCC_MAX_CD_VALUES];
    size_t count = EBCC_MAX_CD_VALUES;
    if (H5Pget_filter_by_id2(dcpl, H5Z_FILTER_EBCC, &flags, &count, cd, 0, NULL, NULL) < 0)
        return -1;
    size_t user_count = ebcc_user_cd_count(count, cd);
    if (!user_count) {
        log_error("Expected EBCC filter arguments: height, width, base_cr, mode[, error]");
        return -1;
    }
    if (cd[0] != chunks[rank - 2] || cd[1] != chunks[rank - 1]) {
        log_error("EBCC tile shape (%u, %u) must match the last two chunk dimensions (%u, %u)",
                cd[0], cd[1], (unsigned)chunks[rank - 2], (unsigned)chunks[rank - 1]);
        return -1;
    }
    H5D_fill_value_t status;
    if (H5Pfill_value_defined(dcpl, &status) < 0) return -1;
    size_t local_count = user_count;
    if (status == H5D_FILL_VALUE_USER_DEFINED) {
        /* The validated datatype is IEEE float32 LE, as required by EBCC. */
        if (H5Pget_fill_value(dcpl, type, &cd[user_count]) < 0) return -1;
        ++local_count;
    } else if (count == user_count) {
        return 0;
    }
    /* A copied creation property list may already have a localized fill word. */
    return H5Pmodify_filter(dcpl, H5Z_FILTER_EBCC, flags, local_count, cd);
}
