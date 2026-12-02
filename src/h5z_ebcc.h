#ifndef H5Z_EBCC_H
#define H5Z_EBCC_H

#include "hdf5_stub.h"
#include "ebcc_codec.h"

#define H5Z_FILTER_EBCC 308
/* Caller: rows, columns, base_cr, mode[, error]. The enhanced set_local
 * callback may append one word containing the dataset's float32 fill bits. */
#define EBCC_MAX_CD_VALUES 6

static inline size_t ebcc_user_cd_count(size_t count, const unsigned cd[]) {
    if (count < 4 || cd[3] > RELATIVE_ERROR) return 0;
    size_t user_count = cd[3] == FIXED_CR ? 4 : 5;
    return count == user_count || count == user_count + 1 ? user_count : 0;
}

#ifdef EBCC_HDF5_ENHANCED
herr_t ebcc_set_local(hid_t dcpl, hid_t type, hid_t space);
#endif
#endif
