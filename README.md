EBCC: Error Bounded Climate Compressor
======================================

[![arXiv](http://img.shields.io/badge/cs.CE-arXiv%3A2510.22265-B31B1B.svg)](https://arxiv.org/abs/2510.22265)

# Prebuilt binaries

Prebuilt wheels and HDF5 plugin archives are available on the [GitHub Releases](https://github.com/spcl/EBCC/releases) page for Linux (amd64, arm64) and macOS (arm64).

**Python wheel** (recommended — includes everything):
```bash
pip install ebcc-*.whl
```

**HDF5 plugin only** (for use with CDO or other HDF5 applications):
```bash
unzip ebcc-h5plugin-<platform>.zip
export HDF5_PLUGIN_PATH=$(pwd)
```

# Build with pip

Source builds require a C compiler, CMake, and Git (including builds from source archives). See [OpenJPEG integration](src/openjpeg_support/README.md) for maintenance details.

```bash
pip install -e .
# or with optional dependencies
pip install -e ".[dev]"           # Development dependencies
pip install -e ".[zarr]"          # Zarr support (requires python 3.11+ for zarr 3.0+)
```

# Manual build

```bash
git clone --recurse-submodules https://github.com/spcl/EBCC.git
mkdir -p EBCC/src/build
cd EBCC/src/build
cmake -DCMAKE_INSTALL_PREFIX=. ..
# To link against the host's shared HDF5 library, use this configure command instead:
# cmake -DCMAKE_INSTALL_PREFIX=. -DEBCC_HDF5_ENHANCED=ON ..
make && make install
# the compiled filter is stored in `src/build/lib/libh5z_ebcc.so`
```

The EBCC plugin builds without linking to HDF5 by default. To link against the host application's shared HDF5 library, pass `-DEBCC_HDF5_ENHANCED=ON` to CMake or set `CMAKE_ARGS="-DEBCC_HDF5_ENHANCED=ON"` for a pip source build. To select the library explicitly, pass `-DEBCC_HDF5_LIBRARY=/path/to/libhdf5.so` (use the DLL import library on Windows). Either build configuration can read files written by the other.

When linked to HDF5, the plugin requires a little-endian float32 dataset and checks that the tile height and width match its last two chunk dimensions. It also honors an explicit dataset fill value. In this example, setting `fillvalue` preserves NaNs while EBCC bounds the absolute error of other values to 0.01.

```python
import h5py
from ebcc.filter_wrapper import EBCC_Filter

options = EBCC_Filter(height=64, width=96, residual_opt=("max_error_target", 0.01))
with h5py.File("field.h5", "w") as f:
    f.create_dataset("field", data=field, fillvalue=float("nan"), **options)
```

# User guide

EBCC compresses float32 arrays with at least two dimensions using a JPEG2000 base layer and an optional sparse wavelet residual. Three modes are supported:

1. `FIXED_CR` (`"fixed_cr"` or `residual_opt=None`): compress only the base layer using `base_cr` as the target compression ratio relative to the original float32 data. No error bound is enforced; the achieved ratio depends on the data and chunk size.
2. `MAX_ERROR` (`"max_error_target"`): maximum absolute error in the units of the data.
3. `RELATIVE_ERROR` (`"relative_error_target"`): maximum absolute error divided by the data range of each chunk.

`FIXED_CR` requires a finite positive `base_cr`. The other modes require a finite positive error bound, verify the reconstructed data against that bound, and ignore `base_cr`. Files written by earlier released versions remain readable.

The last two chunk axes are the spatial dimensions `(height, width)`, each of which must be between 32 and 2047. The product of the remaining chunk dimensions must not exceed 127. The Python wrapper defaults to one spatial frame per chunk. Specify `chunks` to compress several levels or time steps together:

```python
from ebcc.filter_wrapper import EBCC_Filter

# For an array with axes (time, level, latitude, longitude):
options = EBCC_Filter(
    height=721, width=1440,
    residual_opt=("max_error_target", 0.01),
    data_dim=4, chunks=(2, 37, 721, 1440),
)
```

`EBCC_Filter` converts these settings into HDF5 filter parameters. See the [HDF5 example](examples/example_hdf5.py) and [Zarr example](examples/example_zarr.py) for complete usage.

For `FIXED_CR` mode, use `base_cr=30` and `residual_opt=("fixed_cr", 0)`. The command-line equivalent is `python ebcc/filter_wrapper.py --base_cr 30`. Supplying `-m` or `-r` selects an error-bound mode and ignores an explicit `--base_cr` with a warning. With no options, the CLI defaults to a relative error bound of 0.01.

# CDO integration

The latest version of CDO can be downloaded here: `https://code.mpimet.mpg.de/projects/cdo/files`. It can be installed with:
```
tar -xvf <CDO-VERSION>.tar.gz
cd <CDO-VERSION>
./configure --enable-netcdf4 --with-netcdf=yes --with-hdf5=yes
make
sudo make install
```

Make sure the necessary libraries are loaded with `export LD_LIBRARY_PATH=/usr/local/lib:$LD_LIBRARY_PATH`. Installation paths and the variables `CFLAGS` and `CPPFLAGS` may need to be set in order for the configuration and the compilation to succeed.

Set `HDF5_PLUGIN_PATH` to the plugin directory and use `ebcc/filter_wrapper.py` to generate CDO filter options. For example, with a maximum absolute error of 0.5 and tiles of 721x1440 (used by ERA5):

```bash
export HDF5_PLUGIN_PATH=/path/to/filter
filter_options=$(python ebcc/filter_wrapper.py --height 721 --width 1440 -m 0.5)
cdo -b F32 --filter "$filter_options" copy temperature.nc compressed.nc
```

To apply those options only to the `temperature` variable, write them to a `setfilter` configuration file and pass it to CDO.

```bash
printf 'temperature="%s"\n' "$filter_options" > myfilter
cdo -b F32 setfilter,filename=myfilter temperature.nc compressed.nc
```

Set output precision to float32 in CDO using `-b F32`. The number of samples per chunk must be a multiple of the tile area. When linked to HDF5, the plugin also checks that the final two chunk dimensions match the supplied height and width.

# Extra configurations through environment variables

- Set `EBCC_FILL_VALUE` when writing to preserve a float32 fill value such as `-9999` or `nan`. This works with either build configuration and overrides an explicit HDF5 dataset fill value. Readers recover fill values at their original positions without setting the variable.

- `EBCC_KAPPA`: positive base-layer allocation weight for error-bound modes, default `2.25`; ignored in `FIXED_CR` mode. Larger values retain more JPEG2000 coding passes. The final error bound is still verified; invalid values fall back to the default.
- `EBCC_DISABLE_MCT=1`: disable the component-axis transform during encoding. Other values keep MCT enabled for multicomponent chunks. Decoding requires no matching encoder settings.
- `EBCC_LOG_LEVEL`: integer from 0 to 5, default `3`: TRACE, DEBUG, INFO, WARN, ERROR, FATAL.
