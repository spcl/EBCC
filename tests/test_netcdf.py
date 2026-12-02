import pytest
import h5py
import numpy as np
import os
import subprocess
from pathlib import Path
from ebcc.filter_wrapper import EBCC_Filter


class TestNetCDFIntegration:
    """Test NetCDF/HDF5 integration with EBCC filter"""
    
    def test_basic_compression_decompression(self, climate_data, temp_hdf5_file):
        """Test basic compression and decompression round-trip"""
        ebcc_filter = EBCC_Filter(
            base_cr=100,
            height=climate_data.shape[0],
            width=climate_data.shape[1],
            data_dim=len(climate_data.shape),
            residual_opt=("relative_error_target", 0.009)
        )
        
        with h5py.File(temp_hdf5_file, 'w') as f:
            f.create_dataset('compressed', shape=climate_data.shape, **ebcc_filter)
            f['compressed'][:] = climate_data
            uncompressed = f['compressed'][:]
        
        # Verify data integrity
        assert uncompressed.shape == climate_data.shape
        assert uncompressed.dtype == climate_data.dtype
        
        # Check error bounds
        data_range = np.max(climate_data) - np.min(climate_data)
        max_error = np.max(np.abs(climate_data - uncompressed))
        if data_range > 0:
            rel_error = max_error / data_range
            assert rel_error <= 0.02  # Allow some tolerance above target
        
    def test_compression_ratio(self, climate_data, temp_hdf5_file, temp_dir):
        """Test that compression achieves reasonable ratios"""
        ebcc_filter = EBCC_Filter(
            base_cr=100,
            height=climate_data.shape[0],
            width=climate_data.shape[1],
            data_dim=len(climate_data.shape),
            residual_opt=("relative_error_target", 0.009)
        )
        
        # Save original data
        original_file = temp_dir / "original.npy"
        np.save(original_file, climate_data)
        
        # Compress data
        with h5py.File(temp_hdf5_file, 'w') as f:
            f.create_dataset('compressed', shape=climate_data.shape, **ebcc_filter)
            f['compressed'][:] = climate_data
        
        # Check compression ratio
        original_size = original_file.stat().st_size
        compressed_size = temp_hdf5_file.stat().st_size
        compression_ratio = original_size / compressed_size
        
        assert compression_ratio > 5  # Should achieve at least 5:1 compression
        
    @pytest.mark.parametrize("base_cr", [10, 50, 100, 200])
    @pytest.mark.parametrize('residual_opt', [None, ('fixed_cr', 0)])
    def test_different_compression_ratios(self, test_data_medium, temp_hdf5_file, base_cr, residual_opt):
        """FIXED_CR metadata invokes the filter and produces a readable base-only stream."""
        ebcc_filter = EBCC_Filter(
            base_cr=base_cr,
            height=test_data_medium.shape[0],
            width=test_data_medium.shape[1],
            data_dim=len(test_data_medium.shape),
            residual_opt=residual_opt
        )
        
        with h5py.File(temp_hdf5_file, 'w') as f:
            f.create_dataset('compressed', shape=test_data_medium.shape, **ebcc_filter)
            f['compressed'][:] = test_data_medium
        with h5py.File(temp_hdf5_file, 'r') as f:
            uncompressed = f['compressed'][:]
            mask, encoded = f['compressed'].id.read_direct_chunk((0, 0))
        assert mask == 0  # HDF5 must not silently skip a failing optional filter.
        from test_c_api import EbccHeader
        header = EbccHeader.from_buffer_copy(encoded)
        assert header.mask_payload_size == header.residual_payload_size == 0
        assert header.base_payload_size > 0 and len(encoded) < test_data_medium.nbytes
        assert uncompressed.shape == test_data_medium.shape
        assert np.isfinite(uncompressed).all()
        
    def test_multidimensional_data(self, test_data_3d, temp_hdf5_file):
        """Test compression of 3D data"""
        ebcc_filter = EBCC_Filter(
            base_cr=50,
            height=test_data_3d.shape[1],
            width=test_data_3d.shape[2],
            data_dim=len(test_data_3d.shape),
            residual_opt=("max_error_target", 0.1)
        )
        
        with h5py.File(temp_hdf5_file, 'w') as f:
            f.create_dataset('compressed', shape=test_data_3d.shape, **ebcc_filter)
            f['compressed'][:] = test_data_3d
            uncompressed = f['compressed'][:]
        
        assert uncompressed.shape == test_data_3d.shape
        max_error = np.max(np.abs(test_data_3d - uncompressed))
        assert max_error <= 0.15  # Allow some tolerance


def test_environment_fill_reopens_without_setting(monkeypatch, tmp_path):
    data = np.arange(33 * 35, dtype=np.float32).reshape(33, 35)
    data[::2, ::3] = np.nan
    options = EBCC_Filter(2, 33, 35, ("max_error_target", .01))
    path = tmp_path / "fill.h5"
    monkeypatch.setenv("EBCC_FILL_VALUE", "nan")
    with h5py.File(path, "w") as f:
        f.create_dataset("field", data=data, **options)
    monkeypatch.delenv("EBCC_FILL_VALUE")
    with h5py.File(path) as f:
        assert f["field"].id.get_create_plist().get_filter(0)[2] == options.hdf_filter_opts
        filter_mask, payload = f["field"].id.read_direct_chunk((0, 0))
        assert filter_mask == 0 and payload[:4] == b"EBCC" and payload[5] & 8
        np.testing.assert_allclose(f["field"][:], data, rtol=0, atol=.01, equal_nan=True)


@pytest.fixture
def enhanced_plugin_dir():
    """Point EBCC_TEST_HDF5_PLUGIN_DIR at the plugin built against h5repack's HDF5."""
    plugin_dir = os.environ.get("EBCC_TEST_HDF5_PLUGIN_DIR")
    if not plugin_dir:
        pytest.skip("requires the HDF5-linked plugin and matching h5repack")
    return plugin_dir


@pytest.mark.parametrize("dtype", ["<f8", "<i4", ">f4"])
def test_linked_plugin_rejects_unsupported_dtype(tmp_path, enhanced_plugin_dir, dtype):
    source, packed = tmp_path / "source.h5", tmp_path / "packed.h5"
    data = np.ones((32, 32), dtype=dtype)
    with h5py.File(source, "w") as f:
        f.create_dataset("field", data=data, chunks=data.shape)

    options = EBCC_Filter(height=32, width=32, residual_opt=("max_error_target", .01))
    params = options.hdf_filter_opts
    spec = ",".join(map(str, (options.FILTER_ID, 0, len(params), *params)))
    result = subprocess.run(["h5repack", "-f", f"UD={spec}", source, packed],
                            env=dict(os.environ, HDF5_PLUGIN_PATH=enhanced_plugin_dir),
                            capture_output=True, text=True)
    assert "requires a little-endian float32 HDF5 dataset" in result.stderr
    if result.returncode == 0:
        with h5py.File(packed) as f:
            assert f["field"].id.get_create_plist().get_nfilters() == 0


@pytest.mark.parametrize("fill,override,mode", [
    (None, False, None),
    (np.nan, False, None),
    (-9999, False, ("relative_error_target", .000001)),
    (-9999, True, ("max_error_target", .01)),
])
def test_linked_plugin_dataset_properties(tmp_path, monkeypatch, enhanced_plugin_dir, fill, override, mode):
    monkeypatch.delenv("EBCC_FILL_VALUE", raising=False)
    source, packed = tmp_path / "source.h5", tmp_path / "packed.h5"
    data = np.arange(2 * 33 * 35, dtype=np.float32).reshape(2, 33, 35)
    if fill is None:
        data[:] = 0
    else:
        if mode is None:
            data[:] = 2.5  # Exact constant base in fixed-ratio mode.
        data[:, 2::3, ::5] = np.nan if override else fill
    with h5py.File(source, "w") as f:
        f.create_dataset("field", data=data, chunks=data.shape, fillvalue=fill)

    env = dict(os.environ, HDF5_PLUGIN_PATH=enhanced_plugin_dir)
    if override:
        env["EBCC_FILL_VALUE"] = "nan"
    options = EBCC_Filter(2, 33, 35, mode).hdf_filter_opts
    spec = ",".join(map(str, (308, 0, len(options), *options)))
    result = subprocess.run(["h5repack", "-f", f"UD={spec}", source, packed],
                            env=env, capture_output=True, text=True, check=True)
    assert ("EBCC_FILL_VALUE overrides" in result.stderr) == override
    with h5py.File(packed) as f:
        dataset = f["field"]
        _, _, params, _ = dataset.id.get_create_plist().get_filter(0)
        expected = options if fill is None else (*options, np.float32(fill).view(np.uint32))
        assert params == expected
        filter_mask, payload = dataset.id.read_direct_chunk((0, 0, 0))
        assert filter_mask == 0 and bool(payload[5] & 8) == (fill is not None)
        decoded = dataset[:]
        np.testing.assert_allclose(decoded, data, rtol=0, atol=.01, equal_nan=True)
        if fill is not None and not override:
            np.testing.assert_array_equal(decoded[data == fill], data[data == fill])


def test_reopened_datasets_keep_independent_fill_values(tmp_path, monkeypatch, enhanced_plugin_dir):
    monkeypatch.delenv("EBCC_FILL_VALUE", raising=False)
    source, packed = tmp_path / "source.h5", tmp_path / "packed.h5"
    shape = (33, 35)
    options = EBCC_Filter(2, *shape, ("max_error_target", .01)).hdf_filter_opts
    fills = {"temperature": -9999.0, "pressure": np.nan}
    with h5py.File(source, "w") as f:
        for name, fill in fills.items():
            f.create_dataset(name, data=np.zeros(shape, np.float32), chunks=shape, fillvalue=fill)
    spec = ",".join(map(str, (308, 0, len(options), *options)))
    subprocess.run(["h5repack", "-f", f"UD={spec}", source, packed], check=True,
                   env=dict(os.environ, HDF5_PLUGIN_PATH=enhanced_plugin_dir))

    # Reopen and write using the standard plugin, which only has the stored CD.
    with h5py.File(packed, "r+") as f:
        for name, fill in reversed(fills.items()):
            data = np.ones(shape, dtype=np.float32)
            data[::3] = fill
            f[name][:] = data
    with h5py.File(packed) as f:
        for name, fill in fills.items():
            dataset = f[name]
            assert dataset.id.get_create_plist().get_filter(0)[2] == (*options, np.float32(fill).view(np.uint32))
            filter_mask, payload = dataset.id.read_direct_chunk((0, 0))
            assert filter_mask == 0 and payload[5] & 8
            np.testing.assert_array_equal(dataset[::3], np.full_like(dataset[::3], fill))
            np.testing.assert_array_equal(dataset[1::3], 1)


@pytest.mark.parametrize("args", [
    (0, 0), (0, 1, 0),                        # Missing tile dimensions
    (35, 33, 0, 1, 0), (32, 35, 0, 1, 0), (33, 34, 0, 1, 0),  # Mismatched tile shapes
    (33, 35, 0, 1, 0, 123, 456),              # Too many localized words
])
def test_enhanced_rejects_invalid_filter_args(tmp_path, enhanced_plugin_dir, args):
    source, packed = tmp_path / "source.h5", tmp_path / "packed.h5"
    data = np.zeros((2, 33, 35), dtype=np.float32)
    with h5py.File(source, "w") as f:
        f.create_dataset("field", data=data, chunks=data.shape)
    spec = ",".join(map(str, (308, 0, len(args), *args)))
    result = subprocess.run(["h5repack", "-f", f"UD={spec}", source, packed],
                            env=dict(os.environ, HDF5_PLUGIN_PATH=enhanced_plugin_dir),
                            capture_output=True, text=True)
    message = "must match the last two chunk dimensions" if len(args) == 5 else "Expected EBCC filter arguments"
    assert message in result.stderr
    if result.returncode == 0:  # h5repack can fall back to copying the unfiltered dataset.
        with h5py.File(packed) as f:
            assert f["field"].id.get_create_plist().get_nfilters() == 0
