"""The core data structures: Dataset, Data, RawData, Model."""
import shutil
from copy import deepcopy

import numpy as np
import pytest

import gateway_mt.data_structures as DS

from conftest import quiet, synthetic


def test_dataset_loads_all_parts(dataset):
    assert dataset.data.NS == dataset.response.NS == dataset.raw_data.NS == 30
    assert dataset.data.NP == 18
    assert dataset.site_names == dataset.data.site_names
    assert (dataset.model.nx, dataset.model.ny, dataset.model.nz) == (32, 32, 35)


def test_rms_is_about_one(dataset):
    """The synthetic data has noise at the size of its errors, so data vs. response RMS is ~1."""
    assert dataset.rms['Total'] == pytest.approx(1.0, abs=0.1)
    for name, station in dataset.rms['Station'].items():
        assert 0.6 < station['Total'] < 1.4, name
    for comp in dataset.data.components:
        assert 0.7 < dataset.rms['Component'][comp] < 1.3, comp


def test_tipper_only_data_loads_with_a_response(tmp_path):
    """SYN030 has no tipper, so in a tipper-only dataset all its points are flagged; its RMS is masked."""
    with quiet():
        for name, source in (('tip', 'synthetic_modem.dat'), ('tip_resp', 'synthetic_modem_resp.dat')):
            data = DS.Data(datafile=synthetic(source))
            data.inv_type = 3                               # tipper only
            data.write(str(tmp_path / name), file_format='modem')
        tipper = DS.Dataset(datafile=str(tmp_path / 'tip.dat'), responsefile=str(tmp_path / 'tip_resp.dat'))
    assert tipper.rms['Total'] == pytest.approx(1.0, abs=0.15)
    assert tipper.rms['Station']['SYN030']['Total'] is np.ma.masked
    assert 0.5 < tipper.rms['Station']['SYN001']['Total'] < 1.5


def test_periods_outside_a_stations_band_are_flagged(dataset):
    """SYN029 / SYN030 stop at ~470 s, so the two longest data periods are flagged; SYN030 has no tipper."""
    flag = dataset.data.REMOVE_FLAG
    long_periods = dataset.data.periods > 500
    for name in ('SYN029', 'SYN030'):
        errors = dataset.data.sites[name].used_error['ZXYR']
        assert np.all(errors[long_periods] == flag)
        assert not np.any(errors[~long_periods] == flag)
    assert np.all(dataset.data.sites['SYN030'].used_error['TZXR'] == flag)
    assert not np.any(dataset.data.sites['SYN001'].used_error['ZXYR'] == flag)


def test_raw_data_resampled_to_the_data_periods_reproduces_the_data_file(dataset):
    """get_data_from_raw on the EDIs gives back the values stored in the inversion data file."""
    with quiet():
        ds = DS.Dataset(listfile=synthetic('edis', 'synthetic.lst'))
        ds.get_data_from_raw(periods=list(dataset.data.periods))
    for name in dataset.data.site_names:
        stored, resampled = dataset.data.sites[name], ds.data.sites[name]
        for comp in dataset.data.components:
            used = stored.used_error[comp] != stored.REMOVE_FLAG
            np.testing.assert_allclose(resampled.data[comp][used], stored.data[comp][used],
                                       rtol=1e-6, atol=1e-12, err_msg='{} {}'.format(name, comp))


def test_data_locations_are_centred_on_the_survey(dataset):
    locs = dataset.data.locations
    assert locs.shape == (30, 2)
    centre = (locs.max(axis=0) + locs.min(axis=0)) / 2
    np.testing.assert_allclose(centre, 0, atol=1.0)
    assert np.ptp(locs[:, 0]) == pytest.approx(21e3, rel=0.1)   # 5 rows of stations, 5 km apart


def test_list_only_dataset_switches_units_once():
    # Data made from the raw data must not share the raw sites' locations, or km divides them twice
    with quiet():
        ds = DS.Dataset(listfile=synthetic('edis', 'synthetic.lst'))
    site = ds.data.site_names[0]
    raw_x = ds.raw_data.sites[site].locations['X']
    ds.spatial_units = 'km'
    assert ds.raw_data.sites[site].locations['X'] == pytest.approx(raw_x / 1000)
    assert ds.data.sites[site].locations['X'] == pytest.approx(raw_x / 1000)
    ds.spatial_units = 'm'
    assert ds.raw_data.sites[site].locations['X'] == pytest.approx(raw_x)
    assert ds.data.sites[site].locations['X'] == pytest.approx(raw_x)


def test_rotating_a_dataset_is_reversible(fresh_dataset):
    original = deepcopy({n: s.data for n, s in fresh_dataset.data.sites.items()})
    fresh_dataset.rotate_sites(azi=30)
    assert fresh_dataset.azimuth == 30
    assert not np.allclose(fresh_dataset.data.sites['SYN001'].data['ZXXR'], original['SYN001']['ZXXR'])
    fresh_dataset.rotate_sites(azi=0)
    for name, data in original.items():
        for comp in data:
            np.testing.assert_allclose(fresh_dataset.data.sites[name].data[comp], data[comp], atol=1e-12)


def test_remove_and_add_a_site(fresh_dataset, tmp_path):
    data = fresh_dataset.data
    removed = deepcopy(data.sites['SYN010'])
    data.remove_sites(sites=['SYN010'])
    assert data.NS == 29 and 'SYN010' not in data.site_names
    assert data.locations.shape[0] == 29
    data.add_site(removed)
    assert data.NS == 30 and 'SYN010' in data.site_names
    assert data.locations.shape[0] == 30
    with quiet():
        data.write(str(tmp_path / 'readded'), file_format='modem')
        back = DS.Data(datafile=str(tmp_path / 'readded.dat'))
    assert back.site_names == data.site_names
    np.testing.assert_allclose(back.locations, data.locations, atol=1e-6)


def test_dataset_keeps_removed_sites_to_restore(fresh_dataset):
    site = fresh_dataset.data.sites['SYN010']
    fresh_dataset.remove_sites(['SYN010', 'SYN011'])
    assert fresh_dataset.data.NS == fresh_dataset.raw_data.NS == fresh_dataset.response.NS == 28
    assert sorted(fresh_dataset.removed_sites) == ['SYN010', 'SYN011']
    assert fresh_dataset.removed_sites['SYN010']['data'] is site
    fresh_dataset.restore_sites('SYN010')
    assert fresh_dataset.data.NS == fresh_dataset.raw_data.NS == fresh_dataset.response.NS == 29
    assert fresh_dataset.data.sites['SYN010'] is site
    assert list(fresh_dataset.removed_sites) == ['SYN011']


# --------------------------------------------------------------------------- #
# Error floors
# --------------------------------------------------------------------------- #
def test_data_and_sites_start_from_the_same_floors():
    assert DS.Data().error_floors == DS.DEFAULT_ERROR_FLOORS
    with quiet():
        raw = DS.RawData(listfile=synthetic('edis', 'synthetic.lst'))
    assert raw.sites['SYN001'].error_floors == DS.DEFAULT_ERROR_FLOORS


def test_list_only_data_uses_the_datas_floors():
    with quiet():
        ds = DS.Dataset(listfile=synthetic('edis', 'synthetic.lst'))
    assert ds.data.error_floors == DS.DEFAULT_ERROR_FLOORS
    site = ds.data.sites['SYN001']
    assert site.error_floors == ds.data.error_floors
    # The raw tipper errors are 0.02, below the default tipper floor
    floor = DS.DEFAULT_ERROR_FLOORS['Tipper']
    used = site.used_error['TZXR'][site.used_error['TZXR'] != site.REMOVE_FLAG]
    assert used.size and np.allclose(used, floor)


def test_error_floors_are_read_from_the_data_file(dataset):
    """The synthetic file's impedance errors were floored at 3%; its tipper errors are 0.02."""
    expected = dict(DS.DEFAULT_ERROR_FLOORS, **{'Off-Diagonal Impedance': 0.03,
                                                'Diagonal Impedance': 0.03,
                                                'Tipper': 0.02})
    assert dataset.data.error_floors == expected
    assert dataset.data.sites['SYN001'].error_floors == expected


@pytest.mark.parametrize('fmt, ext', [('modem', '.dat'), ('gofem', '.gdat')])
def test_error_floors_survive_a_write_and_read(fresh_dataset, tmp_path, fmt, ext):
    data = fresh_dataset.data
    data.error_floors.update({'Off-Diagonal Impedance': 0.05, 'Diagonal Impedance': 0.2, 'Tipper': 0.07})
    data.apply_error_floor()
    out = str(tmp_path / ('floors' + ext))
    if fmt == 'gofem':                                   # GoFEM station positions live in a receiver file
        shutil.copy(synthetic('receivers_projected.csv'), tmp_path)
    with quiet():
        data.write(outfile=out, file_format=fmt)
        back = DS.Data(datafile=out, file_format=fmt)
    assert back.error_floors == data.error_floors
    for site in back.sites.values():                     # and they leave the file's errors as they are
        for comp in back.components:
            used = site.used_error[comp] != site.REMOVE_FLAG
            np.testing.assert_allclose(site.used_error[comp][used],
                                       (site.errors[comp] * site.errmap[comp])[used], rtol=1e-4)


@pytest.mark.parametrize('value, expected', [(0.03, (0.03, True)),
                                             (0.0299995, (0.03, True)),     # as written to a file
                                             (0.1000004, (0.1, True)),
                                             (0.0437, (0.04, False)),       # no whole percent: round down
                                             (0.004, (0.0, False))])
def test_deduced_floors_round_to_whole_percents(value, expected):
    assert DS._round_error_floor(value) == expected


def test_tipper_floor_is_flat_or_a_percentage_of_its_size(fresh_dataset):
    # max(floor, floor * |value|): the percentage only counts for components larger than 1, of either sign
    site = fresh_dataset.data.sites['SYN001']
    site.data['TZXR'][:3] = [0.5, 1.5, -1.5]
    floor = site.calculate_error_floor(error_floor=0.03, components=['TZXR'])['TZXR']
    np.testing.assert_allclose(floor[:3], [0.03, 0.045, 0.045])


def test_added_periods_use_the_datas_floors(fresh_dataset):
    data = fresh_dataset.data
    data.error_floors['Tipper'] = 0.07                   # set, but not applied yet
    raw_periods = fresh_dataset.raw_data.sites['SYN001'].periods
    period = next(p for p in raw_periods if np.min(np.abs(data.periods - p) / p) > 0.2)
    with quiet():
        fresh_dataset.add_period(period)
    site = data.sites['SYN001']
    assert site.used_error['TZXR'][np.argmin(abs(site.periods - period))] == pytest.approx(0.07)


def _nearest_raw_errors(dataset, site_name, comp):
    raw = dataset.raw_data.sites[site_name]
    return np.array([raw.errors[comp][np.argmin(abs(raw.periods - p))] for p in dataset.data.periods])


def test_reset_to_raw_errors_raises_them_to_the_floor(fresh_dataset):
    data = fresh_dataset.data
    data.error_floors['Off-Diagonal Impedance'] = 0.03          # about the size of the raw errors
    site = data.sites['SYN002']
    site.errmap['ZXYR'][:] = 5                                     # a multiplier to be reset
    site.used_error['ZXYR'][3] = site.REMOVE_FLAG                  # a flagged point to keep
    skipped_sites, skipped_components = fresh_dataset.reset_to_raw_errors()
    assert skipped_sites == []
    assert skipped_components == {'SYN030': ['TZXI', 'TZXR', 'TZYI', 'TZYR']}   # the station without tipper
    raw_errors = _nearest_raw_errors(fresh_dataset, 'SYN002', 'ZXYR')
    floor = site.calculate_error_floor(components=['ZXYR'])['ZXYR']
    keep = np.arange(len(raw_errors)) != 3
    assert np.any(raw_errors[keep] > floor[keep]) and np.any(raw_errors[keep] < floor[keep])  # both cases occur
    np.testing.assert_allclose(site.used_error['ZXYR'][keep], np.maximum(floor, raw_errors)[keep])
    assert site.used_error['ZXYR'][3] == site.REMOVE_FLAG
    np.testing.assert_array_equal(site.errmap['ZXYR'], 1)
    np.testing.assert_allclose(site.errors['ZXYR'], raw_errors)
    # The raw errors are now the base errors, so a new floor applies on top of them
    data.error_floors['Off-Diagonal Impedance'] = 0.2
    data.apply_error_floor()
    floor = site.calculate_error_floor(components=['ZXYR'])['ZXYR']
    np.testing.assert_allclose(site.used_error['ZXYR'][keep], np.maximum(floor, raw_errors)[keep])


def test_reset_to_raw_errors_uses_the_datas_floors(fresh_dataset):
    data = fresh_dataset.data
    site = data.sites['SYN002']
    site.error_floors['Tipper'] = 1e-6                  # a site's own floor, which must not be used
    data.error_floors['Tipper'] = 0.05
    fresh_dataset.reset_to_raw_errors()
    floor = site.calculate_error_floor(error_floor=data.error_floors, components=['TZXR'])['TZXR']
    raw_errors = _nearest_raw_errors(fresh_dataset, 'SYN002', 'TZXR')
    assert np.any(raw_errors < floor)
    np.testing.assert_allclose(site.used_error['TZXR'], np.maximum(floor, raw_errors))


def test_reset_to_raw_errors_without_the_floor(fresh_dataset):
    fresh_dataset.reset_to_raw_errors(use_error_floor=False)
    for comp in ('ZXYI', 'TZXR'):
        np.testing.assert_allclose(fresh_dataset.data.sites['SYN010'].used_error[comp],
                                   _nearest_raw_errors(fresh_dataset, 'SYN010', comp))


def test_reset_to_raw_errors_leaves_what_has_no_raw_errors(fresh_dataset):
    data = fresh_dataset.data
    before = data.sites['SYN005'].used_error['ZXYR'].copy()
    del fresh_dataset.raw_data.sites['SYN005']
    skipped_sites, _ = fresh_dataset.reset_to_raw_errors()
    assert skipped_sites == ['SYN005']
    np.testing.assert_array_equal(data.sites['SYN005'].used_error['ZXYR'], before)


def test_reset_to_raw_errors_needs_matching_rotations(fresh_dataset):
    fresh_dataset.data.rotate_sites(30)
    with pytest.raises(ValueError, match='azimuth'):
        fresh_dataset.reset_to_raw_errors()


def test_dataset_adds_a_period_from_the_raw_data(fresh_dataset):
    data = fresh_dataset.data
    raw_periods = fresh_dataset.raw_data.sites['SYN001'].periods
    period = next(p for p in raw_periods if np.min(np.abs(data.periods - p) / p) > 0.2)
    with quiet():
        assert fresh_dataset.add_period(period)
        assert not fresh_dataset.add_period(period * 1.01)              # within 5% of one already there
    assert data.NP == 19
    assert all(np.any(np.isclose(site.periods, period)) for site in data.sites.values())


def test_inversion_type_checks(fresh_dataset):
    data = fresh_dataset.data
    assert data.missing_components(1) == []
    assert data.missing_components(6) == ['PTXX', 'PTXY', 'PTYX', 'PTYY']
    data.set_inversion_type(10)
    assert (data.inv_type, data.dimensionality) == (10, '2D')
    data.set_inversion_type(5)
    assert (data.inv_type, data.dimensionality) == (5, '3D')
    data.locations = data.locations + [100, 200]                       # the synthetic stations are centred
    assert data.location_centre() == pytest.approx((100, 200))
    data.center_locs()
    assert data.location_centre() == pytest.approx((0, 0), abs=1e-9)


def test_phase_tensors_exist_for_every_period(dataset):
    site = dataset.raw_data.sites['SYN001']
    assert len(site.phase_tensors) == site.NP
    for pt in site.phase_tensors:
        assert pt.phi_max >= pt.phi_min


# --------------------------------------------------------------------------- #
# Model
# --------------------------------------------------------------------------- #
@pytest.fixture
def model():
    with quiet():
        return DS.Model(synthetic('synthetic.model'))


def test_model_mesh_edges_and_cell_sizes_agree(model):
    np.testing.assert_allclose(np.diff(model.dx), model.xCS)
    np.testing.assert_allclose(np.diff(model.dy), model.yCS)
    np.testing.assert_allclose(np.diff(model.dz), model.zCS)
    assert model.dx[0] == pytest.approx(-model.dx[-1])           # mesh centred on the survey


def test_deleting_and_inserting_mesh_lines(model):
    nx, vals = model.nx, model.vals.copy()
    model.dx_delete(0)
    assert model.nx == nx - 1 and model.vals.shape[0] == nx - 1
    np.testing.assert_allclose(model.vals, vals[1:])
    new_line = (model.dx[10] + model.dx[11]) / 2
    model.dx_insert(11, new_line)
    assert model.nx == nx and new_line in model.dx


def test_trimming_a_model(model):
    trimmed = model.trim(x=(2, 3), y=(1, 0), z=(0, 5))
    assert (trimmed.nx, trimmed.ny, trimmed.nz) == (27, 31, 30)
    np.testing.assert_allclose(trimmed.vals, model.vals[2:-3, 1:, :-5])
    np.testing.assert_allclose(trimmed.dx, model.dx[2:-3])
    np.testing.assert_allclose(trimmed.dz, model.dz[:-5])
    assert (model.nx, model.ny, model.nz) == (32, 32, 35)            # the original is untouched
    with pytest.raises(ValueError):
        model.trim(z=(20, 15))


def test_model_conductor_sits_under_the_anomaly(model):
    """The synthetic model's most conductive cells lie close to the tipper anomaly (2 km N, 3 km W)."""
    centres_x = (np.array(model.dx[:-1]) + np.array(model.dx[1:])) / 2
    centres_y = (np.array(model.dy[:-1]) + np.array(model.dy[1:])) / 2
    i, j, k = np.unravel_index(np.argmin(model.vals), model.vals.shape)
    assert abs(centres_x[i] - 2000) < 3000 and abs(centres_y[j] + 3000) < 3000
    assert 5e3 < (model.dz[k] + model.dz[k + 1]) / 2 < 25e3


# --------------------------------------------------------------------------- #
# Period tolerance
# --------------------------------------------------------------------------- #
def test_borrowed_periods_use_one_tolerance(dataset):
    """A period 5% from the nearest real one is borrowed at any period; 30% away is flagged."""
    site = dataset.raw_data.sites['SYN001']
    short, long = site.periods[2], site.periods[-3]               # one below 1 s, one above
    assert short < 1 < long
    resampled = site.get_data(periods=[short * 1.05, long * 1.05, short * 1.3, long * 1.3],
                              components=['ZXYR', 'ZXYI'])
    flagged = resampled.errmap['ZXYR'] == DS.Site.NO_PERIOD_FLAG
    assert list(flagged) == [False, True, False, True]            # sorted: short x1.05, x1.3, long x1.05, x1.3


def test_old_tolerance_names_still_work(fresh_dataset):
    raw = fresh_dataset.raw_data
    raw.low_tol = 0.05
    assert raw.tol == raw.high_tol == 0.05
    raw.remove_high_tol = 0.3
    assert raw.remove_tol == raw.remove_low_tol == 0.3
    with quiet():
        raw.get_data(sites=['SYN001'], periods=list(raw.sites['SYN001'].periods[:3]), lTol=0.02, hTol=0.15)
    assert raw.tol == 0.15                                         # the larger of the old pair


def test_import_1d_anisotropic_keeps_each_axis():
    """rho_x and rho_y profiles land in separate arrays (rho_z follows rho_x)."""
    with quiet():
        model = DS.Model(synthetic('synthetic.model'))
    depths = [0, 1000, 10000]
    model.import_1D(rho_x=[100, 10, 1000], rho_y=[300, 30, 3000], dz=depths)
    assert not model.isotropic
    assert model.rho_x[0, 0, 0] == pytest.approx(100) and model.rho_y[0, 0, 0] == pytest.approx(300)
    np.testing.assert_allclose(model.rho_y[:, :, :-1], 3 * model.rho_x[:, :, :-1])
    np.testing.assert_allclose(model.rho_z, model.rho_x)
    assert model.rho_z is not model.rho_x and model.dip is not model.strike


def test_model_from_data_sizes_each_axis_from_its_own_spread(dataset):
    import gateway_mt.utils as utils
    data = deepcopy(dataset.data)
    data.locations[:, 0] *= 10                                     # stretch the survey north-south
    with quiet():
        model = DS.Model(data=data)
    assert np.median(model.xCS) == pytest.approx(utils.default_cell_size(data.locations[:, 0]), rel=1e-6)
    assert np.median(model.yCS) == pytest.approx(utils.default_cell_size(data.locations[:, 1]), rel=1e-6)
