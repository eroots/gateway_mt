"""In-memory data model for magnetotelluric data, responses and models.

This module holds the core container classes used throughout :mod:`gateway_mt`.
It contains no file parsing itself (every read/write is delegated to
:mod:`gateway_mt.IO`) and no plotting; it is purely representation plus
manipulation (resampling, rotation, error handling, meshing, phase tensors,
RMS, coordinate projection).

Class overview
--------------
``Dataset``
    Top-level container.  Owns a :class:`RawData`, a :class:`Data`, a
    :class:`Response`, a :class:`Model` and a second ``smoothed_data``
    :class:`RawData`, and keeps their site lists and rotation azimuths
    consistent.
``RawData``
    Raw transfer functions read from EDI / j-format files, one :class:`Site`
    per station, at each station's native periods.
``Data``
    Inversion data on a single common period axis: data points, ``errors``,
    ``used_error`` (errors actually used, after floors/maps) and integer
    ``errmap`` multipliers.  Format is auto-detected from the file extension
    (see :attr:`Data.IMPLEMENTED_FORMATS`).
``Response(Data)``
    Model responses.  Thin subclass; only :meth:`Response.write` differs.
``Model``
    3-D resistivity mesh.  Private ``_dx/_dy/_dz`` (cell edges) and
    ``_xCS/_yCS/_zCS`` (cell sizes) are kept in sync through property
    setters; ``vals`` is the ``(nx, ny, nz)`` resistivity array.
``Site``
    All data for one station: parallel dicts ``data``, ``errors``,
    ``used_error``, ``errmap``, ``flags`` keyed by component
    (``'ZXYR'``, ``'ZXYI'``, ...), each an array aligned to ``periods``.
    Holds one :class:`PhaseTensor` per period.
``PhaseTensor`` / ``CART``
    Phase tensor for one period, derived from Z (or supplied directly).
    ``PhaseTensor.__sub__`` implements several phase-tensor *difference*
    definitions selected by ``difference_definition``.

Shared conventions
------------------
* Components are 4-character strings: impedance ``Z{XX,XY,YX,YY}{R,I}``,
  tipper ``TZ{X,Y}{R,I}``, phase tensor ``PT{XX,XY,YX,YY}``.
* ``used_error`` entries equal to :data:`gateway_mt.IO.REMOVE_FLAG` mark points
  excluded from inversion / RMS.
* ``errmap`` holds integer multipliers plus sentinel values
  (:attr:`Data.OUTLIER_MAP`, :attr:`Data.NO_PERIOD_MAP`,
  :attr:`Data.MISSING_DATA_MAP`, ...).
* ``site_names`` is an ordered list (display / sort order); ``sites`` is the
  ``{name: Site}`` dict.
* ``spatial_units`` ('m' or 'km') is a property on ``Dataset``/``Data``/
  ``Model``/``Site`` whose setter rescales all stored coordinates in place.

Notes
-----
These classes do little input validation. They assume callers pass
consistent site data, matching component/period lengths, etc.  ``progress_bar``
parameters accept an optional Qt progress-bar widget used by the GUIs.
"""
import numpy as np
import os
from gateway_mt.WSExceptions import WSFileError
import gateway_mt.utils as utils
import gateway_mt.IO as IO
from copy import deepcopy


#: Module-level flag; when True, several methods print rotation/adjustment traces.
DEBUG = False

#: The starting error floors of a :class:`Data` (Data Plot's floor table) and of every
#: :class:`Site`, relative to the data (see :meth:`Site.calculate_error_floor`). The phase
#: floor is in degrees / 100 (0.02 is 2 degrees).
DEFAULT_ERROR_FLOORS = {'Off-Diagonal Impedance': 0.03,
                        'Diagonal Impedance': 0.03,
                        'Tipper': 0.03,
                        'Rho': 0.03,
                        'Phase': 0.02}


def _round_error_floor(value, step=0.01, tol=1e-3):
    """Round an error floor deduced from data errors to a whole percent.

    Floors are usually set as whole percents (0.02, 0.03, 0.05, ...). A
    value within ``tol`` (relative) of one is taken to be that floor, which
    allows for the precision the errors were written with. Anything else is
    rounded down, to the largest whole-percent floor that leaves every error
    as it is.

    Returns
    -------
    floor : float
    whole : bool
        Whether ``value`` was a whole percent (rather than rounded down).
    """
    nearest = round(value / step) * step
    if nearest > 0 and abs(value - nearest) <= tol * nearest:
        return round(float(nearest), 10), True
    return round(float(np.floor(value / step) * step), 10), False


def resolve_tolerance(tol, low=None, high=None, default=0.1):
    """The period-matching tolerance to use.

    Periods used to have separate tolerances below and above 1 s
    (``lTol`` / ``hTol``); there is now one. ``tol`` wins if given, otherwise
    the larger of any old-style values, otherwise ``default``.
    """
    if tol is not None:
        return tol
    given = [t for t in (low, high) if t is not None]
    return max(given) if given else default


class Dataset(object):
    """Top-level container tying together raw data, inversion data, response and model.

    On construction it reads whatever files are supplied, builds the
    :class:`Data` from the :class:`RawData` if only raw data is given, and
    reconciles the rotation azimuths of the sub-objects (rotating them to
    match if they disagree).

    Attributes
    ----------
    raw_data : RawData
    data : Data
    response : Response
    model : Model
    smoothed_data : RawData
        A copy of ``raw_data`` populated by :meth:`regulate_errors`.
    rms : dict or None
        Output of :meth:`calculate_RMS` (data vs. response), or ``None``.
    azimuth : float
        Common rotation of the sub-objects, in degrees.
    freqset : object or None
        Frequency-set metadata read from ``datpath`` if present.
    removed_sites : dict
        ``{name: {data type: Site}}`` for the sites taken out with
        :meth:`remove_sites`, so :meth:`restore_sites` can put them back.

    Notes
    -----
    ``sort_sites`` reorders ``data``/``response`` but not ``raw_data``.
    """
    data_types = ('raw_data', 'response', 'data')

    def __init__(self, modelfile='', listfile='', datafile='',
                 responsefile='', datpath='', edi_locs_from='definemeas', progress_bar=None):
        """Load whichever of raw data / data / response / model files are given.

        If only raw data is provided, the :class:`Data` is built from it via
        :meth:`get_data_from_raw`.  The sub-objects' rotation azimuths are then
        reconciled (rotated to match if they disagree).

        Parameters
        ----------
        modelfile : str, optional
        listfile : str or RawData, optional
            Station list file, or an existing :class:`RawData` to copy.
        datafile : str, optional
        responsefile : str, optional
        datpath : str, optional
            Directory holding the raw station files.
        edi_locs_from : str, optional
            Which EDI block to take site coordinates from.
        progress_bar : optional
            Qt progress-bar widget for the GUIs.
        """
        # Check if the list file passed is just a RawData instance, and if so copy it
        if isinstance(listfile, RawData):
            self.raw_data = deepcopy(listfile)
            listfile = self.raw_data.listfile
        else:
            self.raw_data = RawData(listfile=listfile, datpath=datpath,
                                   edi_locs_from=edi_locs_from, progress_bar=progress_bar)
        self.data = Data(listfile=listfile, datafile=datafile, progress_bar=progress_bar)
        self.model = Model(modelfile=modelfile, progress_bar=progress_bar)
        self.response = Data(listfile=listfile, datafile=responsefile, progress_bar=progress_bar)
        self.smoothed_data = deepcopy(self.raw_data)
        self.removed_sites = {}
        self.rms = self.calculate_RMS()
        self._spatial_units = 'm'
        if not self.data.site_names and self.raw_data.initialized:
            self.get_data_from_raw()
        # Catching the edge case of data + response but no list, still need to make sure their lists are the same
        if datafile and responsefile and not self.raw_data.initialized:
            if set(self.data.site_names) == set(self.response.site_names):
                self.response.site_names = deepcopy(self.data.site_names)
        azi = []
        num_dTypes = 0
        for dType in self.data_types:
            if self.has_dType(dType):
                azi.append(getattr(self, dType).azimuth)
                num_dTypes += 1
        if len(set(azi)) == 1 and len(azi) == num_dTypes:
            self.azimuth = azi[0]
        else:
            # print('Not all data azimuths are equal. Defaulting to that set in the data file (no actual rotation is applied).')
            print('Not all data azimuths are equal. Defaulting to that set in the data file.')
            print('data: {}, raw_data: {}, response: {}'.format(self.data.azimuth,
                                                                self.raw_data.azimuth,
                                                                self.response.azimuth))
            self.rotate_sites(azi=self.data.azimuth)
            self.azimuth = self.data.azimuth
        if self.raw_data.initialized:
            try:
                self.freqset = IO.read_freqset(self.raw_data.datpath)
            except FileNotFoundError:
                self.freqset = None
        else:
            self.freqset = None

    @property
    def spatial_units(self):
        return self._spatial_units

    @spatial_units.setter
    def spatial_units(self, units):
        try:
            units = units.lower()
            if units in ('m', 'km'):
                if units != self._spatial_units:
                    self._spatial_units = units
                    if self.has_dType('data'):
                        self.data.spatial_units = units
                    # if self.has_dType('model'):
                    if self.has_dType('raw_data'):
                        self.raw_data.spatial_units = units
                    if self.has_dType('response'):
                        self.response.spatial_units = units
                    self.model.spatial_units = units
            else:
                print('Units {} not understood'.format(units))
                return
        except ValueError:
            print('Units {} not understood'.format(units))

    def has_dType(self, dType):
        """``True`` if the named sub-object (``'data'`` / ``'raw_data'`` / ``'response'``) has sites."""
        if dType in self.data_types:
            return bool(getattr(self, dType).sites)
        else:
            return False

    @property
    def site_names(self):
        """Site names, taken from ``data`` if present, else ``raw_data``, else ``response``.

        Note that :meth:`sort_sites` reorders ``data``/``response`` but not
        ``raw_data``.
        """
        if self.has_dType('data'):
            return self.data.site_names
        elif self.has_dType('raw_data'):
            return self.raw_data.site_names
        elif self.has_dType('response'):
            return self.response.site_names

    def reset_to_raw_errors(self, use_error_floor=True):
        """Reset the data errors to the raw data errors, raised to the error floor.

        For every site and component the raw data has errors for, the base
        ``errors`` become the raw error at the nearest raw period, the error
        multipliers (``errmap``) are reset to 1, and ``used_error`` becomes
        ``max(error floor, raw error)``, with the floors in
        ``data.error_floors``. Points flagged for removal stay
        flagged. Since the raw errors become the base errors, later changes
        to the error floors (:meth:`Data.apply_error_floor`) apply on top of
        them.

        Parameters
        ----------
        use_error_floor : bool, optional
            If False, use the raw errors as they are, without the floor.

        Returns
        -------
        skipped_sites : list of str
            Data sites with no raw data, left as they were.
        skipped_components : dict
            ``{site: [components]}`` for the data components a site's raw
            data has no errors for (e.g. phase tensor or apparent
            resistivity / phase, or tipper at a site without it), left as
            they were. Sites with nothing skipped are not included.

        Raises
        ------
        ValueError
            If there is no raw data, or the data and raw data are rotated to
            different azimuths (the raw errors would be for the wrong axes).
        """
        if not self.raw_data.sites:
            raise ValueError('There is no raw data to take the errors from.')
        azimuth_difference = (float(self.data.azimuth or 0) - float(self.raw_data.azimuth or 0)) % 360
        if min(azimuth_difference, 360 - azimuth_difference) > 1e-6:
            raise ValueError('The data and raw data are rotated to different azimuths '
                             '({} and {} degrees).'.format(self.data.azimuth, self.raw_data.azimuth))
        skipped_sites, skipped_components = [], {}
        for site_name in self.data.site_names:
            if site_name not in self.raw_data.sites:
                skipped_sites.append(site_name)
                continue
            site = self.data.sites[site_name]
            raw_site = self.raw_data.sites[site_name]
            components = [comp for comp in site.components if comp in raw_site.errors]
            if len(components) < len(site.components):
                skipped_components[site_name] = sorted(set(site.components) - set(components))
            if not components:
                continue
            nearest = [np.argmin(abs(raw_site.periods - p)) for p in site.periods]
            # The data's floors (Data Plot's floor table), as Data.apply_error_floor uses; a
            # site's own error_floors may differ from them
            floors = (site.calculate_error_floor(error_floor=self.data.error_floors, components=components)
                      if use_error_floor else {})
            for comp in components:
                flagged = site.used_error[comp] == site.REMOVE_FLAG
                errors = np.array(raw_site.errors[comp][nearest], dtype=float)
                site.errors[comp] = deepcopy(errors)
                site.errmap[comp] = np.ones(errors.shape)
                # fmax: a missing (NaN) raw error falls back to the floor
                used = np.fmax(floors[comp], errors) if use_error_floor else errors
                used[flagged] = site.REMOVE_FLAG
                site.used_error[comp] = used
        return skipped_sites, skipped_components

    @utils.enforce_input(sites=list, periods=list, components=list, hTol=float, lTol=float, tol=float)
    def get_data_from_raw(self, lTol=None, hTol=None, sites=None, periods=None, components=None, tol=None):
        """(Re)build ``self.data`` from ``self.raw_data``.

        Resamples the raw sites onto a common axis (:meth:`RawData.get_data`),
        runs outlier detection, sets locations/azimuth, auto-detects the
        inversion type and applies the data's error floors
        (:attr:`Data.error_floors`).

        Parameters
        ----------
        lTol, hTol : float, optional
            Old separate short / long period tolerances; use ``tol``.
        sites, periods, components : list, optional
            Subset to pull; all by default.
        tol : float, optional
            Fractional period-match tolerance (default ``raw_data.tol``).
        """
        self.data.sites = self.raw_data.get_data(sites=sites, periods=periods,
                                                 components=components, lTol=lTol,
                                                 hTol=hTol, tol=tol)
        self.data.site_names = [site for site in self.raw_data.site_names]
        # The data's floors (Data Plot's floor table). Before the outlier detection, which
        # only raises the error multipliers, as it always has.
        self.data.apply_error_floor()
        for site in self.data.sites.keys():
            self.data.sites[site].detect_outliers(self.data.OUTLIER_MAP)
        self.data._runErrors = []
        self.data.periods = np.array([p for p in self.data.sites[self.data.site_names[0]].periods])
        try:
            self.data.components = [comp for comp in components if comp in RawData.ACCEPTED_COMPONENTS]
        except TypeError:
            self.data.components = RawData.ACCEPTED_COMPONENTS
        self.data.locations = self.data.get_locs()
        self.data.center_locs()
        self.data.azimuth = self.raw_data.azimuth
        if self.data.azimuth != 0:
            self.data.locations = utils.rotate_locs(self.data.locations, self.data.azimuth)
        self.data.auto_set_inv_type()

    def reset_dummy_periods(self):
        """Re-flag data periods that have no close match in the raw data.

        Periods further than ``raw_data.remove_tol`` from any raw period are
        marked ``MISSING_DATA_MAP`` / ``REMOVE_FLAG`` (also in the response);
        periods merely further than ``raw_data.tol`` get a ``NO_PERIOD_MAP``
        error map.  Needs both ``data`` and ``raw_data``.
        """
        if self.has_dType('data') and self.has_dType('raw_data'):
            for site in self.data.site_names:
                for ii, period in enumerate(self.data.periods):
                    min_diff = np.min(abs(period - self.raw_data.sites[site].periods))
                    if (min_diff / period) > self.raw_data.remove_tol:
                        for comp in self.data.components:
                            self.data.sites[site].errmap[comp][ii] = self.data.MISSING_DATA_MAP
                            self.data.sites[site].errors[comp][ii] = self.data.REMOVE_FLAG
                            self.data.sites[site].used_error[comp][ii] = self.data.REMOVE_FLAG
                            if self.response.sites:
                                idx = np.argmin(abs(period - self.response.periods))
                                if (period - self.response.periods[idx]) == 0:
                                    self.response.sites[site].errmap[comp][idx] = self.response.MISSING_DATA_MAP
                                    self.response.sites[site].errors[comp][idx] = self.response.REMOVE_FLAG
                                    self.response.sites[site].used_error[comp][idx] = self.response.REMOVE_FLAG
                    elif (min_diff / period) > self.raw_data.tol:
                        for comp in self.data.components:
                            self.data.sites[site].change_errmap(periods=period, mult=self.data.NO_PERIOD_MAP,
                                                                comps=comp,
                                                                multiplicative=False)
        else:
            print('Cannot reset dummy periods without both data and raw data')

    def reset_dummy_components(self):
        """Flag data components that are absent from the raw data (``MISSING_DATA_MAP`` / ``REMOVE_FLAG``)."""
        if self.has_dType('data') and self.has_dType('raw_data'):
            for site in self.data.site_names:
                for component in self.data.components:
                    if component not in self.raw_data.sites[site].components:
                        self.data.sites[site].errmap[component][:] = self.data.MISSING_DATA_MAP
                        self.data.sites[site].used_error[component][:] = self.data.REMOVE_FLAG
        else:
            print('Cannot reset dummy components without both data and raw data')

    def read_model(self, modelfile=''):
        """Read ``modelfile`` into ``self.model`` (prints the error on failure)."""
        try:
            self.model.__read__(modelfile)
        except WSFileError as e:
            print(e.message)

    def read_data(self, listfile='', datafile=''):
        """Read ``datafile`` into ``self.data`` (prints the error on failure)."""
        try:
            self.data.__read__(listfile=listfile, datafile=datafile)
        except WSFileError as e:
            print(e.message)

    def write_list(self, outfile='', overwrite=False):
        """Write the site list; refuses to overwrite unless ``overwrite=True``. Returns success."""
        if not outfile:
            print('You should probably name your output file...')
            return False
        if not utils.check_file(outfile) or overwrite:
            self.data.write_list(outfile)
            return True
        else:
            print('File already exists')
            return False

    def write_data(self, outfile='', overwrite=False, file_format='modem', write_removed=False):
        """Write ``self.data``; refuses to overwrite unless ``overwrite=True``. Returns success."""
        if outfile == '':
            print('You should probably name your output first...')
            return False
        if not utils.check_file(outfile) or overwrite:
            self.data.write(outfile=outfile, file_format=file_format, write_removed=write_removed)
            return True
        else:
            print('File already exists')
            return False

    def to_vtk(self, origin=None, UTM=None, outfile=None, sea_level=0):
        """Write ``<outfile>_model.vtk`` and ``<outfile>_sites.vtk``.

        The origin defaults to the model origin (or the raw-data origin if the
        model origin is ``(0, 0)``); the UTM zone defaults to
        ``model.UTM_zone``.  Aborts with a message if the data and raw-data
        site locations do not line up under ``origin``.
        """
        if origin is None:
            if self.model.origin == (0, 0):
                origin = self.raw_data.origin
            else:
                origin = self.model.origin
        if self.data.sites:
            try:
                assert all(np.isclose(self.data.locations[:, 0] + origin[1],
                                      self.raw_data.locations[:, 0]))
                assert all(np.isclose(self.data.locations[:, 1] + origin[0],
                                      self.raw_data.locations[:, 1]))
            except AssertionError:
                print('Data site locations do not match raw data site locations!')
                return
        if not UTM and not self.model.UTM_zone:
            print('UTM zone must be set to something!')
            return
        elif not UTM:
            UTM = self.model.UTM_zone
        if not outfile:
            print('Need to specify output!')
            return
        outfile = os.path.splitext(outfile)[0]
        mod_outfile = ''.join([outfile, '_model.vtk'])
        site_outfile = ''.join([outfile, '_sites.vtk'])
        self.model.to_vtk(outfile=mod_outfile, origin=origin, UTM=UTM, sea_level=sea_level)
        self.data.to_vtk(outfile=site_outfile, UTM=UTM, origin=origin, sea_level=sea_level)

    def read_raw_data(self, listfile='', datpath=''):
        """Read raw station data into ``self.raw_data`` (prints the error on failure)."""
        try:
            self.raw_data.__read__(listfile=listfile, datpath=datpath)
        except WSFileError as e:
            print(e.message)

    def read_response(self, respfile=''):
        """Read a response file into ``self.response`` (prints the error on failure)."""
        try:
            self.response.__read__(datafile=respfile)
        except WSFileError as e:
            print(e.message)

    @utils.enforce_input(site_names=list, dTypes=list)
    def get_sites(self, site_names, dTypes='all'):
        """Collect the named sites' :class:`Site` objects from each sub-object.

        Parameters
        ----------
        site_names : list of str
        dTypes : list of str, optional
            Which sub-objects to pull from (``'raw_data'``, ``'data'``,
            ``'response'``, ``'smoothed_data'``).  ``'all'`` (default) pulls
            from all four.

        Returns
        -------
        dict
            ``{dType: [Site, ...]}``.
        """
        site_list = {'raw_data': [], 'data': [], 'response': [], 'smoothed_data': []}
        if len(dTypes) == 1:  # or isinstance(dTypes, str):
            if dTypes[0].lower() == 'all':
                dTypes = ['raw_data', 'response', 'data', 'smoothed_data']
        for site in site_names:
            for dType in dTypes:
                if dType and getattr(self, dType).sites:
                    site_list[dType].append(getattr(self, dType).sites[site])
        return site_list

    def rotate_sites(self, azi=0):
        """Rotate every present sub-object (data, raw_data, response) to azimuth ``azi``."""
        self.azimuth = azi
        if self.has_dType('data'):
            print('Rotating Data')
            self.data.rotate_sites(azi=azi)
            assert (self.azimuth % 360 == self.data.azimuth % 360)
        if self.has_dType('raw_data'):
            print('Rotating RawData')
            self.raw_data.rotate_sites(azi=azi)
            assert ((self.azimuth % 360) == (self.raw_data.azimuth % 360))
        if self.has_dType('response'):
            self.response.rotate_sites(azi=azi)
            assert (self.azimuth % 360 == self.response.azimuth % 360)

    @utils.enforce_input(sites=list)
    def remove_sites(self, sites):
        """Remove the given sites from ``data``, ``response`` and ``raw_data``.

        They are kept in :attr:`removed_sites`, so :meth:`restore_sites`
        can put them back.

        Parameters
        ----------
        sites : list of str
        """
        for name in sites:
            self.removed_sites[name] = {dType: getattr(self, dType).sites[name] for dType in self.data_types
                                        if self.has_dType(dType) and name in getattr(self, dType).sites}
        if self.has_dType('data'):
            self.data.remove_sites(sites=sites)
        if self.has_dType('response'):
            self.response.remove_sites(sites=sites)
        if self.has_dType('raw_data'):
            self.raw_data.remove_sites(sites=sites)

    def add_site(self, site):
        """Add a site to each sub-object.

        Parameters
        ----------
        site : dict
            ``{'data': Site, 'response': Site, 'raw_data': Site}``, with an entry
            for every sub-object currently populated.
        """
        if self.has_dType('data'):
            self.data.add_site(site['data'])
        if self.has_dType('response'):
            self.response.add_site(site['response'])
        if self.has_dType('raw_data'):
            self.raw_data.add_site(site['raw_data'])
        self.removed_sites.pop(next(iter(site.values())).name, None)

    @utils.enforce_input(sites=list)
    def restore_sites(self, sites):
        """Put back sites taken out with :meth:`remove_sites`.

        Parameters
        ----------
        sites : list of str
            Names from :attr:`removed_sites`.
        """
        for name in sites:
            self.add_site(self.removed_sites[name])

    def add_period(self, period, tol=0.05):
        """Add a period to the inversion data, taken from the raw data.

        Nothing is added if the data already has a period within ``tol``.

        Parameters
        ----------
        period : float
        tol : float, optional
            Fractional difference (see :func:`gateway_mt.utils.percdiff`).

        Returns
        -------
        bool
            Whether the period was added.
        """
        nearest = self.data.periods[np.argmin(abs(self.data.periods - period))]
        if utils.percdiff(nearest, period) < tol:
            return False
        self.data.add_periods(self.raw_data.get_data(periods=period, components=self.data.components,
                                                     lTol=None, hTol=None))
        return True

    def sort_sites(self, order=None):
        """Reorder ``data`` (and ``response``) site names.

        Parameters
        ----------
        order : str, optional
            ``None`` / ``'Default'`` restores raw-data order; ``'west-east'``,
            ``'south-north'`` and ``'clustering'`` sort by location.  Does not
            reorder ``raw_data``.
        """
        if self.raw_data.site_names:
            site_names = self.raw_data.site_names
        elif self.data.site_names:
            site_names = self.data.site_names
        else:
            print('Nothing is initialized. Cannot perform this operation (sort sites)')
            return
        if order in (None, 'Default'):
            self.data.site_names = [site for site in site_names
                                    if site in self.data.site_names]
        elif order.lower() == 'west-east':
            self.data.site_names = sorted(self.data.site_names,
                                          key=lambda x: self.data.sites[x].locations['Y'])
        elif order.lower() == 'south-north':
            self.data.site_names = sorted(self.data.site_names,
                                          key=lambda x: self.data.sites[x].locations['X'])
        elif order.lower() == 'clustering':
            sites = sorted(self.data.site_names,
                           key=lambda x: (self.data.sites[x].locations['X'],
                                          self.data.sites[x].locations['Y']))
            self.data.site_names = sites
        else:
            print('Order {} not recognized.'.format(order))
            return
        self.data.locations = self.data.get_locs()
        if self.has_dType('response'):
            if order in (None, 'Default'):
                self.response.site_names = [site for site in site_names
                                        if site in self.response.site_names]
            elif order.lower() == 'west-east':
                self.response.site_names = sorted(self.response.site_names,
                                              key=lambda x: self.response.sites[x].locations['Y'])
            elif order.lower() == 'south-north':
                self.response.site_names = sorted(self.response.site_names,
                                              key=lambda x: self.response.sites[x].locations['X'])
            elif order.lower() == 'clustering':
                sites = sorted(self.response.site_names,
                               key=lambda x: (self.response.sites[x].locations['X'],
                                              self.response.sites[x].locations['Y']))
                self.response.site_names = sites
            else:
                print('Order {} not recognized.'.format(order))
                return
            self.response.locations = self.response.get_locs()

    def regulate_errors(self, multiplier=2.5, fwidth=1, median_window=11, threshold=1, smooth_by='z'):
        """Set data errors from the scatter of each component about a smooth curve.

        For every component of every site: de-spike the raw curve
        (:func:`gateway_mt.utils.remove_outliers`), smooth it
        (:func:`gateway_mt.utils.geotools_filter`), and set the used error to
        ``multiplier`` times the residual of the data about that curve.  The
        smoothed curves are stored in ``self.smoothed_data``.  Finishes by
        re-applying the error floor, equalising complex errors and the no-data
        map.

        Parameters
        ----------
        multiplier : float, optional
            Residual-to-error scaling.  Default 2.5.
        fwidth : float, optional
            :func:`gateway_mt.utils.geotools_filter` width.  Default 1.
        median_window : int, optional
            De-spike median-filter window.  Default 11.
        threshold : float, optional
            De-spike fractional threshold.  Default 1.
        smooth_by : {'z', 'rho'}, optional
            Smooth the impedance directly, or smooth log apparent resistivity
            and convert back.  Default ``'z'``.
        """
        use_log = False
        # self.smoothed_data = deepcopy(self.raw_data)
        for site in self.raw_data.site_names:
            raw_site = self.raw_data.sites[site]
            data_site = self.data.sites[site]
            for comp in self.data.sites[site].components:
                if comp[0].lower() in 'ztp':
                    # error_map = np.zeros(data_site.data[comp].shape)
                    scale = np.ones(raw_site.periods.shape)
                    try:
                        if comp[0].lower() == 'z':
                            if smooth_by == 'z':
                                scale = np.sqrt(raw_site.periods)
                                to_smooth = deepcopy(raw_site.data[comp])
                                data_comp = data_site.data[comp]
                            elif smooth_by == 'rho':
                                to_smooth = np.log10(utils.compute_rho(raw_site, calc_comp=comp[1:3].lower(), errtype='none'))[0]
                                data_comp = np.log10(utils.compute_rho(data_site, calc_comp=comp[1:3].lower(), errtype='none'))[0]
                        elif comp[0].lower() == 't':
                            to_smooth = deepcopy(raw_site.data[comp])
                            data_comp = data_site.data[comp]
                        elif comp[0].lower() == 'p':
                            to_smooth = [getattr(raw_site.phase_tensors[ii], comp) for ii, p in enumerate(raw_site.periods)]
                            data_comp = data_site.data[comp]
                            # Tried smoothing phase in degrees, but it takes a very large phase
                            # error to equate to a small error in the actual inverted data
                            # to_smooth = np.rad2deg(np.arctan(np.array(to_smooth)))
                            # data_comp = np.rad2deg(np.arctan(data_site.data[comp]))
                        else:
                            print('Unknown component.')
                            return
                    except KeyError:
                        print('Component {} not found'.format(comp))
                        continue
                    # error_map = np.zeros(data_site.data[comp].shape)
                    # Replace insane values with the nearest non-insane value
                    to_smooth *= scale
                    # Old method of outlier detection, based on just removing huge values
                    # For K, the 'insane' values are really just those larger than 1
                    if comp.lower().startswith('t'): 
                        idx = np.abs(to_smooth) < 1.5
                    else:
                        idx = np.abs(to_smooth) <= 10 * np.median(np.abs(to_smooth) + 0.000001)
                    if not np.all(idx):
                        # print([site, comp])
                        where = np.argwhere(idx)
                        for ii in range(len(idx)):
                            if not idx[ii]:
                                if ii == 0:
                                    to_smooth[0] = to_smooth[np.argmax(idx)]
                                else:
                                    to_smooth[ii] = to_smooth[where[np.argmin(np.abs(ii - where))]]
                    to_smooth = utils.remove_outliers(to_smooth, size=median_window, threshold=threshold)
                    # print(site)
                    # print(to_smooth.shape)
                    smoothed_data = utils.geotools_filter(np.log10(raw_site.periods),
                                                          to_smooth,
                                                          fwidth=fwidth, use_log=use_log)
                    smoothed_data2 = smoothed_data / scale
                    if comp[0].lower() == 'z' and smooth_by == 'rho':
                        MU = 4 * np.pi * 1e-7
                        C = 2 * raw_site.periods / (MU * 2 * np.pi)
                        smoothed_data2 = np.sqrt(10**smoothed_data2 / C)
                    for ii, p in enumerate(data_site.periods):
                        # If the period is flagged, skip it.
                        ind = np.argmin(abs(raw_site.periods - p))
                        if comp[0].lower() == 'z' and smooth_by == 'z':
                            scale = np.sqrt(p)
                        else:
                            scale = 1
                        max_error = multiplier * abs(scale * data_comp[ii] -
                                                     smoothed_data[ind]) / scale
                        if comp[0].lower() == 'z' and smooth_by == 'rho':
                            dR = max_error
                            c = 1 / C[ind]
                            max_error = ((10**smoothed_data[ind] * np.log(10) * c / (2*np.sqrt(10**smoothed_data[ind])))) * dR
                            # max_error = np.sqrt((10 ** dR) / C[ind])
                        # if comp[0].lower() == 'p':
                        #     max_error = np.tan(np.deg2rad(max_error))
                        # error_map[ii] = min([data_site.errmap[comp][ii],
                        # np.ceil(max_error / (np.sqrt(p) * data_site.errors[comp][ii]))])
                        # if not (self.data.sites[site].errors[comp][ii] == self.data.REMOVE_FLAG or \
                                # self.data.sites[site].used_error[comp][ii] == self.data.REMOVE_FLAG):
                        if data_site.errors[comp][ii] != data_site.REMOVE_FLAG and data_site.used_error[comp][ii] != data_site.REMOVE_FLAG:
                            self.data.sites[site].errors[comp][ii] = max_error
                            self.data.sites[site].used_error[comp][ii] = max_error
                            self.data.sites[site].errmap[comp][ii] = 1
                        # error_map[ii] =  np.ceil(max_error / (np.sqrt(p) * data_site.errors[comp][ii]))
                    # self.data.sites[site].errmap[comp] = error_map
                    self.smoothed_data.sites[site].data.update({comp: smoothed_data2})
                    self.smoothed_data.sites[site].used_error.update({comp: abs(smoothed_data2 * 0.05)})
                if comp not in self.smoothed_data.sites[site].components:
                    self.smoothed_data.sites[site].components.append(comp)
            if comp[0].lower() == 'p':
                self.smoothed_data.sites[site].define_phase_tensor()
            else:
                self.smoothed_data.sites[site].calculate_phase_tensors()
                    # self.smoothed_data.calculate_phase_parameters()
        self.data.apply_error_floor() 
        self.data.equalize_complex_errors()
        self.data.apply_no_data_map()

    def equalize_complex_errors(self):
        """Run :meth:`Site.equalize_complex_errors` on every data site."""
        for site in self.data.site_names:
            self.data.sites[site].equalize_complex_errors()

    def apply_error_floor(self):
        """Run :meth:`Site.apply_error_floor` on every data site."""
        for site in self.site_names:
            self.data.sites[site].apply_error_floor()

    def calculate_RMS(self):
        """Normalised RMS misfit between ``data`` and ``response``.

        Returns
        -------
        dict or None
            ``None`` if data/response are missing or their period/site counts
            disagree.  Otherwise ``{'Total', 'Component', 'Station', 'Period'}``:

            * ``'Total'``: overall nRMS.
            * ``'Component'``: ``{component: nRMS}`` (+ ``'Total'``).
            * ``'Period'``: ``{component: array over periods}`` (+ ``'Total'``).
            * ``'Station'``: ``{site: {component: nRMS, ..., 'Total': nRMS}}``.

            Flagged points are excluded, so the sub-totals need not be
            self-consistent.
        """
        NP = self.data.NP
        NS = self.data.NS
        NR = self.data.NR

        components = list(self.data.components)
        if NS == 0 or NR == 0 or NP == 0:
            return None
        if NP != self.response.NP:
            print('Data and response periods do not match')
            print('Data NP: {}, Response NP: {}'.format(self.data.NP, self.response.NP))
            return None
        if NS != self.response.NS:
            print('Number of sites in data and response not equal')
            return None
        sites = self.data.site_names
        comp_RMS = {comp: [] for comp in components + ['Total']}
        period_RMS = {comp: [] for comp in components + ['Total']}
        station_RMS = {site: {comp: [] for comp in components} for site in sites}
        all_misfits = np.zeros((NS, NR, NP))
        flagged = np.zeros((NS, NR, NP), dtype=int)
        for isite, site in enumerate(sites):
            data_site = self.data.sites[site]
            response_site = self.response.sites[site]
            for icomp, comp in enumerate(components):
                flagged[isite, icomp, :] = data_site.used_error[comp] == data_site.REMOVE_FLAG
                response = response_site.data[comp]
                data = data_site.data[comp]
                errors = data_site.used_error[comp]
                all_misfits[isite, icomp, :] = (np.abs(response - data) / errors) ** 2

        # Note that as a consequence of not all periods / comps / sites having the same number of values,
        # the total rms as calculated here (which is the correct value) may not be the same as taking the nrms of all sites,
        # components, or periods.
        all_misfits = np.ma.masked_array(all_misfits, flagged)
        total_RMS = np.sqrt(np.nanmean(all_misfits))
        comp_RMS['Total'] = total_RMS
        temp = np.sqrt(np.nanmean(np.nanmean(all_misfits, axis=0), axis=1))
        for icomp, comp in enumerate(components):
            comp_RMS[comp] = temp[icomp]

        temp = np.sqrt(np.nanmean(all_misfits, axis=0))
        period_RMS['Total'] = np.sqrt(np.nanmean(temp ** 2, axis=0))
        for icomp, comp in enumerate(components):
            period_RMS[comp] = temp[icomp, :]

        temp = np.sqrt(np.nanmean(all_misfits, axis=2))
        for isite, site in enumerate(sites):
            for icomp, comp in enumerate(components):
                station_RMS[site][comp] = temp[isite, icomp]
            site_misfits = temp[isite, :] ** 2
            if np.ma.count(site_misfits):
                station_RMS[site]['Total'] = np.sqrt(np.nanmean(site_misfits))
            else:  # every point at this site is flagged (e.g. no tipper in a tipper-only dataset)
                station_RMS[site]['Total'] = np.ma.masked
        # 'Period' returns a dictionary with the nRMS for every period, with nested dictionaries for each comp + one for Total
        # 'Station' has entries for every station (plus one for Total), within which there is an entry to the total nRMS for every component
        # 'Component' has a entries with a single total nRMS for each component, plus one for total
        # 'Total' is just the total nRMS of everything
        return {'Total': total_RMS, 'Component': comp_RMS,
                'Station': station_RMS, 'Period': period_RMS}


class Data(object):
    """Inversion data (or a response) on a single common period axis.

    Read from an inversion data file; the format is taken from ``file_format``
    or inferred from the file extension (see :attr:`IMPLEMENTED_FORMATS`).

    Attributes
    ----------
    sites : dict
        ``{site_name: Site}``.
    site_names : list of str
        Ordered site names (defines display / write order).
    periods : numpy.ndarray
        The common period axis all sites are sampled on.
    components : list of str
        Components present (e.g. ``'ZXYR'``, ``'ZXYI'``, ...).
    datafile : str
    inv_type : int or None
        Numeric inversion type (see :attr:`INVERSION_TYPES`); auto-set by
        :meth:`auto_set_inv_type` when not read from the file.
    azimuth : float
        Current data rotation, degrees.
    origin : tuple or None
    UTM_zone : str or None
    error_floors : dict
        Relative error floors per data group (Data Plot's floor table),
        applied by :meth:`apply_error_floor`. They start from
        :data:`DEFAULT_ERROR_FLOORS`, or, for data read from a file, from the
        floors its errors were set with (:meth:`estimate_error_floors`).
        WSINV3DMT files hold the errors before the floor, so they keep the
        defaults.
    """
    ACCEPTED_COMPONENTS = ('ZXXR', 'ZXXI',
                           'ZXYR', 'ZXYI',
                           'ZYXR', 'ZYXI',
                           'ZYYR', 'ZYYI',
                           'TZXR', 'TZXI',
                           'TZYR', 'TZYI',
                           'PTXX', 'PTXY',
                           'PTYX', 'PTYY')
    IMPEDANCE_COMPONENTS = ('ZXXR', 'ZXXI',
                            'ZXYR', 'ZXYI',
                            'ZYYR', 'ZYYI',
                            'ZYXR', 'ZYXI')
    TIPPER_COMPONENTS = ('TZXR', 'TZXI',
                         'TZYR', 'TZYI')
    PHASE_TENSOR_COMPONENTS = ('PTXX', 'PTXY',
                               'PTYX', 'PTYY')
    IMPLEMENTED_FORMATS = {'MARE2DEM': '.emdata',
                           'WSINV3DMT': ['.data', '.resp'],
                           'ModEM': '.dat',
                           'EM3DANI': ['.adat', '.resp'],
                           'GoFEM': '.gdat'}
    #: Component tuple for each numeric inversion type; defined in gateway_mt.IO.
    INVERSION_TYPES = IO.INVERSION_TYPES
    REMOVE_FLAG = IO.REMOVE_FLAG
    FLOAT_CAP = 1e10

    # Scale error map by how much the period differs, or do a straight error mapping
    # First value is 'scaled' or 'straight', second value is mult. For scaled, this is multiplied by
    # the percent difference between periods. I.E. if the chosen period is 1% away from an existing period,
    # and the map is 10, the error map is 1 * 10 = 10.
    HIGHFREQ_MAP = 20
    OUTLIER_MAP = 10
    XXYY_MAP = 5
    NO_PERIOD_MAP = 50
    NO_COMP_MAP = 9999
    MISSING_DATA_MAP = -9999

    def __init__(self, datafile='', listfile='', file_format=None, progress_bar=None):
        """Read an inversion data file into a set of :class:`Site` objects.

        Parameters
        ----------
        datafile : str, optional
            Path to the data file.
        listfile : str, optional
            Path to the station-name list, in data-file order (only needed
            when the data file does not carry site names).
        file_format : str, optional
            One of the keys of :attr:`IMPLEMENTED_FORMATS` (MARE2DEM,
            WSINV3DMT, ModEM, EM3DANI, GoFEM).  Inferred from the file
            extension when omitted.
        progress_bar : optional
            Qt progress-bar widget for the GUIs.
        """
        self.datafile = datafile
        self.site_names = []
        self._runErrors = []
        self.periods = []
        self.inv_type = None
        self.azimuth = 0
        self.origin = None
        self.UTM_zone = None
        self._spatial_units = 'm'
        self.dimensionality = '3d'
        self.error_floors = dict(DEFAULT_ERROR_FLOORS)
        self._spatial_units = 'm'
        if not file_format or (file_format.lower() in [val.lower() for val in Data.IMPLEMENTED_FORMATS.keys()]):
            self.file_format = file_format
        else:
            print('File format {} not recognized. ' +
                  'Will attempt to determine file format from data file'.format(file_format))
            self.file_format = None

        self.__read__(listfile=listfile, datafile=datafile, progress_bar=progress_bar)
        if self.sites:
            self.components = self.sites[self.site_names[0]].components
            # self.locations = {site.name: site.locations for site in self.sites.values()}
            self.locations = self.get_locs()
            if not self.inv_type:
                self.auto_set_inv_type()
                print('Automatically setting inverison type.')
                print('Inverison type set to {}. Please ensure this is correct.'.format(self.inv_type))
        else:
            self.components = []
            self.locations = []

        # Decided against automatically inserting dummy TF data.
        # for site in self.sites.values():
        #     for comp in self.components:
        #         dummy_data = site.data[self.components[0]] * 1e-10
        #         if comp not in self.components:
        #             site.add_component(data={comp: dummy_data},
        #                                errors=1000,
        #                                errmap=site.NO_COMP_MAP)

    def __read__(self, listfile='', datafile='', invType=None, progress_bar=None):
        """Read a data file (via :mod:`gateway_mt.IO`) and populate ``sites``.

        Also called by :meth:`Dataset.read_data` as a public re-read entry
        point.  The format is taken from ``self.file_format`` or inferred from
        the file extension; a :class:`~gateway_mt.WSExceptions.WSFileError` is raised
        for an unrecognised extension.

        Parameters
        ----------
        listfile : str, optional
            File naming the sites (needed only if the data file has no names).
        datafile : str, optional
        invType : int, optional
            Force the inversion type instead of using the one in the file.
        progress_bar : optional
            Qt progress-bar widget for the GUIs.
        """
        if listfile and datafile:
            self.site_names = IO.read_sites(listfile)
        if datafile:
            # Might have to watch that if site names are read after data, that
            # The data site names are updated appropriately.
            ext = os.path.splitext(datafile)[1]
            if not self.file_format:
                if ext == '.emdata':
                    self.file_format = 'MARE2DEM'
                elif ext == '.dat':
                    self.file_format = 'ModEM'
                elif ext == '.adat' or ext == '.resp':
                    self.file_format = 'em3dani'
                elif ext == '.data' or 'resp' in datafile:
                    self.file_format = 'WSINV3DMT'
                elif ext == '.gdat':
                    self.file_format = 'GoFEM'
                else:
                    message = ('Acceptable formats are <Inversion Code> - <File Extension>:\n')
                    for code, ext in Data.IMPLEMENTED_FORMATS.items():
                        message += '{} => {}\n'.format(code, ext)
                    raise WSFileError(ID='fmt', offender=datafile, extra=message)
            all_data, other_info = IO.read_data(datafile=datafile,
                                                   site_names=self.site_names,
                                                   file_format=self.file_format, invType=invType)
            self.site_names = other_info['site_names']
            self.inv_type = other_info['inversion_type']
            self.origin = other_info['origin']
            self.UTM_zone = other_info['UTM_zone']
            self.dimensionality = other_info['dimensionality']
            self.sites = {}

            for site_name, site in all_data.items():
                cc = 0
                if progress_bar:
                    if cc == 0:
                        progress_bar.input_init.emit('data')
                        cc += 1
                    progress_bar.counter.emit()
                    cc += 1

                self.sites.update({site_name:
                                   Site(name=site_name,
                                        data=site['data'],
                                        errors=site['errors'],
                                        errmap=site.get('errmap', None),
                                        periods=site['periods'],
                                        locations=site['locations'],
                                        azimuth=site['azimuth'],
                                        errfloorZ=site.get('errFloorZ', 0),
                                        errfloorT=site.get('errFloorT', 0),
                                        solve_static=site.get('SolveStatic', 0),
                                        file_format=self.file_format,
                                        fields=site.get('fields', None)
                                        )})
            # if not self.site_names:
            #     self.site_names = [site for site in self.sites.keys()]
            self.periods = self.sites[self.site_names[0]].periods
            self.azimuth = self.sites[self.site_names[0]].azimuth
            # Start from the floors the file's errors were set with. Sites floored their
            # errors with the defaults when created (other than ModEM's, which are used as
            # they are); these floors leave the file's errors as they are. WSINV3DMT files
            # hold the errors before the floor, so those keep the defaults.
            file_format = str(self.file_format).lower()
            if file_format != 'wsinv3dmt':
                self.error_floors = self.estimate_error_floors()
                for site in self.sites.values():
                    if file_format == 'modem':
                        site.error_floors.update(self.error_floors)
                    else:
                        site.apply_error_floor(error_floors=self.error_floors)
        else:
            self.sites = {}
        if invType:
            self.inv_type = invType

    def generate_synthetic_data(self, site_locations, periods=None, site_names=None, inv_type=5):
        """Populate ``sites`` with placeholder data at the given station locations.

        Every component of ``inv_type`` is filled with a tiny constant value
        and unit errors; ``site_locations`` are assumed to be in the Lambert
        projection and are converted to lat/long.

        Parameters
        ----------
        site_locations : numpy.ndarray
            ``(NS, 2)`` array of ``(x, y)`` positions.
        periods : sequence of float, optional
            Default is 60 points log-spaced over 1e-2..1e3 s.
        site_names : list of str, optional
            Default ``['site_0', 'site_1', ...]``.
        inv_type : int, optional
            Inversion type whose components to create.  Default 5.
        """
        NS = site_locations.shape[0]
        if not periods:
            periods = np.logspace(-2, 3, 60)
        NP = len(periods)
        if not site_names:
            site_names = ['site_{}'.format(ii) for ii in range(NS)]

        data = {comp: np.zeros(NP) + 0.0001 for comp in self.INVERSION_TYPES[inv_type]}
        errors = {comp: np.zeros(NP) + 1 for comp in self.INVERSION_TYPES[inv_type]}
        lon, lat = utils.generic_projection(site_locations[:, 0],
                                            site_locations[:, 1],
                                            from_proj='lambert',
                                            to_proj='latlong')
        for ii, site in enumerate(site_names):
            
            locs = {'X': site_locations[ii, 0],
                    'Y': site_locations[ii, 1],
                    'elev': 0,
                    'Lat': lat[ii],
                    'Long': lon[ii]}
            self.sites.update({site:
                               Site(name=site,
                               data=data,
                               errors=errors,
                               errmap=None,
                               periods=periods,
                               locations=locs,
                               azimuth=0,
                               errfloorZ=0.05,
                               errfloorT=0.05,
                               solve_static=0,
                               file_format=None,
                               fields=None)})
        self.periods = periods
        self.site_names = site_names
        self.locations = site_locations
        self.inv_type = inv_type
        self.origin = (0, 0)
        self.UTM_zone = '16N'
        self.dimensionality = '3d'

    @property
    def spatial_units(self):
        return self._spatial_units

    @property
    def has_flagged_data(self):
        """``True`` if any component of any site has a :data:`~gateway_mt.IO.REMOVE_FLAG` error."""
        for site in self.site_names:
            for component in self.components:
                if np.any(self.sites[site].errors[component] == self.REMOVE_FLAG):
                    return True
        return False

    @spatial_units.setter
    def spatial_units(self, units):
        try:
            units = units.lower()
            if units in ('m', 'km'):
                if units != self._spatial_units:
                    self._spatial_units = units
                    if units == 'm':
                        self.locations *= 1000
                    else:
                        self.locations /= 1000
                    for site in self.site_names:
                        self.sites[site].spatial_units = units
            else:
                print('Units {} not understood'.format(units))
                return
        except ValueError:
            print('Units {} not understood'.format(units))

    def auto_set_inv_type(self):
        """Guess ``inv_type`` by matching the component set to :attr:`INVERSION_TYPES`.

        Leaves ``inv_type`` unchanged if no exact match is found.
        """
        if set(self.used_components) == set(Data.INVERSION_TYPES[1]):
            #  Full Impedance
            self.inv_type = 1

        elif set(self.used_components) == set(Data.INVERSION_TYPES[2]):
            #  Off-diagonal Impedance
            self.inv_type = 2

        elif set(self.used_components) == set(Data.INVERSION_TYPES[3]):
            #  Full Tipper
            self.inv_type = 3

        elif set(self.used_components) == set(Data.INVERSION_TYPES[4]):
            #  Off-Diagonal Impedance + Full Tipper
            self.inv_type = 4

        elif set(self.used_components) == set(Data.INVERSION_TYPES[5]):
            #  Full Impedance + Full Tipper
            self.inv_type = 5

        elif set(self.used_components) == set(Data.INVERSION_TYPES[6]):
            #  Phase Tensor
            self.inv_type = 6

        elif set(self.used_components) == set(Data.INVERSION_TYPES[7]):
            #  Phase Tensor + Full Tipper
            self.inv_type = 7

        elif set(self.used_components) == set(Data.INVERSION_TYPES[8]):
            #  2-D TE (ZXY)
            self.inv_type = 8

        elif set(self.used_components) == set(Data.INVERSION_TYPES[9]):
            #  2-D TM (ZYX)
            self.inv_type = 9

        elif set(self.used_components) == set(Data.INVERSION_TYPES[10]):
            #  2-D TE + TM
            self.inv_type = 10

        elif set(self.used_components) == set(Data.INVERSION_TYPES[11]):
            #  Full Rho + Phase
            self.inv_type = 11

        elif set(self.used_components) == set(Data.INVERSION_TYPES[12]):
            #  Off-Diagonal Rho + Phase
            self.inv_type = 12

        elif set(self.used_components) == set(Data.INVERSION_TYPES[13]):
            #  TZY only
            self.inv_type = 13

        elif set(self.used_components) == set(Data.INVERSION_TYPES[14]):
            #  Off-Diagonal Rho + Phase + TZY
            self.inv_type = 14

        elif set(self.used_components) == set(Data.INVERSION_TYPES[15]):
            #  Full Rho + Phase + TZY
            self.inv_type = 15

    def equalize_complex_errors(self):
        """Run :meth:`Site.equalize_complex_errors` on every site."""
        for site in self.site_names:
            self.sites[site].equalize_complex_errors()

    def apply_error_floor(self):
        """Apply :attr:`error_floors` to every site (:meth:`Site.apply_error_floor`)."""
        for site in self.site_names:
            self.sites[site].apply_error_floor(error_floors=self.error_floors)

    def estimate_error_floors(self):
        """Deduce the error floors the data's errors were set with.

        For each group in :attr:`error_floors`, this finds the largest floor
        that leaves every error as it is: the smallest error relative to its
        floor (see :meth:`Site.calculate_error_floor`), over all sites,
        periods and components, leaving out points flagged for removal.
        Floors are usually set as whole percents, so a value within 0.1% of
        one is taken to be that floor; anything else is rounded down to a
        whole percent (0 if below 1%).

        The diagonal impedance floor can't usually be told apart, because the
        off-diagonal floor sets the diagonal errors too. Unless the diagonal
        errors point to a whole-percent floor of their own, it is taken to be
        the off-diagonal floor, or lower if the diagonal errors are smaller
        than that would give. Groups the data has no errors for keep their
        :data:`DEFAULT_ERROR_FLOORS`.

        Returns
        -------
        dict
            ``{group: floor}``, with the keys of :attr:`error_floors`.

        Examples
        --------
        >>> data = Data(datafile='inversion.dat')       # doctest: +SKIP
        >>> data.estimate_error_floors()                 # doctest: +SKIP
        {'Off-Diagonal Impedance': 0.05, 'Diagonal Impedance': 0.05,
         'Tipper': 0.03, 'Rho': 0.03, 'Phase': 0.02}
        """
        ratios = {}
        for site in self.sites.values():
            for group, ratio in site._error_floor_ratios().items():
                ratios[group] = min(ratios.get(group, np.inf), ratio)
        floors = dict(DEFAULT_ERROR_FLOORS)
        whole = {}
        for group, ratio in ratios.items():
            floors[group], whole[group] = _round_error_floor(ratio)
        if 'Diagonal Impedance' in ratios and not whole['Diagonal Impedance']:
            floors['Diagonal Impedance'] = min(floors['Diagonal Impedance'],
                                               floors['Off-Diagonal Impedance'])
        return floors

    def print_lowest_errors(self, components=None):
        """Print which site has the smallest relative actual/used error."""
        all_actual, all_used = ([], [])
        for ii, site in enumerate(self.site_names):
            actual, used = self.sites[site].print_lowest_errors(components=components)
            all_actual.append(np.min(actual))
            all_used.append(np.min(used))
        idx_all = np.argmin(all_actual)
        idx_used = np.argmin(all_used)
        print('Lowest actual: {} at site {}'.format(all_actual[idx_all], self.site_names[idx_all]))
        print('Lowest used: {} at site {}'.format(all_used[idx_used], self.site_names[idx_used]))

    def reset_errors(self, error_floor=None, components=None, sites=None):
        """Reset the given sites' errors to the error floor (:meth:`Site.reset_errors`).

        Parameters
        ----------
        error_floor : dict or float, optional
        components : list of str, optional
        sites : list of str or str, optional
            Sites to reset; all by default.
        """
        if not sites:
            sites = self.site_names
        elif isinstance(sites, str):
            sites = [sites]
        if not error_floor:
            error_floor = self.error_floors
        for site in sites:
            self.sites[site].reset_errors(error_floor=error_floor, components=components)

    def add_noise(self, noise_level=5, components=None, sites=None):
        """Add Gaussian noise to the given sites (:meth:`Site.add_noise`)."""
        if not sites:
            sites = self.site_names
        elif isinstance(sites, str):
            sites = [sites]
        for site in sites:
            self.sites[site].add_noise(noise_level=noise_level, components=components)

    def set_error_map(self):
        """Rebuild every site's error map from scratch.

        Resets each map to ones, then applies, in order, the diagonal-component
        (``XXYY``), high-frequency, outlier and no-data multipliers.
        """
        for site in self.site_names:
            # Make sure the error map is fresh first
            self.sites[site].errmap = self.sites[site].generate_errmap(mult=1)
        self.apply_XXYY_map()
        self.apply_hfreq_map()
        self.apply_outlier_map()
        self.apply_no_data_map()

    def apply_no_data_map(self):
        """Multiply the error map by ``NO_COMP_MAP`` / ``NO_PERIOD_MAP`` where flagged."""
        for site in self.site_names:
            for comp in self.components:
                for ii, flag in enumerate(self.sites[site].flags[comp]):
                    if not (self.sites[site].errors[comp][ii] == self.REMOVE_FLAG):
                        if flag == self.sites[site].NO_COMP_FLAG:
                            self.sites[site].errmap[comp][ii] *= self.NO_COMP_MAP
                        elif flag == self.sites[site].NO_PERIOD_FLAG:
                            self.sites[site].errmap[comp][ii] *= self.NO_PERIOD_MAP

    def apply_outlier_map(self):
        """Run outlier detection on every site (:meth:`Site.detect_outliers`)."""
        for site in self.site_names:
            self.sites[site].detect_outliers(self.OUTLIER_MAP)

    def apply_XXYY_map(self):
        """Multiply the error map of every diagonal (XX/YY) component by ``XXYY_MAP``."""
        for site in self.site_names:
            for comp in self.components:
                    if 'xx' in comp.lower() or 'yy' in comp.lower():
                        self.sites[site].errmap[comp] *= self.XXYY_MAP

    def apply_hfreq_map(self):
        """Multiply the error map by ``HIGHFREQ_MAP`` for periods <= 1e-3 s."""
        idx = np.where(self.periods <= 1 / 1000)
        for site in self.site_names:
            for comp in self.components:
                self.sites[site].errmap[comp][idx] *= self.HIGHFREQ_MAP

    @property
    def NP(self):
        """Number of periods."""
        return len(self.periods)

    @property
    def NS(self):
        """Number of sites."""
        return len(self.sites)

    @property
    def NR(self):
        """Number of components for the current inversion type."""
        return len(self.used_components)

    @property
    def used_components(self):
        """Components used for the current ``inv_type`` (all present components if unset)."""
        if self.inv_type is None:
            components = self.components
        else:
            components = Data.INVERSION_TYPES[self.inv_type]
        return components

    @property
    def inv_type(self):
        """Numeric inversion type; keys of :attr:`INVERSION_TYPES`. See :meth:`auto_set_inv_type`."""
        return self._inv_type

    @inv_type.setter
    def inv_type(self, val):
        if val and val not in Data.INVERSION_TYPES.keys():
            raise Exception('{} is not a valid inversion type'.format(val))
        self._inv_type = val

    def missing_components(self, inv_type):
        """Components inversion type ``inv_type`` needs that the data doesn't have."""
        return [comp for comp in Data.INVERSION_TYPES[inv_type] if comp not in self.components]

    def set_inversion_type(self, inv_type):
        """Set :attr:`inv_type`, and ``dimensionality`` to match it
        ('3D' for types 1 to 7, '2D' otherwise)."""
        self.inv_type = inv_type
        self.dimensionality = '3D' if inv_type in range(1, 8) else '2D'

    def write(self, outfile, to_write=None, file_format='ModEM', use_elevation=False, write_removed=False):
        """Write the data to ``outfile`` (via :func:`gateway_mt.IO.write_data`).

        The data is temporarily converted to metres for writing.

        Parameters
        ----------
        outfile : str
        to_write : {'all', 'DATA', 'ERROR', 'ERMAP'}, optional
            Which fields to write.  Default 'all'.
        file_format : str, optional
            ``'wsinv3dmt'``, ``'modem'``, ``'mare2dem'``, ...  Falls back to
            ``self.file_format`` if falsy.  Default ``'ModEM'``.
        use_elevation : bool, optional
        write_removed : bool, optional
            Also write a ``*_removed`` file that excludes flagged points.
        """
        if not file_format:
            file_format = self.file_format
        units = deepcopy(self.spatial_units)
        self.spatial_units = 'm'
        IO.write_data(data=self, outfile=outfile,
                      to_write=to_write, file_format=file_format,
                      use_elevation=use_elevation)
        if write_removed:
            if outfile.endswith('.dat'):
                new_out = outfile.replace('.dat', '_removed.dat')
            else:
                new_out = outfile + '_removed'
            IO.write_data(data=self, outfile=new_out,
                             to_write=to_write, file_format=file_format,
                             use_elevation=use_elevation, include_flagged=False)
        self.spatial_units = units

    def write_list(self, outfile):
        """Write the site-name list to ``outfile`` (:func:`gateway_mt.IO.write_list`)."""
        IO.write_list(data=self, outfile=outfile)

    def to_vtk(self, outfile, UTM, origin=None, sea_level=0, use_elevation=False):
        """Write the site locations as a VTK point set (:func:`gateway_mt.IO.sites_to_vtk`)."""
        if not origin:
            print('Using origin = (0, 0)')
            origin = (0, 0)
        IO.sites_to_vtk(self, outfile=outfile, origin=origin,
                           UTM=UTM, sea_level=sea_level, use_elevation=use_elevation)

    def write_phase_tensors(self, out_file, verbose=False, scale_factor=1/50, period_idx=None):
        """Write phase-tensor ellipse data (:func:`gateway_mt.IO.write_phase_tensors`)."""
        IO.write_phase_tensors(self, out_file=out_file, verbose=verbose,
                                        scale_factor=scale_factor, period_idx=period_idx)

    def rotate_sites(self, azi):
        """Rotate the locations and every site's data to azimuth ``azi`` (degrees)."""
        if DEBUG:
            print('Rotating site locations and data')
        if azi != self.azimuth:
            if azi < 0:
                azi = 360 + azi
            locs = self.locations
            theta = azi - self.azimuth
            self.locations = utils.rotate_locs(locs, theta)
            for site_name in self.site_names:
                self.sites[site_name].rotate_data(azi)
            self.azimuth = azi

    def location_centre(self):
        """Centre of the stations' bounding box, ``(x, y)``. :meth:`center_locs` moves it to 0, 0."""
        X, Y = self.locations[:, 0], self.locations[:, 1]
        return (np.max(X) + np.min(X)) / 2, (np.max(Y) + np.min(Y)) / 2

    def center_locs(self):
        """Recentre ``locations`` on the bounding-box centre; store it as ``_center``."""
        self.locations, self._center = utils.center_locs(self.locations)
        if DEBUG:
            print('Centering site locations')
            for ii, site in enumerate(self.sites.values()):
                print('Site: {}, X: {}, Y: {}'.format(site.name,
                                                      self.locations[ii, 0],
                                                      self.locations[ii, 1]))

    def get_locs(self, site_list=None, azi=0):
        """Return an ``(N, 2)`` array of ``[X, Y]`` site positions.

        Parameters
        ----------
        site_list : list of str, optional
            Sites (and order) to return; all sites by default.
        azi : float, optional
            If non-zero and different from ``self.azimuth``, rotate the
            positions by ``azi`` degrees before returning.
        """
        if site_list is None:
            site_list = self.site_names
        locs = np.array([[self.sites[name].locations['X'],
                          self.sites[name].locations['Y']]
                         for name in self.site_names])
        if ((azi % 360) != 0) and ((azi % 360) != self.azimuth):
            print('{}, {}'.format(azi, self.azimuth))
            locs = utils.rotate_locs(locs, azi)
        ret_locs = []
        for site in site_list:
            ret_locs.append(locs[self.site_names.index(site),:])
        locs = np.array(ret_locs)
        return locs

    def set_locs(self):
        """Push ``self.locations`` back onto each site's ``locations['X'/'Y']``."""
        for ii, site in enumerate(self.site_names):
            self.sites[site].locations['X'] = self.locations[ii, 0]
            self.sites[site].locations['Y'] = self.locations[ii, 1]

    def check_azi(self):
        """Return the common site azimuth, or ``False`` if the sites disagree."""
        azi = []
        for site in self.sites.values():
            azi.append(site.azimuth)
        if len(set(azi)) != 1:
            print('Inconsistent set of azimuths in data file')
            return False
        else:
            return azi[0]

    def add_site(self, site):
        """Add a :class:`Site`, trimming it to match the existing periods/components.

        If ``site`` has exactly the same periods and components as the current
        data it is added directly.  If it is a superset, the extra
        periods/components are removed and it is added.  Otherwise it is
        rejected with a message.

        Parameters
        ----------
        site : Site
        """
        if self.sites:
            site0 = self.sites[self.site_names[0]]
            if site0.loosely_equal(site):
                self.sites.update({site.name: site})
                self.site_names.append(site.name)
            elif set(site0.periods).issubset(set(site.periods)) and \
                    set(site0.components).issubset(site.components):
                rmcomp = list(set(site.components) - set(site0.components))
                site.remove_components(components=rmcomp)
                rmperiods = list(set(site.periods) - set(site0.periods))
                site.remove_periods(periods=rmperiods)
                self.add_site(site)
            else:
                print('Site not added, as the data periods and/or components do not match.')
        else:  # Adding the first site to the data instance
            self.sites.update({site.name: site})
            self.site_names.append(site.name)
        self.locations = self.get_locs()

    @utils.enforce_input(sites=list)
    def remove_sites(self, sites):
        """Remove the given sites and refresh ``locations``.

        Parameters
        ----------
        sites : list
            Site names or :class:`Site` objects.

        Returns
        -------
        Data
            ``self``, for chaining.
        """
        if len(self.sites.keys()) == 0:
            print('This data instance is already empty...')
            return
        for site in sites:
            try:
                name = site.name
            except AttributeError:
                name = site
            try:
                del self.sites[name]
                self.site_names.remove(name)
                self.locations = self.get_locs()
            except KeyError as e:
                print('Site {} does not exist'.format(name))
        return self

    def add_periods(self, sites):
        """Add periods to every site from a matching donor-site dict.

        Parameters
        ----------
        sites : dict
            ``{site_name: Site}`` providing the periods/data to add for each
            existing site (see :meth:`Site.add_periods`).
        """
        for site in self.sites.values():
            site.error_floors.update(self.error_floors)     # floor the new periods with the table's floors
            self.sites[site.name].add_periods(site=sites[site.name])
        self.periods = self.sites[self.site_names[0]].periods

    @utils.enforce_input(periods=list)
    def remove_periods(self, periods):
        """Remove the given periods from ``self.periods`` and from every site.

        Parameters
        ----------
        periods : list of float
        """
        for site in self.site_names:
            for p in periods:
                self.periods = np.delete(self.periods, np.where(self.periods == p))
            self.sites[site].remove_periods(periods=periods)

    def add_component(self, data):
        """Not implemented.

        Raises
        ------
        NotImplementedError
        """
        raise(NotImplementedError)

    def remove_component(self, component):
        """Not implemented.

        Raises
        ------
        NotImplementedError
        """
        raise(NotImplementedError)

    def _check_consistency(self):
        """Check name/component/period agreement across ``sites``.

        Returns
        -------
        tuple of bool
            ``(names_match, components_match, periods_match, per_site_components_match)``.
        """
        name_check = set(self.site_names) == set([site_name for site_name in self.sites.keys()])
        comp_check = set(self.components) == set([comp for site in self.sites.values()
                                                  for comp in site.components])
        site_pers = [[period for period in site.periods] for site in self.sites.values()]
        site_per_check = all([np.equal(site_pers[0], p).all() for p in site_pers])
        site_comps = [[comp for comp in site.components] for site in self.sites.values()]
        site_comp_check = all([set(site_comps[0]) == set(comps) for comps in site_comps])
        return name_check, comp_check, site_per_check, site_comp_check

    def check_compromised_data(self, threshold=0.75):
        """Flag sites whose off-diagonal impedance signs look inverted.

        For each site, if more than ``threshold`` of the ``ZXYR``/``ZYXI``
        values are negative (or ``ZXYI``/``ZYXR`` positive), the site/components
        are reported and returned.

        Parameters
        ----------
        threshold : float, optional
            Fraction of periods with the "wrong" sign to trigger a flag.
            Default 0.75.

        Returns
        -------
        dict
            ``{site_name: [flagged components]}``.
        """
        positive = ('ZXYR', 'ZYXI')
        negative = ('ZXYI', 'ZYXR')
        flagged_sites = {}
        for site in self.sites.values():
            comps = {'ZXYR': False, 'ZXYI': False,
                     'ZYXR': False, 'ZYXI': False}
            NP = len(site.periods)
            for comp in positive:
                if ((sum(site.data[comp] < 0) / NP) > threshold):
                    comps[comp] = True
            for comp in negative:
                if ((sum(site.data[comp] > 0) / NP) > threshold):
                    comps[comp] = True
            if any(comps.values()):
                flagged_comps = [comp for (comp, flag) in comps.items() if flag]
                flagged_sites.update({site.name: flagged_comps})
                print('Flagging site {}'.format(site.name))
                print('Inverted data at {}'.format(flagged_comps))
        return flagged_sites

    def calculate_PT_errors(self, n_realizations):
        """Monte-Carlo the phase-tensor errors for every site (:meth:`Site.calculate_PT_errors`)."""
        for site in self.site_names:
            self.sites[site].calculate_PT_errors(n_realizations)

    def average_rho(self, comp='ssq'):
        """Apparent resistivity per period/site, and its log-mean over sites.

        Parameters
        ----------
        comp : str, optional
            Component/invariant passed to :func:`gateway_mt.utils.compute_rho`.
            Default ``'ssq'`` (needs the full impedance tensor).

        Returns
        -------
        rho : numpy.ndarray
            ``(NP, NS)`` apparent resistivity; flagged points are NaN.
        avg : numpy.ndarray
            ``(NP,)`` geometric mean of ``rho`` over sites.
        """
        rho = np.zeros((self.NP, self.NS))
        for ii, site_name in enumerate(self.site_names):
            site = self.sites[site_name]
            rho[:, ii] = utils.compute_rho(site, calc_comp=comp, errtype='None')[0]
            idx = np.where(site.used_error['ZXYR'] == self.REMOVE_FLAG)
            for jj in idx:
                rho[jj, ii] = np.nan
        return rho, 10**np.nanmean(np.log10(rho), axis=1)

class Model(object):
    """A 3-D resistivity model on a rectilinear mesh.

    The mesh is stored as cell *edges* in ``_dx``/``_dy``/``_dz`` and cell
    *sizes* in ``_xCS``/``_yCS``/``_zCS``; the public ``dx``/``dy``/``dz`` and
    ``xCS``/``yCS``/``zCS`` properties keep the two representations in sync.
    ``vals`` is the ``(nx, ny, nz)`` array of cell resistivities.

    A model can be read from file (``modelfile``), or a dummy mesh can be
    generated around a :class:`Data` object's site locations (``data=``).

    Attributes
    ----------
    vals : numpy.ndarray
        Cell resistivities, shape ``(nx, ny, nz)``.
    dx, dy, dz : list of float
        Cell edge coordinates (metres or km per ``spatial_units``); length
        ``n* + 1``.
    xCS, yCS, zCS : list of float
        Cell sizes; length ``n*``.
    origin : tuple of float
        ``(x, y)`` offset of the local mesh origin in the model's CRS.
    UTM_zone : str or None
    coord_system : {'local', 'UTM', 'lambert', 'latlong'}
    background_resistivity : float
        Fill value for generated meshes and out-of-range interpolation.
    resolution : numpy.ndarray or list
        Optional model resolution grid (same shape as ``vals``).
    cov_exceptions : numpy.ndarray or None
        Per-cell covariance exception codes (see :meth:`set_exceptions`).
    """
    RHO_AIR = 1e10
    RHO_OCEAN = 0.3
    AIR_EXCEPTION = 0
    OCEAN_EXCEPTION = 9

    def __init__(self, modelfile='', covariance_file='', file_format='modem3d', data=None, progress_bar=None):
        """Read a model file, or generate a dummy mesh around a data object.

        Parameters
        ----------
        modelfile : str, optional
            Model file to read.
        covariance_file : str, optional
            ModEM covariance file to read alongside it.
        file_format : str, optional
            Model file format.  Default ``'modem3d'``.
        data : Data, optional
            If given (and no ``modelfile``), build a 60x60x60 half-space mesh
            spanning the site locations.
        progress_bar : optional
            Qt progress-bar widget for the GUIs.
        """
        self._xCS = []
        self._yCS = []
        self._zCS = []
        self._dx = []
        self._dy = []
        self._dz = []
        self.vals = []
        self.cov_exceptions = []

        self.background_resistivity = 2500
        self.resolution = []
        self.file = modelfile
        self.origin = (0, 0)
        self.UTM_zone = None
        self.coord_system = 'local'
        self._spatial_units = 'm'
        if modelfile:
            self.__read__(modelfile=modelfile, file_format=file_format)
        elif data:
            self.generate_dummy_model()
            x_size = utils.default_cell_size(data.locations[:, 0])
            y_size = utils.default_cell_size(data.locations[:, 1])
            self.generate_mesh(site_locs=data.locations, regular=True, min_x=x_size, min_y=y_size,
                               num_pads=5, pad_mult=1.2)
            self.generate_zmesh(min_depth=1, max_depth=500000, increase_factor=1.2)
            self.update_vals()
        if covariance_file:
            self.read_covariance(covariance_file)
        else:
            self.sigma_x, self.sigma_y, self.sigma_z = 0.3, 0.3, 0.3
            self.num_smooth = 1
            self.cov_exceptions = None

    @property
    def spatial_units(self):
        return self._spatial_units

    @property
    def elevation(self):
        """``dz`` edges shifted so 0 is the top of the first non-air layer.

        The air/ground boundary is the shallowest layer with no cell above
        ``1e8`` ohm-m.
        """
        for iz in range(self.nz):
            if not np.any(self.vals[:, :, iz] > 1e8):
                break
        return self._dz - self._dz[iz]

    @spatial_units.setter
    def spatial_units(self, units):
        try:
            units = units.lower()
            if units in ('m', 'km'):
                if units != self._spatial_units:
                    self._spatial_units = units
                    if units == 'm':
                        self._dx = [x * 1000 for x in self._dx]
                        self._dy = [y * 1000 for y in self._dy]
                        self._dz = [z * 1000 for z in self._dz]
                    else:
                        self._dx = [x / 1000 for x in self._dx]
                        self._dy = [y / 1000 for y in self._dy]
                        self._dz = [z / 1000 for z in self._dz]
            else:
                print('Units {} not understood'.format(units))
                return
        except ValueError:
            print('Units {} not understood'.format(units))

    @property
    def center(self):
        """``(x, y)`` mean of the ``dx`` / ``dy`` edge coordinates (5 d.p.)."""
        x, y = (np.mean(self.dx), np.mean(self.dy))
        x, y = (np.around(x, decimals=5), np.around(y, decimals=5))
        return x, y

    def cell_centers(self):
        """Return ``(x, y, z)`` arrays of cell-centre coordinates (lengths ``nx``/``ny``/``nz``)."""
        x, y, z = [np.zeros(self.nx),
                   np.zeros(self.ny),
                   np.zeros(self.nz)]
        for ii in range(len(self.dx) - 1):
            x[ii] = (self.dx[ii] + self.dx[ii + 1]) / 2
        for ii in range(len(self.dy) - 1):
            y[ii] = (self.dy[ii] + self.dy[ii + 1]) / 2
        for ii in range(len(self.dz) - 1):
            z[ii] = (self.dz[ii] + self.dz[ii + 1]) / 2
        return x, y, z

    def depth_weighted_rho(self, idx_0, idx_1):
        """Bulk resistivity of the depth slab ``[idx_0:idx_1]`` (total thickness / conductance)."""
        conductance = self.conductance(idx_0, idx_1)
        return (1 / conductance) * np.sum(self.dz[idx_0:idx_1])

    def conductance(self, idx_0, idx_1):
        """Depth-integrated conductance over layers ``idx_0..idx_1``.

        Returns
        -------
        numpy.ndarray
            ``(nx, ny)`` array of ``sum(dz / rho)`` over the layer range.
        """
        conductance = np.zeros((self.nx, self.ny))
        for ii in range(idx_0, idx_1):
            conductance += self.zCS[ii] * (1 / self.vals[:, :, ii])
        return conductance

    def set_exceptions(self):
        """Build ``cov_exceptions``: 1 everywhere, ``AIR_EXCEPTION`` in air cells, ``OCEAN_EXCEPTION`` in ocean cells."""
        self.cov_exceptions = np.ones(self.vals.shape)
        self.cov_exceptions[self.vals == self.RHO_AIR] = self.AIR_EXCEPTION
        self.cov_exceptions[self.vals == self.RHO_OCEAN] = self.OCEAN_EXCEPTION

    def generate_half_space(self):
        """Set ``vals`` to a uniform :attr:`background_resistivity` half-space."""
        self.vals = np.zeros((self.nx, self.ny, self.nz)) + self.background_resistivity

    def generate_dummy_model(self):
        """Set up a 60x60x60 unit-cell half-space as a placeholder mesh."""
        self.isotropic = True
        self._xCS = [1] * 60
        self._yCS = [1] * 60
        self._zCS = [1] * 60
        self.vals = np.zeros((60, 60, 60)) + self.background_resistivity
        self.rho_x = np.zeros((60, 60, 60)) + self.background_resistivity
        self.rho_y, self.rho_z = [], []
        self.dip, self.slant, self.strike = [], [], []
        self.xCS = [1] * 60
        self.yCS = [1] * 60
        self.zCS = [1] * 60

    def import_1D(self, rho_x, dz, rho_y=None):
        """Overwrite the model with a laterally uniform 1-D profile.

        The 1-D profile ``(dz, rho_x)`` is interpolated onto this model's
        vertical mesh and broadcast across every column.

        Parameters
        ----------
        rho_x : sequence of float
            1-D resistivity profile.
        dz : sequence of float
            Depths for ``rho_x``.
        rho_y : sequence of float, optional
            Second resistivity axis. If given, the model becomes anisotropic:
            ``rho_y`` from this profile, ``rho_z`` equal to ``rho_x``, and no
            rotation (``strike`` / ``dip`` / ``slant`` all 0).
        """
        new_vals = np.interp(self.dz, dz, rho_x,
                             left=rho_x[0], right=rho_x[-1])
        for zz, val in enumerate(new_vals[:-1]):
            self.vals[:,:,zz] = val
        self.rho_x = self.vals
        if rho_y is not None:
            # Each axis needs its own array (they used to share one, so rho_y overwrote rho_x)
            new_vals = np.interp(self.dz, dz, rho_y, left=rho_y[0], right=rho_y[-1])
            self.rho_y = np.copy(self.rho_x)
            for zz, val in enumerate(new_vals[:-1]):
                self.rho_y[:, :, zz] = val
            self.rho_z = np.copy(self.rho_x)
            self.dip, self.slant, self.strike = [np.zeros(shape=self.vals.shape) for _ in range(3)]
            self.isotropic = False


    def __read__(self, modelfile='', file_format='modem3d'):
        """Read a model file (via :func:`gateway_mt.IO.read_model`) and populate the mesh + ``vals``.

        Anisotropic formats (``em3dani`` / ``mt3dani``, or any file carrying a
        ``rho_y``) also set ``rho_x``/``rho_y``/``rho_z`` and
        ``strike``/``dip``/``slant`` and clear ``isotropic``.
        """
        if modelfile:
            mod, dim = IO.read_model(modelfile=modelfile, file_format=file_format)
            self.file_name = modelfile
            # Set up these first so update_vals isn't called
            if file_format.lower() in ('em3dani', 'mt3dani') or mod.get('rho_y', None) is not None:
                self.rho_x = mod['rho_x']
                self.rho_y = mod['rho_y']
                self.rho_z = mod['rho_z']
                self.strike = mod['strike']
                self.dip = mod['dip']
                self.slant = mod['slant']
                self.isotropic = False
            else:
                self.rho_x = mod['vals']
                self.rho_y = []
                self.rho_z = []
                self.strike = []
                self.dip = []
                self.slant = []
                self.isotropic = True
            self.dimensionality = dim
            self._xCS = mod['xCS']
            self._yCS = mod['yCS']
            self._zCS = mod['zCS']
            self.vals = mod['vals']
            self.xCS = mod['xCS']
            self.yCS = mod['yCS']
            self.zCS = mod['zCS']

    def read_covariance(self, covariance_file=''):
        """Read a ModEM covariance file, applying it only if its dimensions match this mesh.

        Sets ``sigma_x``/``sigma_y``/``sigma_z``, ``num_smooth`` and
        ``cov_exceptions``.
        """
        if covariance_file:
            NX, NY, NZ, sigma_x, sigma_y, sigma_z, num_smooth, cov_exceptions = IO.read_covariance(covariance_file)
            if (NX == self.nx) and (NY == self.ny) and (NZ == self.nz):
                self.sigma_x = sigma_x
                self.sigma_y = sigma_y
                self.sigma_z = sigma_z
                self.num_smooth = num_smooth
                self.cov_exceptions = cov_exceptions

    def to_vtk(self, outfile=None, sea_level=0, origin=None, UTM=None):
        """Write the model as a VTK structured grid (:func:`gateway_mt.IO.model_to_vtk`)."""
        if origin:
            self.origin = origin
        if UTM:
            self.UTM_zone = UTM
        if not outfile:
            print('Must specify output file name')
            return
        IO.model_to_vtk(self, outfile=outfile, sea_level=sea_level)

    def to_local(self):
        """Reset ``dx``/``dy`` to a local frame centred on the mesh (from the cell sizes)."""
        self._dx = np.cumsum([0] + self.xCS)
        self._dx = list(self._dx - self._dx[-1] / 2)
        self._dy = np.cumsum([0] + self.yCS)
        self._dy = list(self._dy - self._dy[-1] / 2)
        self.coord_system = 'local'

    def project_model(self, system='local', origin=None, utm_zone=None):
        """Reproject the mesh between ``'local'``, ``'utm'``, ``'lambert'`` and ``'latlong'``.

        Known to be approximate: rectangular meshes do not map cleanly to and
        from lat/long.  Prefer :meth:`to_local` / :meth:`to_UTM` /
        :meth:`to_lambert` / :meth:`to_latlong` for the common cases.
        """
        def calculate_projection(dx, dy, from_proj, to_proj):

                x_ref = dx[round(len(dx)/2)]
                y_ref = dy[round(len(dy)/2)]
                x, tmp = utils.generic_projection(x=dx, y=y_ref * np.ones(len(dx)),
                                                  from_proj=from_proj,
                                                  to_proj=to_proj)
                tmp, y = utils.generic_projection(x=x_ref * np.ones(len(dy)), y=dy,
                                                  from_proj=from_proj,
                                                  to_proj=to_proj)
                    # lons.append(lon)
                return x, y

        system = system.lower()
        if self.coord_system == system:
            print('Already in {}'.format(system))
            return True, ''
        elif system == 'latlong':
            print('Latlong model transformation not implemented')
            return
        if system.lower() not in ('local', 'utm', 'lambert', 'latlong'):
            msg = 'Coordinate system {} not recognized'.format(system)
            print(msg)
            return False, msg
        if self.coord_system == 'local':
            if origin is None:
                msg = 'An origin must be provided when projecting from local coordinates'
                print(msg)
                return False, msg
            if system in ('utm', 'lambert'):
                if utm_zone:
                    self.UTM_zone = utm_zone
                self.origin = origin
                self._dx = [x + self.origin[1] for x in self._dx]
                self._dy = [y + self.origin[0] for y in self._dy]

            elif system == 'latlong':
                self.project_model(system='lambert', origin=origin)
                self._dy, self._dx = calculate_projection(dx=self._dy, dy=self._dx,
                                                          from_proj=self.coord_system,
                                                          to_proj=system)
                # lon, lat = utils.generic_projection(x=self._dy, y=self._dx,
                #                                     from_proj=self.coord_system,
                #                                     to_proj=system,
                #                                     utm_zone=utm_zone)
                # x_ref = self.dx[round(self.nx)]
                # y_ref = self.dy[round(self.ny)]
                # # lats, lons = [], []
                # # for xx in self._dx:
                # lat, tmp = utils.generic_projection(x=self._dx, y=y_ref * np.ones(len(self._dx)),
                #                                     from_proj=self.coord_system,
                #                                     to_proj=system)
                #     # lats.append(lat)
                # # for yy in self._dy:
                # tmp, lon = utils.generic_projection(x=x_ref * np.ones(len(self._dy)), y=self._dy,
                #                                     from_proj=self.coord_system,
                #                                     to_proj=system)
                #     # lons.append(lon)
                # self._dx = list(lat)
                # self._dy = list(lon)
                # lon = utils.unproject(number, letter,
                #               self._dy,
                #               [self.dx[round(len(self.dx) / 2)] for iy in self.dy])[0]
                # lat = utils.unproject(number, letter,
                #               [self.dy[round(len(self.dy) / 2)] for ix in self.dx],
                #               self._dx)[1]
        else:
            if system == 'local':
                origin = (np.mean(self.dy), np.mean(self.dx))
                print('Origin is {}'.format(origin))
                self._dx = [x - origin[1] for x in self._dx]
                self._dy = [y - origin[0] for y in self._dy]
            # elif system == 'latlong':
                # self.project_model(system='lambert', origin=origin)
                # self._dy, self._dx = calculate_projection(dx=self._dy, dy=self._dx,
                                                          # from_proj=self.coord_system,
                                                          # to_proj=system)
            else:
                self.project_model(system='local')
                self.project_model(system='lambert', origin=origin)
                # self._dy, self._dx = calculate_projection(dx=self._dy, dy=self._dx,
                                                          # from_proj=self.coord_system,
                                                          # to_proj=system)
        self.coord_system = system
        # elif self.coord_system == 'utm':
        #     if system == 'local':
        #         origin = (np.mean(self.dy), np.mean(self.dx))
        #         self._dx = [x + origin[1] for x in self._dx]
        #         self._dy = [y + origin[1] for y in self._dy]
        #     elif system == 'latlong':

        #         lon = utils.unproject(number, letter,
        #                       self._dy,
        #                       [self.dx[round(len(self.dx) / 2)] for iy in self.dy])[0]
        #         lat = utils.unproject(number, letter,
        #                       [self.dy[round(len(self.dy) / 2)] for ix in self.dx],
        #                       self._dx)[1]
        #         self._dx, self._dy = (lat, lon)
        #     elif system == 'lambert':
        #         self.origin = origin
        #         self._dx = [x + self.origin[1] for x in self._dx]
        #         self._dy = [y + self.origin[0] for y in self._dy]
        # elif self.coord_system == 'lambert':
        # self.coord_sytem = system
    def to_UTM(self, origin=None):
        """Convert the mesh coordinates to UTM.

        From ``'local'`` this shifts by ``origin`` (``(Easting, Northing)``);
        from ``'latlong'`` it projects into ``UTM_zone``.

        Parameters
        ----------
        origin : tuple of float, optional
            ``(Easting, Northing)``; required from a local mesh if
            ``self.origin`` is unset.

        Returns
        -------
        bool
            ``True`` on success, ``False`` if it could not convert.
        """
        if self.coord_system == 'local':
            if origin is not None:
                self.origin = origin
            elif self.origin is None:
                print('Must specify origin if model.origin is not set')
                return False
            self._dx = [x + self.origin[1] for x in self._dx]
            self._dy = [y + self.origin[0] for y in self._dy]
        elif self.coord_system == 'latlong':
            # self._dy, self._dx = utils.project((self._dx, self._dy))
            self._dy, self._dx = utils.project((self._dx, self._dy), zone=self.UTM_zone[:-1], letter=self.UTM_zone[-1])
        elif self.coord_system == 'UTM':
            print('Already in UTM')
            return False
        self.coord_system = 'UTM'
        return True

    def to_lambert(self, origin=None):
        """Convert the mesh coordinates to the Lambert projection (EPSG:3979).

        Returns
        -------
        bool
            ``True`` on success, ``False`` if it could not convert.
        """
        if self.coord_system == 'local':
            if origin is not None:
                self.origin = origin
            elif self.origin is None:
                print('Must specify origin if model.origin is not set')
                return False
            self._dx = [x + self.origin[1] for x in self._dx]
            self._dy = [y + self.origin[0] for y in self._dy]
        elif self.coord_system == 'latlong':
            # self._dy, self._dx = utils.project((self._dx, self._dy))
            self._dy, self._dx = utils.to_lambert(self._dx, self._dy)
        elif self.coord_system == 'UTM':
            if origin is not None:
                self.origin = origin
                self._dx = [x + self.origin[1] for x in self._dx]
                self._dy = [y + self.origin[0] for y in self._dy]
            else:
                print('Need to specify origin for lambert conversion')
                return False
            return False
        self.coord_system = 'lambert'
        return True

    def to_latlong(self, zone=None):
        """Convert the mesh coordinates to geographic lat/long.

        Converts via UTM if the mesh is currently local.

        Parameters
        ----------
        zone : str, optional
            UTM zone (e.g. ``'16N'``); used if ``self.UTM_zone`` is unset.
        """
        if self.coord_system == 'latlong':
            print('Already in latlong')
            return
        if self.coord_system == 'local':
            print('Trying to convert from local to UTM first...')
            ret = self.to_UTM()
            if not ret:
                print('Transformation not possible. Convert to UTM first.')
                return
        if not self.UTM_zone:
            self.UTM_zone = zone
        if not self.UTM_zone:
            print('UTM zone must be set or given')
            return
        if 'lam' in self.UTM_zone.lower():
            lam_x, lam_y = utils.to_lambert(self._dx, self._dy)
        if len(self.UTM_zone) == 2:
            number = int(self.UTM_zone[0])
        else:
            number = int(self.UTM_zone[:2])
        letter = self.UTM_zone[-1]
        lon = utils.unproject(number, letter,
                              self._dy,
                              [self.dx[round(len(self.dx) / 2)] for iy in self.dy])[0]
        lat = utils.unproject(number, letter,
                              [self.dy[round(len(self.dy) / 2)] for ix in self.dx],
                              self._dx)[1]
        self._dx, self._dy = (lat, lon)
        self.coord_system = 'latlong'
        return (lat, lon)

    def is_half_space(self):
        """``True`` if every cell of ``vals`` equals ``vals[0, 0, 0]``."""
        return np.all(np.equal(self.vals.flatten(), self.vals[0, 0, 0]))

    def update_vals(self, new_vals=None, axis=None, index=None, mode=None):
        """Keep ``vals`` (and the ``rho_*`` arrays) consistent after a mesh edit.

        For a half-space, just resizes to a uniform array.  Otherwise inserts
        or deletes a slice along ``axis`` at ``index``.

        Parameters
        ----------
        new_vals : numpy.ndarray, optional
            Slice to insert (``mode='insert'``).
        axis : int, optional
            0/1/2 for x/y/z.
        index : int, optional
            Slice position (clamped to the valid range).
        mode : {'insert', 'delete', None}, optional
            ``None`` behaves like ``'insert'``.
        """
        if self.isotropic:
            to_update = ['vals', 'rho_x']
        else:
            to_update = ['vals', 'rho_x', 'rho_y', 'rho_z']
        for value in to_update:
            vals = getattr(self, value)
            if self.is_half_space():
                bg = getattr(self, value)[0, 0, 0]
                setattr(self, value, np.ones([self.nx, self.ny, self.nz]) * bg)
            else:
                if index is not None and axis is not None:
                    index = max((min((index, np.size(vals, axis=axis) - 1)), 0))
                    if mode is None or mode == 'insert':
                        setattr(self, value, np.insert(vals, index, new_vals, axis))
                    elif mode == 'delete':
                        setattr(self, value, np.delete(vals, index, axis))
                    else:
                        print('Mode {} not understood'.format(mode))

    def generate_zmesh(self, min_depth, max_depth, num_layers=None, decades=None, increase_factor=None):
        """Build a new vertical mesh and regrid ``vals`` onto it.

        Exactly one of the three sizing options should be given:

        Parameters
        ----------
        min_depth, max_depth : float
            Shallowest / deepest depth (m).
        num_layers : int, optional
            That many log-spaced layers over the range.
        decades : sequence of int, optional
            One layer count per decade of depth.
        increase_factor : float or [[factors], [cutoffs]], optional
            Geometric layer growth: a single ratio, or per-depth ratios with
            their depth cut-offs.  Ratios below 1.05 are raised to 1.05.
        """
        def zmesh_by_decade(min_depth=1, max_depth=500000, NZ=None):
            # Specify the vertical mesh using logarithmically spaced layer thicknesses
            num_decade = int(np.ceil(np.log10(max_depth)) - np.floor(np.log10(min_depth)))
            try:
                if num_decade != len(NZ):
                    print('Number of decades is: {}'.format(num_decade))
                    print('Number of parameters (NZ) given is: {}'.format(len(NZ)))
                    print('len of NZ must be equal to the number of decades.')
                    return
                decade = np.log10(min_depth)
                depths = []
                for n in NZ:
                    dDecade = np.logspace(decade, min(np.floor(decade + 1), np.log10(max_depth)), int(n + 1))
                    decade = np.floor(decade + 1)
                    depths.append(dDecade)
                depths = utils.flatten_list(depths)
                depths = np.array(np.unique(depths))
            except TypeError:
                depths = np.logspace(np.log10(min_depth), np.log10(max_depth), int(NZ))
            depths = utils.to_list(depths)
            depths.insert(0, 0)
            return depths

        def zmesh_by_factor(min_depth, max_depth, increase_factor):
            if len(utils.to_list(increase_factor)) > 1:
                try:
                    increase_factors = increase_factor[0]
                    depth_cutoffs = increase_factor[1]
                    if len(increase_factors) != len(depth_cutoffs):
                        raise IndexError
                except IndexError:
                    print('Increase factor improperly specified. Must either be a single float, or a nested list' +
                          ' specifying increase factors and corresponding depth cutoffs (e.g., [[1.1, 1.2], [10000, 100000]])')
                    print('Defaulting to an increase factor of 1.2')
                    increase_factors = [1.2]
                    depth_cutoffs = [max_depth]
                except TypeError:
                    print('Increase factor improperly specified. Must either be a single float, or a nested list' +
                          ' specifying increase factors and corresponding depth cutoffs (e.g., [[1.1, 1.2], [10000, 100000]])')
                    print('Defaulting to an increase factor of 1.2')
                    increase_factors = [1.2]
                    depth_cutoffs = [max_depth]
            else:
                increase_factors = [increase_factor]
                depth_cutoffs = [max_depth]
            
            counter = 0
            depths = [min_depth]
            print(depths)
            print(max_depth)
            while depths[-1] <= max_depth:
                if increase_factors[counter] < 1.05:
                    increase_factors[counter] = 1.05
                    print('Increase factor cannot be less than 1.05')
                depths.append(depths[-1] * increase_factors[min(counter, len(increase_factors) - 1)])
                if depths[-1] > depth_cutoffs[counter]:
                    counter = min(counter + 1, len(increase_factors) - 1)
            # Make sure that the new depths starts with 0
            depths.insert(0, 0)
            return depths

        if bool(num_layers) + bool(decades) + bool(increase_factor) > 1:
            print('Multiple mesh generation options specified, defaulting to the first.')
        if num_layers:
            z_mesh = np.insert(np.logspace(np.log10(min_depth), np.log10(max_depth), int(num_layers)), 0, 0)
        elif decades:
            z_mesh = zmesh_by_decade(min_depth, max_depth, decades)
        elif increase_factor:
            z_mesh = zmesh_by_factor(min_depth, max_depth, increase_factor)

        # z_mesh = utils.generate_zmesh(min_depth, max_depth, NZ)[0]
        if self.is_half_space():
            self.vals = np.zeros((self.nx, self.ny, self.nz)) + self.background_resistivity
            # print('Mesh generation not setup for non-half-spaces. Converting to half space...')
        else:
            self.vals = utils.regrid_model(self, self.dx, self.dy, z_mesh)
        self.dz = z_mesh
        # self.dz = zmesh

    def generate_mesh(self, site_locs, regular=True, min_x=None, min_y=None,
                      max_x=None, max_y=None, num_pads=None, pad_mult=None):
        """Build new horizontal ``dx``/``dy`` meshes from site locations and regrid ``vals``.

        Delegates to :func:`gateway_mt.utils.generate_lateral_mesh` per axis.

        Parameters
        ----------
        site_locs : numpy.ndarray
            ``(NS, 2)`` array of ``(x, y)`` positions.
        regular : bool, optional
            Even spacing (``True``) or the station-aware mesher.
        min_x, min_y, max_x, max_y : float, optional
            Minimum / maximum cell sizes per axis.
        num_pads, pad_mult : optional
            Currently unused (padding handled elsewhere).
        """
        x_mesh = list(utils.generate_lateral_mesh(site_locs[:, 0],
                                                  min_x=min_x, max_x=max_x, regular=regular)[0])
        y_mesh = list(utils.generate_lateral_mesh(site_locs[:, 1],
                                                  min_x=min_y, max_x=max_y, regular=regular)[0])
        if self.is_half_space():
            # print('Mesh generation not setup for non-half-spaces. Converting to half space...')
            self.vals = np.zeros((self.nx, self.ny, self.nz)) + self.background_resistivity
        else:
            if self.isotropic:
                self.vals = utils.regrid_model(self, x_mesh, y_mesh, self.dz)
                self.rho_x = self.vals
            else:
                self.rho_x = utils.regrid_model(self, x_mesh, y_mesh, self.dz, rho_axis='rho_x')
                self.rho_y = utils.regrid_model(self, x_mesh, y_mesh, self.dz, rho_axis='rho_y')
                self.rho_z = utils.regrid_model(self, x_mesh, y_mesh, self.dz, rho_axis='rho_z')
                self.strike = np.zeros(self.rho_x.shape)
                self.dip = np.zeros(self.rho_x.shape)
                self.slant = np.zeros(self.rho_x.shape)
        self.dx = x_mesh
        self.dy = y_mesh
        # self.dy = ymesh
        # self.dx = xmesh

    def check_new_mesh(self, attr, index, value):
        """Return ``True`` if inserting ``value`` at ``index`` keeps ``attr`` strictly increasing."""
        mesh = getattr(self, attr)
        if index > 0:
            if value <= mesh[index - 1]:
                print('Unable to add mesh: Mesh locations must be strictly increasing')
                return False
        else:
            if value >= mesh[index]:
                print('Unable to add mesh: Mesh locations must be strictly increasing')
                return False
        return True

    # dx/dy/dz_delete and dx/dy/dz_insert edit one mesh line (negative indices
    # count from the end) and call update_vals to keep ``vals`` in sync.
    def dx_delete(self, index):
        """Delete x mesh line ``index`` and the adjacent cell column."""
        if index < 0:
            index = self.nx + index + 1
        del self._dx[index]
        self._xCS = list(np.diff(self._dx))
        self.update_vals(axis=0, index=index, mode='delete')

    def dy_delete(self, index):
        """Delete y mesh line ``index`` and the adjacent cell row."""
        if index < 0:
            index = self.ny + index + 1
        del self._dy[index]
        self._yCS = list(np.diff(self._dy))
        self.update_vals(axis=1, index=index, mode='delete')

    def dz_delete(self, index):
        """Delete z mesh line ``index`` and the adjacent cell layer."""
        if index < 0:
            index = self.nz + index + 1
        del self._dz[index]
        self._zCS = list(np.diff(self._dz))
        self.update_vals(axis=2, index=index, mode='delete')

    def dx_insert(self, index, value):
        """Insert an x mesh line at ``value`` (position ``index``), splitting that cell column."""
        if index < 0:
            index = self.nx + index + 1
        if self.check_new_mesh('dx', index, value):
            mod_idx = max((min((index, self.nx - 1)), 0))
            new_vals = self.vals[max((mod_idx - 1, 0)), :, :]
            self._dx = self._dx[:index] + [value] + self._dx[index:]
            self._xCS = list(np.diff(self._dx))
            self.update_vals(axis=0, index=mod_idx, new_vals=new_vals)

    def dy_insert(self, index, value):
        """Insert a y mesh line at ``value`` (position ``index``), splitting that cell row."""
        if index < 0:
            index = self.ny + index + 1
        if self.check_new_mesh('dy', index, value):
            mod_idx = max((min((index, self.ny - 1)), 0))
            new_vals = self.vals[:, max((mod_idx - 1, 0)), :]
            self._dy = self._dy[:index] + [value] + self._dy[index:]
            self._yCS = list(np.diff(self._dy))
            self.update_vals(axis=1, index=mod_idx, new_vals=new_vals)

    def dz_insert(self, index, value):
        """Insert a z mesh line at ``value`` (position ``index``), splitting that cell layer."""
        if index < 0:
            index = self.nz + index + 1
        if self.check_new_mesh('dz', index, value):
            mod_idx = max((min((index, self.nz - 1)), 0))
            new_vals = self.vals[:, :, max((mod_idx - 1, 0))]
            self._dz = self._dz[:index] + [value] + self._dz[index:]
            self._zCS = list(np.diff(self._dz))
            self.update_vals(axis=2, index=mod_idx, new_vals=new_vals)

    def trim(self, x=(0, 0), y=(0, 0), z=(0, 0)):
        """Return a copy with cells removed from the edges of the mesh.

        Parameters
        ----------
        x, y, z : tuple of int, optional
            Number of cells to remove from the start and the end of each
            axis. For ``z`` that is the top and the bottom.

        Returns
        -------
        Model
            The trimmed copy. This model is unchanged.

        Raises
        ------
        ValueError
            If an axis would be left with no cells.

        Examples
        --------
        Remove 5 padding cells from each side and the bottom 3 layers:

        >>> core = model.trim(x=(5, 5), y=(5, 5), z=(0, 3))
        """
        for axis, (start, end) in zip('xyz', (x, y, z)):
            if start < 0 or end < 0 or start + end >= getattr(self, 'n' + axis):
                raise ValueError('Cannot trim {} and {} cells from the {} axis, which has {}.'.format(
                    start, end, axis, getattr(self, 'n' + axis)))
        trimmed = deepcopy(self)
        for axis, (start, end) in zip('xyz', (x, y, z)):
            delete = getattr(trimmed, 'd{}_delete'.format(axis))
            for _ in range(start):
                delete(0)
            for _ in range(end):
                delete(getattr(trimmed, 'n' + axis))
        return trimmed

    # --- mesh properties -------------------------------------------------- #
    # ``dx``/``dy``/``dz`` are cell edges; ``xCS``/``yCS``/``zCS`` are cell
    # sizes.  Setting either kind rebuilds the other and calls update_vals().

    @property
    def nx(self):
        """Number of cells in x."""
        return len(self._xCS)

    @property
    def ny(self):
        """Number of cells in y."""
        return len(self._yCS)

    @property
    def nz(self):
        """Number of cells in z."""
        return len(self._zCS)

    @property
    def dx(self):
        """x cell edges (length ``nx + 1``)."""
        return self._dx

    @dx.setter
    def dx(self, vals):
        if len(set(vals)) != len(vals):
            print('Mesh lines not unique. Ignoring request.')
            return
        self._dx = vals
        self._xCS = list(np.diff(self._dx))
        self.update_vals()

    @property
    def dy(self):
        """y cell edges (length ``ny + 1``)."""
        return self._dy

    @dy.setter
    def dy(self, vals):
        if len(set(vals)) != len(vals):
            print('Mesh lines not unique. Ignoring request.')
            return
        self._dy = vals
        self._yCS = list(np.diff(self._dy))
        self.update_vals()

    @property
    def dz(self):
        """z cell edges (length ``nz + 1``), depth increasing downward from 0."""
        return self._dz

    @dz.setter
    def dz(self, vals):
        if len(set(vals)) != len(vals):
            print('Mesh lines not unique. Ignoring request.')
            return
        self._dz = vals
        self._zCS = list(np.diff(self._dz))
        self.update_vals()

    @property
    def xCS(self):
        """x cell sizes (length ``nx``)."""
        return self._xCS

    @xCS.setter
    def xCS(self, vals):
        self._xCS = vals
        self._dx = list(np.cumsum([0, *vals]) - np.sum(vals) / 2)
        self.update_vals()

    @property
    def yCS(self):
        """y cell sizes (length ``ny``)."""
        return self._yCS

    @yCS.setter
    def yCS(self, vals):
        self._yCS = vals
        self._dy = list(np.cumsum([0, *vals]) - np.sum(vals) / 2)
        self.update_vals()

    @property
    def zCS(self):
        """z cell sizes (length ``nz``)."""
        return self._zCS

    @zCS.setter
    def zCS(self, vals):
        self._zCS = vals
        self._dz = list(np.cumsum([0, *vals]))
        self.update_vals()

    def write(self, outfile, file_format='modem', use_log=True, use_resistivity=True, use_anisotropy=False, n_param=3):
        """Write the model to ``outfile`` (:func:`gateway_mt.IO.write_model`).

        The mesh is temporarily converted to metres for writing.

        Parameters
        ----------
        outfile : str
        file_format : str, optional
            Default ``'modem'``.
        use_log : bool, optional
            Write ``log`` resistivity/conductivity.  Default True.
        use_resistivity : bool, optional
            Write resistivity rather than conductivity.  Default True.
        use_anisotropy : bool, optional
            Write the ``rho_x``/``rho_y``/``rho_z`` + angle arrays (filled from
            ``rho_x`` where missing).  Default False.
        n_param : int, optional
            Number of anisotropy parameters.  Default 3.
        """
        units = deepcopy(self.spatial_units)
        self.spatial_units = 'm'
        if use_anisotropy:
            if self.rho_y == []:
                self.rho_y = self.rho_x
            if self.rho_z == []:
                self.rho_z = self.rho_x
            if self.slant == []:
                self.slant = np.zeros(shape=self.vals.shape)
            if self.dip == []:
                self.dip = np.zeros(shape=self.vals.shape)
            if self.strike == []:
                self.strike = np.zeros(shape=self.vals.shape)
        IO.write_model(self, outfile,
                       file_format=file_format,
                       use_log=use_log,
                       use_resistivity=use_resistivity,
                       use_anisotropy=use_anisotropy,
                       n_param=n_param)
        self.spatial_units = units

    def write_covariance(self, outfile):
        """Write the ModEM covariance file (:func:`gateway_mt.IO.write_covariance`)."""
        IO.write_covariance(outfile,
                               NX=self.nx,
                               NY=self.ny,
                               NZ=self.nz,
                               exceptions=self.cov_exceptions,
                               sigma_x=self.sigma_x,
                               sigma_y=self.sigma_y,
                               sigma_z=self.sigma_z,
                               num_smooth=self.num_smooth)


class Response(Data):
    """Model responses, i.e. the predicted data from an inversion.

    Identical to :class:`Data` except that :meth:`write` always uses the
    response writer in :mod:`gateway_mt.IO`.
    """

    def write(self, outfile):
        """Write the response to ``outfile`` (:func:`gateway_mt.IO.write_response`).

        The data is temporarily converted to metres for writing.
        """
        units = deepcopy(self.spatial_units)
        self.spatial_units = 'm'
        IO.write_response(self, outfile)
        self.spatial_units = units


class Site(object):
    """All transfer-function data for a single station.

    ``data``, ``errors``, ``used_error``, ``errmap`` and ``flags`` are
    parallel dicts keyed by component name (``'ZXYR'``, ``'ZXYI'``, ...);
    every value is a :class:`numpy.ndarray` aligned to ``periods``.

    Attributes
    ----------
    name : str
    periods : numpy.ndarray
        Periods at which data is available (truncated to 5 sig. figs.).
    components : list of str
        Components present in ``data``.
    data : dict
        ``{component: ndarray}`` of measured values.
    errors : dict
        As-read errors, same structure as ``data``.
    used_error : dict
        Errors actually used (after floors / maps / manual edits); a value of
        :data:`gateway_mt.IO.REMOVE_FLAG` marks a point excluded from inversion.
    errmap : dict
        Integer error-map multipliers and sentinels; all ones for raw data.
    flags : dict
        Per-point status flags.
    error_floors : dict
        The site's own error floors, used by :meth:`apply_error_floor` when
        none are passed. They start from :data:`DEFAULT_ERROR_FLOORS`; a
        :class:`Data` sets them to its own floors.
    locations : dict
        ``{'X', 'Y', 'Lat', 'Long', 'elev'}``.
    azimuth, orig_azimuth : float or None
        Current and original data rotation, degrees.
    phase_tensors : list of PhaseTensor
        One per period, when the full impedance (or phase) tensor is present.
    active_periods : list of int
        Per-period active (1) / inactive (0) flags.
    """
    ACCEPTED_COMPONENTS = ('ZXXR', 'ZXXI',
                           'ZXYR', 'ZXYI',
                           'ZYYR', 'ZYYI',
                           'ZYXR', 'ZYXI',
                           'TZXR', 'TZXI',
                           'TZYR', 'TZYI',
                           'PTXX', 'PTXY',
                           'PTYX', 'PTYY')
    IMPEDANCE_COMPONENTS = ('ZXXR', 'ZXXI',
                            'ZXYR', 'ZXYI',
                            'ZYYR', 'ZYYI',
                            'ZYXR', 'ZYXI')
    TIPPER_COMPONENTS = ('TZXR', 'TZXI',
                         'TZYR', 'TZYI')
    PHASE_TENSOR_COMPONENTS = ('PTXX', 'PTXY',
                               'PTYX', 'PTYY')
    HIGHFREQ_FLAG = -9
    DIAG_FLAG = -99
    OUTLIER_FLAG = -999
    NO_PERIOD_FLAG = -9999
    NO_COMP_FLAG = -99999
    REMOVE_FLAG = IO.REMOVE_FLAG
    FLOAT_CAP = 1e10

    def __init__(self, data={}, name='', periods=None, locations={},
                 errors={}, errmap=None, azimuth=None, flags=None,
                 errfloorZ=None, errfloorT=None, solve_static=0, file_format=None, fields=None):
        """Initialize a Site object.
        Data must a dictionary where the keys are acceptable tensor components,
        and the length matches the number of periods.

        Args:
            data (dict, optional): Description
            name (str, optional): Description
            periods (None, optional): Description
            locations (list, optional): Description
            errors (dict, optional): Description
            errmap (dict, optional): Description
        """
        self.name = name
        self.data = data
        self._spatial_units = 'm'
        self.periods = utils.truncate(periods)
        self.locations = locations
        if not ('elev' in self.locations.keys()):
            self.locations.update({'elev': 0})
        self.errors = errors
        self.components = [key for key in data.keys()]
        self.orig_azimuth = azimuth
        self.azimuth = azimuth
        self.solve_static = solve_static
        self.static_multiplier = 1
        self.minimum_error = 0.000005
        self.use_independent_errors = False
        self.error_floors = dict(DEFAULT_ERROR_FLOORS)
        self.file_format = file_format
        self.fields = fields
        self.phase_tensors = []
        if errfloorZ is None:
            self.errfloorZ = 0.075
        else:
            self.errfloorZ = errfloorZ
        if errfloorT is None:
            self.errfloorT = 0.15
        else:
            self.errfloorT = errfloorT
        if errmap:
            self.errmap = errmap
        else:
            self.errmap = self.generate_errmap(mult=1)
        if flags:
            self.flags = flags
        else:
            self.flags = self.generate_errmap(mult=1)
        if not self.errors or utils.is_all_empties(self.errors):
            self.errors = self.generate_errmap(mult=1)
        if not self.errmap or utils.is_all_empties(self.errmap):
            self.errmap = self.generate_errmap(mult=1)
        try:
            self.used_error = {component: deepcopy(self.errors[component]) for component in self.components}
        except KeyError:
            print('Error information not available.')
            print(self.name)
            self.used_error = {}
        # Don't apply error floors if the input is from ModEM - display exactly the used errors.
        try:
            if not self.file_format.lower() == 'modem':
                self.apply_error_floor()
        except AttributeError:
            self.apply_error_floor()
        self.validate_data()
        self.validate_errors()
        self.check_period_order()
        if set(self.IMPEDANCE_COMPONENTS).issubset(set(self.components)) \
                and self.periods is not None:
            self.calculate_phase_tensors()
        elif set(self.PHASE_TENSOR_COMPONENTS).issubset(set(self.components)) \
                and self.periods is not None:
            self.define_phase_tensor()
        # for comp, val in self.errors.items():
        #     self.used_error.update({comp: val * self.errmap[comp]})

        # Rotate all sites to 0 degrees to start
        # self.rotate_data(azi=0)
        self.active_periods = [1 for p in self.periods]

    @property
    def spatial_units(self):
        return self._spatial_units

    @property
    def used_errors(self):
        """Alias for :attr:`used_error` (the errors actually used)."""
        return self.used_error

    @spatial_units.setter
    def spatial_units(self, units):
        try:
            units = units.lower()
            if units in ('m', 'km'):
                if units != self._spatial_units:
                    self._spatial_units = units
                    if units == 'm':
                        self.locations['X'] *= 1000
                        self.locations['Y'] *= 1000
                        # self.locations['elev'] *= 1000
                    else:
                        self.locations['X'] /= 1000
                        self.locations['Y'] /= 1000
                        # self.locations['elev'] /= 1000
            else:
                print('Units {} not understood'.format(units))
                return
        except ValueError:
            print('Units {} not understood'.format(units))

    @property
    def real_components(self):
        """Components that are not entirely flagged for removal."""
        return [component for component in self.components if not np.all(self.errors[component] == self.REMOVE_FLAG)]

    @property
    def NP(self):
        """Number of periods."""
        return len(self.periods)

    @property
    def NR(self):
        """Number of components (data 'responses')."""
        return len(self.components)

    @property
    def errorfloorZ(self):
        return self.error_floors['Off-Diagonal Impedance']

    @errorfloorZ.setter
    def errorfloorZ(self, val):
        self.error_floors['Off-Diagonal Impedance'] = val

    @property
    def errorfloorT(self):
        return self.error_floors['Tipper']

    @errorfloorT.setter
    def errorfloorT(self, val):
        self.error_floors['Tipper'] = val

    @property
    def swift_skew(self):
        """Swift skew ``|Zxx + Zyy| / |Zxy - Zyx|`` per period."""
        skew = np.abs(((self.data['ZXXR'] + 1j * self.data['ZXXI'] + self.data['ZYYR'] + 1j * self.data['ZYYI'])) /
                        (self.data['ZXYR'] + 1j * self.data['ZXYI'] - self.data['ZYXR'] + 1j * self.data['ZYXI']))
        return skew

    @property
    def det_rho(self):
        """Determinant apparent resistivity per period (:func:`gateway_mt.utils.compute_rho`)."""
        return utils.compute_rho(self, calc_comp='det', errtype='none')[0]

    @property
    def ssq_rho(self):
        """Sum-of-squares apparent resistivity per period (:func:`gateway_mt.utils.compute_rho`)."""
        return utils.compute_rho(self, calc_comp='ssq', errtype='none')[0]

    def validate_data(self):
        """Replace any NaN data values with zero (in place), reporting each fix."""
        for component in self.components:
            if np.any(np.isnan(self.data[component])):
                print('NaN value detected in site {}, {} component'.format(self.name, component))
                print('Setting NaN value to zero')
                self.data[component] = np.nan_to_num(self.data[component])

    def validate_errors(self):
        """Replace any NaN errors with zero, then reset that component to its error floor."""
        for component in self.components:
            if np.any(np.isnan(self.errors[component])):
                print('NaN value detected in site {}, {} component'.format(self.name, component))
                print('Setting NaN value to error floor')
                self.errors[component] = np.nan_to_num(self.errors[component])
                self.reset_errors(components=component)

    @utils.enforce_input(components=list)
    def print_lowest_errors(self, components=None):
        """Print, and return, the smallest relative error per component.

        Parameters
        ----------
        components : list of str, optional
            Components to report; all of them by default.

        Returns
        -------
        all_actual, all_used : list of float
            Minimum ``|errors / data|`` and ``|used_error / data|`` per
            component, in ``components`` order.
        """
        all_actual = []
        all_used = []
        if not components:
            components = self.components
        for component in components:
            min_actual = np.min(np.abs(self.errors[component] / self.data[component]))
            min_used = np.min(np.abs(self.used_error[component] / self.data[component]))
            print([self.name, component])
            print('Actual: {}, Used: {}'.format(min_actual, min_used))
            all_actual.append(min_actual)
            all_used.append(min_used)
        return all_actual, all_used

    def check_period_order(self):
        """Sort ``periods`` ascending and reorder every data/error array to match."""
        sorted_periods = np.sort(self.periods)
        if np.any(sorted_periods != self.periods):
            if np.any(sorted_periods != self.periods[::-1]):
                print('Site {} periods not in order. Reordering them...'.format(self.name))
            sort_idx = np.argsort(self.periods)
            self.periods = sorted_periods
            for comp in self.components:
                self.data[comp] = self.data[comp][sort_idx]
                self.errors[comp] = self.errors[comp][sort_idx]
                self.used_error[comp] = self.used_error[comp][sort_idx]
                self.errmap[comp] = self.errmap[comp][sort_idx]

    def equalize_complex_errors(self):
        """Give the real and imaginary parts of each Z/T component a common error.

        For every impedance/tipper component the real- and imaginary-part
        errors (both ``errors`` and ``used_error``) are set to the larger of
        the two, so the complex datum has an isotropic error.
        """
        components = set([component[:3] for component in self.components])
        for comp in components:
            if comp.lower().startswith(('t', 'z')):
                error = np.maximum(self.used_error[comp + 'R'], self.used_error[comp + 'I'])
                self.used_error[comp + 'R'] = deepcopy(error)
                self.used_error[comp + 'I'] = deepcopy(error)
                error = np.maximum(self.errors[comp + 'R'], self.errors[comp + 'I'])
                self.errors[comp + 'R'] = deepcopy(error)
                self.errors[comp + 'I'] = deepcopy(error)

    def calculate_error_floor(self, error_floor=None, components=None):
        """Compute the error-floor error array for each component.

        The floor depends on the component group: off-diagonal impedance uses
        ``0.5 * |Zxy - Zyx| * floor``, diagonal impedance a percentage of the
        datum, tipper the max of a constant and a percentage, phase tensor
        ``tan(deg2rad(phase_floor))``, etc.  Values below
        :attr:`minimum_error` are raised to it.

        Parameters
        ----------
        error_floor : dict or float, optional
            Relative floors per group (keys of :attr:`error_floors`), or one
            value for all.  Defaults to :attr:`error_floors`.  Note: passing
            this argument also overwrites :attr:`error_floors`.
        components : list of str or str, optional
            Components to compute; all by default.

        Returns
        -------
        dict
            ``{component: ndarray}`` of floor errors (5 sig. figs.).
        """
        if error_floor is None:
            error_floor = self.error_floors
        if not components:
            components = self.components
        elif not isinstance(components, list):
            components = [components]
        error_floors = self.error_floors
        if error_floors is not None:
            try:
                for key in error_floors.keys():
                    error_floors[key] = error_floor[key]
            except TypeError:
                for key in error_floors.keys():
                    error_floors[key] = error_floor
        returned_errors = {component: [] for component in components}
        for component in components:
            if 'log10' in component:
                new_errors = np.log10(1 + error_floors['Rho']) * np.ones(self.data[component].shape)
            elif 'phase' in component.lower() or 'phs' in component.lower():
                new_errors = error_floors['Phase'] * 100 * np.ones(self.data[component].shape)
            elif 'pt' in component.lower():
                new_errors = (np.tan(np.deg2rad((error_floors['Phase'] * 100))) *
                              np.ones(self.data[component].shape))
            elif component.startswith('Z'):
                if 'XX' in component or 'YY' in component:
                    if self.use_independent_errors:
                        new_errors = np.abs(self.data[component] * error_floors['Diagonal Impedance'])
                    else:
                        zxy = self.data['ZXYR'] + 1j * self.data['ZXYI']
                        zyx = self.data['ZYXR'] + 1j * self.data['ZYXI']
                        # zxyr = abs(self.data['ZXYR'])
                        # zxyi = abs(self.data['ZXYI'])
                        # zyxr = abs(self.data['ZYXR'])
                        # zyxi = abs(self.data['ZYXI'])
                        # offdiag_errors = error_floors['Off-Diagonal Impedance'] * np.sqrt(np.abs(zxy * zxy.conjugate() +
                        #                                                                          zyx * zyx.conjugate()) / 2)
                        # offdiag_errors = error_floors['Off-Diagonal Impedance'] * (np.mean([np.abs(zxy), np.abs(zyx)]))
                        offdiag_errors = error_floors['Off-Diagonal Impedance'] * 0.5 * abs(zxy - zyx)
                        # offdiag_errors = error_floors['Off-Diagonal Impedance'] * ((zxyr + zxyi + zyxr + zyxi) / 4)
                        diag_errors = np.abs(self.data[component] * error_floors['Diagonal Impedance'])
                        new_errors = np.maximum(offdiag_errors, diag_errors)
                else:
                    z = self.data[component[:-1] + 'R'] + 1j * self.data[component[:-1] + 'I']
                    z = np.sqrt(z * z.conjugate())
                    new_errors = np.abs(z * error_floors['Off-Diagonal Impedance'])
                    # new_errors = np.abs(self.data[component] * error_floors['Off-Diagonal Impedance'])
            elif component.startswith('T'):
                const_error = np.abs(np.ones(self.data[component].shape) * error_floors['Tipper'])
                perc_error = np.abs(self.data[component]) * error_floors['Tipper']
                # new_errors = np.abs(np.ones(self.data[component].shape) * error_floors['Tipper'])
                new_errors = np.maximum(const_error, perc_error)
            elif 'rho' in component.lower():
                new_errors = np.abs(self.data[component] * error_floors['Rho'])
            # new_errors[new_errors == 0] = np.median(new_errors)
            new_errors[new_errors < self.minimum_error] = self.minimum_error
            returned_errors[component] = utils.truncate(new_errors)
        return returned_errors

    def _error_floor_ratios(self):
        """The smallest error relative to its floor, per floor group.

        The inverse of :meth:`calculate_error_floor`: for each point, the
        floor value that would give its error (``errors * errmap``). The
        smallest over the site is the largest floor that leaves all of its
        errors as they are. Points flagged for removal are left out, and the
        diagonal impedance is taken relative to the datum itself. Used by
        :meth:`Data.estimate_error_floors`.

        Returns
        -------
        dict
            ``{group: float}`` for the groups the site has errors for.
        """
        ratios = {}
        for comp in self.components:
            errors = np.abs(np.asarray(self.errors[comp], dtype=float) *
                            np.asarray(self.errmap[comp], dtype=float))
            data = np.asarray(self.data[comp], dtype=float)
            lower = comp.lower()
            with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
                # The same order of tests as calculate_error_floor
                if 'log10' in comp:
                    group, ratio = 'Rho', 10 ** errors - 1
                elif 'phase' in lower or 'phs' in lower:
                    group, ratio = 'Phase', errors / 100
                elif 'pt' in lower:
                    group, ratio = 'Phase', np.rad2deg(np.arctan(errors)) / 100
                elif comp.startswith('Z'):
                    if 'XX' in comp or 'YY' in comp:
                        group, ratio = 'Diagonal Impedance', errors / np.abs(data)
                    else:
                        z = np.abs(self.data[comp[:-1] + 'R'] + 1j * self.data[comp[:-1] + 'I'])
                        group, ratio = 'Off-Diagonal Impedance', errors / z
                elif comp.startswith('T'):
                    group, ratio = 'Tipper', errors / np.maximum(1, np.abs(data))
                elif 'rho' in lower:
                    group, ratio = 'Rho', errors / np.abs(data)
                else:
                    continue
            used = ((np.asarray(self.used_error[comp]) != self.REMOVE_FLAG) &
                    (np.asarray(self.errors[comp]) != self.REMOVE_FLAG) &
                    (errors > 0) & np.isfinite(ratio))
            if np.any(used):
                ratios[group] = min(ratios.get(group, np.inf), float(np.min(ratio[used])))
        return ratios

    def reset_errors(self, error_floor=None, components=None):
        """Set ``errors``, ``used_error`` and ``errmap`` back to the error floor.

        Parameters
        ----------
        error_floor : dict or float, optional
            Passed through to :meth:`calculate_error_floor`.
        components : list of str or str, optional
            Components to reset; all by default.
        """
        if not components:
            components = self.components
        if not isinstance(components, list):
            components = [components]
        new_errors = self.calculate_error_floor(error_floor=error_floor,
                                                components=components)
        for component in components:
            self.errors[component] = deepcopy(new_errors[component])
            self.used_error[component] = deepcopy(new_errors[component])
            self.errmap[component] = np.ones(new_errors[component].shape)

    @utils.enforce_input(noise_level=float, components=list)
    def add_noise(self, noise_level=5, components=None):
        """Add Gaussian noise to the data in place.

        Parameters
        ----------
        noise_level : float, optional
            Fractional noise standard deviation; values > 1 are treated as a
            percentage.  Default 5 (i.e. 5%).
        components : list of str, optional
            Components to perturb; all by default.
        """
        if noise_level > 1:
            noise_level /= 100
        if not components:
            components = self.components
        for component in components:
            size = self.data[component].shape
            if 'phase' in component.lower():
                noise = np.random.normal(loc=noise_level * 100,
                                         scale=noise_level * 100, size=size)
            elif 'log10' in component.lower():
                noise = np.random.normal(loc=np.log10(1 + noise_level),
                                         scale=np.log10(1 + noise_level), size=size)
            else:
                noise = []
                for val in self.data[component]:
                    noise.append(np.random.normal(loc=abs(val) * noise_level,
                                                  scale=abs(val) * noise_level, size=1))
                noise = np.array(noise)
            noise *= np.random.choice((1, -1))
            self.data[component] += np.squeeze(noise)
            self.data[component] = utils.truncate(self.data[component])

    def apply_distortion(self, C):
        """Apply an element-wise galvanic distortion matrix to the impedance.

        Each impedance element is scaled by the corresponding entry of ``C``
        (``Z_D[i, j] = Z[i, j] * C[i, j]``), in place, for every period.

        Parameters
        ----------
        C : array_like
            Distortion matrix, ``(2, 2)`` or 4-element (reshaped to ``(2, 2)``).
        """
        try:
            if C.shape != (2, 2):
                C = np.reshape(C, [2, 2])
        except ValueError:
            print('C must be 4x1 or 2x2')
            return
        for ii in range(self.NP):
            zxx = self.data['ZXXR'][ii]-1j*self.data['ZXXI'][ii]
            zxy = self.data['ZXYR'][ii]-1j*self.data['ZXYI'][ii]
            zyx = self.data['ZYXR'][ii]-1j*self.data['ZYXI'][ii]
            zyy = self.data['ZYYR'][ii]-1j*self.data['ZYYI'][ii]
            Z = np.array([[zxx, zxy], [zyx, zyy]])
            # Z_D = np.matmul(C, Z)
            Z_D = np.zeros((2,2), dtype=np.complex64)
            Z_D[0,0] = zxx * C[0,0]
            Z_D[0,1] = zxy * C[0,1]
            Z_D[1,0] = zyx * C[1,0]
            Z_D[1,1] = zyy * C[1,1]

            self.data['ZXXR'][ii] = np.real(Z_D[0, 0])
            self.data['ZXYR'][ii] = np.real(Z_D[0, 1])
            self.data['ZYXR'][ii] = np.real(Z_D[1, 0])
            self.data['ZYYR'][ii] = np.real(Z_D[1, 1])

            self.data['ZXXI'][ii] = -1*np.imag(Z_D[0, 0])
            self.data['ZXYI'][ii] = -1*np.imag(Z_D[0, 1])
            self.data['ZYXI'][ii] = -1*np.imag(Z_D[1, 0])
            self.data['ZYYI'][ii] = -1*np.imag(Z_D[1, 1])


    def apply_error_floor(self, error_floors=None, errfloorZ=None, errfloorT=None):
        """Raise ``used_error`` to the error floor, per component, in place.

        ``used_error`` becomes ``max(calculate_error_floor(), errors * errmap)``
        while preserving :data:`~gateway_mt.IO.REMOVE_FLAG` entries.

        Parameters
        ----------
        error_floors : dict or float, optional
            Floors to use; also stored on :attr:`error_floors`.
        errfloorZ, errfloorT : float, optional
            Deprecated single-value floors for off-diagonal impedance / tipper.
        """
        if errfloorZ:
            print('Usage of errfloorZ is depreciated and will be removed in the future.\n')
            print('Please either set the error_floor attribute, or pass a dictionary argument ' +
                  ' as error_floor')
            self.error_floors['Off-Diagonal Impedance'] = errfloorZ
        if errfloorT:
            print('Usage of errfloorT is depreciated and will be removed in the future.\n')
            print('Please either set the error_floor attribute, or pass a dictionary argumuent ' +
                  ' as error_floor')
            self.error_floors['Tipper'] = errfloorT
        if error_floors:
            try:
                for key in error_floors.keys():
                    self.error_floors[key] = error_floors[key]
            except TypeError:
                for key in self.error_floors.keys():
                    self.error_floors[key] = error_floors
        floor_errors = self.calculate_error_floor(self.error_floors)
        for component in self.components:
            idx = self.used_error[component] == self.REMOVE_FLAG
            new_errors = np.maximum.reduce([floor_errors[component],
                                            self.errors[component] * self.errmap[component]])
            self.used_error[component] = deepcopy(new_errors)
            self.used_error[component][idx] = self.REMOVE_FLAG

    def rotate_data(self, azi=0):
        """Rotate the impedance and tipper data (and errors) to azimuth ``azi``.

        Rotation is by ``azi - self.azimuth`` degrees; ``self.azimuth`` is
        updated and the phase tensors are recomputed.  Impedance rotation uses
        the double-angle form; tipper rotation is a plane rotation of the
        ``(TZX, TZY)`` vector.

        Parameters
        ----------
        azi : float, optional
            Target azimuth in degrees (negative values are wrapped to
            ``[0, 360)``).  Default 0.
        """
        def rotz(zxx, zxy, zyx, zyy, theta):
            theta = -2 * np.deg2rad(theta)  # Make use of double angle identities
            return ((zxx + zyy) + (zxx - zyy) * np.cos(theta) + (zxy + zyx) * np.sin(theta)) / 2
        if azi < 0:
            azi += 360
        theta = azi - self.azimuth
        if theta < 0:
            theta += 360
        if theta == 0:
            if DEBUG:
                print('{}: No rotation required.'.format(self.name))
            return
        else:
            if DEBUG:
                    print('Rotating site {} by {} degrees'.format(self.name, theta))
        # theta = -theta
        if set(['ZXXR', 'ZXXI', 'ZXYR', 'ZXYI',
                'ZYXR', 'ZYXI', 'ZYYR', 'ZYYI']).issubset(set(self.components)):
            # print('Azi: {}, Theta:{}, Self.Azi: {}'.format(azi, theta, self.azimuth))
            zxxR = {'data': [], 'errors': []}
            zxyR = {'data': [], 'errors': []}
            zyxR = {'data': [], 'errors': []}
            zyyR = {'data': [], 'errors': []}
            for dtype in ['data', 'errors']:
                zxx = getattr(self, dtype)['ZXXR'] + 1j * getattr(self, dtype)['ZXXI']
                zxy = getattr(self, dtype)['ZXYR'] + 1j * getattr(self, dtype)['ZXYI']
                zyx = getattr(self, dtype)['ZYXR'] + 1j * getattr(self, dtype)['ZYXI']
                zyy = getattr(self, dtype)['ZYYR'] + 1j * getattr(self, dtype)['ZYYI']
                zxxR[dtype] = rotz(zxx, zxy, zyx, zyy, theta)
                zxyR[dtype] = rotz(zxy, -zxx, zyy, -zyx, theta)
                zyxR[dtype] = rotz(zyx, zyy, -zxx, -zxy, theta)
                zyyR[dtype] = rotz(zyy, -zyx, -zxy, zxx, theta)
            self.data['ZXXR'], self.data['ZXXI'] = [np.real(zxxR['data']), np.imag(zxxR['data'])]
            self.data['ZXYR'], self.data['ZXYI'] = [np.real(zxyR['data']), np.imag(zxyR['data'])]
            self.data['ZYXR'], self.data['ZYXI'] = [np.real(zyxR['data']), np.imag(zyxR['data'])]
            self.data['ZYYR'], self.data['ZYYI'] = [np.real(zyyR['data']), np.imag(zyyR['data'])]
            self.errors['ZXXR'], self.errors['ZXXI'] = [np.real(zxxR['errors']),
                                                        np.imag(zxxR['errors'])]
            self.errors['ZXYR'], self.errors['ZXYI'] = [np.real(zxyR['errors']),
                                                        np.imag(zxyR['errors'])]
            self.errors['ZYXR'], self.errors['ZYXI'] = [np.real(zyxR['errors']),
                                                        np.imag(zyxR['errors'])]
            self.errors['ZYYR'], self.errors['ZYYI'] = [np.real(zyyR['errors']),
                                                        np.imag(zyyR['errors'])]
            self.azimuth = azi
            self.calculate_phase_tensors()
        if 'TZXR' in self.components:
            theta_rad = np.deg2rad(theta)  # This is what was missing... Obviously it was something dumb.
            self.data['TZXR'], self.data['TZYR'] = (self.data['TZXR'] * np.cos(theta_rad) -
                                                    self.data['TZYR'] * np.sin(theta_rad),
                                                    self.data['TZXR'] * np.sin(theta_rad) +
                                                    self.data['TZYR'] * np.cos(theta_rad))
            self.data['TZXI'], self.data['TZYI'] = (self.data['TZXI'] * np.cos(theta_rad) -
                                                    self.data['TZYI'] * np.sin(theta_rad),
                                                    self.data['TZXI'] * np.sin(theta_rad) +
                                                    self.data['TZYI'] * np.cos(theta_rad))

            self.errors['TZXR'], self.errors['TZYR'] = (self.errors['TZXR'] * np.cos(theta_rad) -
                                                        self.errors['TZYR'] * np.sin(theta_rad),
                                                        self.errors['TZXR'] * np.sin(theta_rad) +
                                                        self.errors['TZYR'] * np.cos(theta_rad))
            self.errors['TZXI'], self.errors['TZYI'] = (self.errors['TZXI'] * np.cos(theta_rad) -
                                                        self.errors['TZYI'] * np.sin(theta_rad),
                                                        self.errors['TZXI'] * np.sin(theta_rad) +
                                                        self.errors['TZYI'] * np.cos(theta_rad))
            self.azimuth = azi
        else:
            print('Cannot rotate Tipper data. Required components not available.')

    def add_periods(self, site):
        """Merge periods from ``site`` that are missing in this one.

        Data/error/errmap/flag values (and phase tensors) from ``site`` are
        inserted in period order; :meth:`apply_error_floor` is re-run
        afterwards.  To pull only specific periods, build ``site`` with
        :meth:`RawData.get_data` first.

        Parameters
        ----------
        site : Site
            Donor site providing the extra periods.
        """
        shift = 0
        data = site.data
        new_periods = site.periods
        errors = site.errors
        used_errors = site.used_error
        errmap = site.errmap
        flags = site.flags
        if errors is None:
            errors = 0.05
        if errmap is None:
            errmap = 1
        new_periods = utils.to_list(new_periods)
        current_periods = list(self.periods)
        # if len(errors) <= 1:
        #     errors = Data.generate_errors(data, errors)
        # if len(errmap) <= 1:
        #     errmap = Data.generate_errmap(data, errmap)
        new_data = {comp: utils.np2list(self.data[comp]) for comp in self.components}
        new_errors = {comp: utils.np2list(self.errors[comp]) for comp in self.components}
        new_used_errors = {comp: utils.np2list(self.used_error[comp]) for comp in self.components}
        new_errmap = {comp: utils.np2list(self.errmap[comp]) for comp in self.components}
        new_flags = {comp: utils.np2list(self.flags[comp]) for comp in self.components}
        for comp in self.components:
            for ii, period in enumerate(new_periods):
                ind = [jj for jj, val in enumerate(current_periods) if val > period]
                try:
                    ind = ind[0]
                except IndexError:
                    ind = len(current_periods)
                new_data[comp].insert(ind - shift, data[comp][ii])
                new_errors[comp].insert(ind - shift, errors[comp][ii])
                new_used_errors[comp].insert(ind - shift, used_errors[comp][ii])
                new_errmap[comp].insert(ind - shift, errmap[comp][ii])
                new_flags[comp].insert(ind - shift, flags[comp][ii])
                if period not in current_periods:
                    self.phase_tensors.insert(ind, site.phase_tensors[ii])
                    self.CART.insert(ind, site.CART[ii])
                    current_periods.insert(ind, period)
                    shift = 1
        self.data = {comp: utils.list2np(new_data[comp]) for comp in self.components}
        self.errors = {comp: utils.list2np(new_errors[comp]) for comp in self.components}
        self.used_error = {comp: utils.list2np(new_used_errors[comp]) for comp in self.components}
        self.errmap = {comp: utils.list2np(new_errmap[comp]) for comp in self.components}
        self.flags = {comp: utils.list2np(new_flags[comp]) for comp in self.components}
        self.periods = utils.list2np(utils.truncate(current_periods))
        self.apply_error_floor()

    @utils.enforce_input(periods=list)
    def remove_periods(self, periods):
        """Delete the given periods and their data/error/phase-tensor entries.

        Parameters
        ----------
        periods : list of float
            Period values to remove (must match ``self.periods`` exactly).
        """
        for period in periods:
            # if any(np.isclose(period, self.periods)):
            # ind = [ii for ii, val in enumerate(self.periods) if val >= period][0]
            ind = np.where(self.periods == period)[0]
            # if ind is None
            # self.periods.delete(ind)
            self.periods = np.delete(self.periods, ind)
            if self.phase_tensors:
                for ii in sorted(ind, reverse=True):
                    del self.phase_tensors[ii]
            for comp in self.data.keys():
                self.data[comp] = np.delete(self.data[comp], ind)
                self.errors[comp] = np.delete(self.errors[comp], ind)
                self.errmap[comp] = np.delete(self.errmap[comp], ind)
                self.used_error[comp] = np.delete(self.used_error[comp], ind)
                self.flags[comp] = np.delete(self.flags[comp], ind)

    def add_component(self, data, errors=0.05, errmap=1):
        """Add one or more components to the site.

        Parameters
        ----------
        data : dict
            ``{component: ndarray}`` aligned to ``self.periods``.
        errors : dict or float, optional
            Error dict, or a fraction of ``data`` to use as the error.
            Default 0.05.
        errmap : dict or int, optional
            Error-map dict, or a constant fill value.  Default 1.
        """
        if not isinstance(errors, dict):
            errors = Site.generate_errors(data, errors)
        if not isinstance(errmap, dict):
            errmap = self.generate_errmap(errmap)

        for comp in data.keys():
            idx = np.where(errmap[comp] == self.NO_PERIOD_FLAG)
            self.data.update({comp: data[comp]})
            self.errors.update({comp: errors[comp]})
            self.used_error.update({comp: errors[comp]})
            self.errmap.update({comp: errmap[comp]})
            self.components.append(comp)

    @staticmethod
    def generate_errors(data, mult=0.05):
        """Return an error dict equal to ``mult`` times each data array.

        Parameters
        ----------
        data : dict
            ``{component: ndarray}``.
        mult : float, optional
            Fraction of the data to use as the error.  Default 0.05.

        Returns
        -------
        dict
        """
        return {comp: val * mult for comp, val in data.items()}

    def generate_errmap(self, mult=1):
        """Return an error-map dict shaped like ``self.data``.

        Parameters
        ----------
        mult : int or dict, optional
            A single value fills every component's map; a ``{component: value}``
            dict sets them individually.  Default 1.

        Returns
        -------
        dict
            ``{component: ndarray}``.
        """
        if not isinstance(mult, dict):
            return {comp: mult * np.ones(np.shape(val)) for comp, val in self.data.items()}
        else:
            return {comp: mult[comp] * np.ones(np.shape(val)) for comp, val in self.data.items()}

    @utils.enforce_input(periods=list, comps=list, mult=int, multiplicative=bool)
    def change_errmap(self, periods, comps, mult, multiplicative=False):
        """Change the error map (and ``used_error``) at specific periods.

        Parameters
        ----------
        periods : list of float
            Periods to change (nearest match used).
        comps : list of str
            Components to change.
        mult : int
            ``> 0``: set (or, with ``multiplicative``, scale) the error map to
            ``mult`` and recompute ``used_error``.  ``< 0``: reset the map to 1
            and divide the current error by ``|mult|``.
        multiplicative : bool, optional
            Treat a positive ``mult`` as a factor rather than an absolute value.
        """
        for comp in comps:
            for period in periods:
                ind = np.argmin(abs(self.periods - period))
                if mult > 0:
                    if multiplicative:
                        self.errmap[comp][ind] = mult * self.errmap[comp][ind]
                    else:
                        self.errmap[comp][ind] = mult
                        # print(mult)
                    self.used_error[comp][ind] = self.errors[comp][ind] * self.errmap[comp][ind]
                elif mult < 0:
                    self.errmap[comp][ind] = 1
                    self.errors[comp][ind] = self.used_error[comp][ind] / abs(mult)
                    self.used_error[comp][ind] /= abs(mult)
                # print(self.errors[comp][ind])
        # self.apply_error_floor()

    @utils.enforce_input(components=list)
    def remove_components(self, components):
        """Delete the given components from the site.

        Parameters
        ----------
        components : list of str
            Component names to remove.
        """
        for comp in components:
            try:
                del self.data[comp]
                del self.errors[comp]
                del self.errmap[comp]
                del self.flags[comp]
                self.components.remove(comp)
            except (KeyError, ValueError):
                print('Component {} doesn\'t exist'.format(comp))

    def loosely_equal(self, site):
        """Return ``True`` if two sites share the same components and periods.

        Parameters
        ----------
        site : Site

        Returns
        -------
        bool
        """
        if set(self.components) == set(site.components) and \
                all(self.periods == site.periods):
            return True
        else:
            return False

    def strictly_equal(self, site):
        """Compare two sites field by field.

        Parameters
        ----------
        site : Site

        Returns
        -------
        dict
            ``{'loosely', 'data', 'errors', 'errmap', 'locations', 'names'}``
            each mapping to a bool that is ``True`` when that aspect matches.
        """
        retval = {'loosely': True, 'data': True,
                  'errors': True, 'errmap': True,
                  'locations': True, 'names': True}
        retval['loosely'] = self.loosely_equal(site)
        for comp in self.components:
            if not np.all(np.isclose(self.data[comp], site.data[comp])):
                retval['data'] = False
            if not np.all(np.isclose(self.errors[comp], site.errors[comp])):
                retval['errors'] = False
            if not np.all(self.errmap[comp] == site.errmap[comp]):
                retval['errmap'] = False
            if not (self.locations['X'] == site.locations['X'] and
                    self.locations['Y'] == site.locations['Y']):
                retval['locations'] = False
            if self.name != site.name:
                retval['names'] = False
        return retval

    @utils.enforce_input(periods=list, components=list, lTol=float, hTol=float, tol=float)
    def get_data(self, periods=None, components=None, lTol=None, hTol=None, tol=None):
        """Return a new :class:`Site` sampled at the requested periods/components.

        For each requested period the nearest available period is used.  If it
        is farther away than ``tol``, the point is flagged with ``NO_PERIOD_FLAG``;
        impedances more than 1% off are scaled by ``sqrt(p_have / p_want)``.
        Missing components are filled with ``NO_COMP_FLAG`` / ``REMOVE_FLAG``.

        Parameters
        ----------
        periods : list of float, optional
            Target periods; ``self.periods`` by default.
        components : list of str, optional
            Target components; ``self.components`` by default.
        lTol, hTol : float, optional
            Old separate short / long period tolerances; use ``tol``.
        tol : float, optional
            Fractional period-match tolerance. Default 0.1.

        Returns
        -------
        Site
        """
        if periods is None:
            periods = self.periods
        if components is None:
            components = self.components
        if not set(components).issubset(set(Site.ACCEPTED_COMPONENTS)):
            invalid_component = set(Site.ACCEPTED_COMPONENTS) - set(components)
            print('{} is not a valid component. Ignoring...'.format(invalid_component))
            components = [comp for comp in components if comp not in invalid_component]
        tol = resolve_tolerance(tol, lTol, hTol)
        name = self.name
        # A copy: shared with this site, the locations would be rescaled once per owner
        # when the units change (and overwritten by Data.set_locs)
        locations = dict(self.locations)
        data = {comp: [] for comp in components}
        errors = {comp: [] for comp in components}
        errmap = {comp: [] for comp in components}
        flags = {comp: [] for comp in components}
        azimuth = self.azimuth
        periods = sorted(periods)
        for comp in components:
            d = []
            e = []
            em = []
            f = []
            for p in periods:
                ind = np.argmin(abs(self.periods - p))
                percdiff = utils.percdiff(self.periods[ind], p)
                if percdiff > tol:
                    mult = self.NO_PERIOD_FLAG  # Flag for missing period
                else:
                    mult = 1
                try:
                    if percdiff > 0.01 and comp.startswith('Z'):
                        interp_data = (self.data[comp][ind] * np.sqrt(self.periods[ind] / p))
                    else:
                        interp_data = self.data[comp][ind]
                    # d.append(self.data[comp][ind])
                    d.append(interp_data)
                    e.append(self.errors[comp][ind])
                    em.append(self.errmap[comp][ind] * mult)
                    f.append(mult)
                except KeyError:
                    d.append(float(self.NO_COMP_FLAG))
                    e.append(float(self.REMOVE_FLAG))
                    em.append(float(self.NO_COMP_FLAG))
                    f.append(float(self.NO_COMP_FLAG))
            # Check for dummy TF data
            if comp[0] == 'T':
                if all(abs(x) < 0.001 for x in d):
                    em = [self.NO_COMP_FLAG for x in em]
            data.update({comp: np.array(d)})
            errors.update({comp: np.array(e)})
            errmap.update({comp: np.array(em)})
            flags.update({comp: np.array(f)})
        periods = np.array(periods)
        site = Site(data=data, errors=errors, errmap=errmap, periods=periods,
                    locations=locations, azimuth=azimuth, name=name, flags=flags)
        site._spatial_units = self._spatial_units  # the units its locations are in
        return site

    def detect_outliers(self, outlier_map=10):
        """Flag points that differ strongly from their period neighbours.

        For each point, compares it to the mean of a small window of
        neighbouring periods; if ``|diff| > 2 * |mean|`` the component's error
        map is multiplied by ``outlier_map`` and the flag set to
        ``OUTLIER_FLAG``.

        Parameters
        ----------
        outlier_map : int, optional
            Error-map multiplier applied to detected outliers.  Default 10.
        """
        nper = len(self.periods)
        for comp in self.components:
            for idx, per in enumerate(self.periods):
                datum = self.data[comp][idx]
                expected = 0
                jj = 1
                for jj in range(max(1, idx - 2), min(nper, idx + 2)):
                    expected += self.data[comp][jj]
                expected /= jj
                tol = abs(2 * expected)
                diff = datum - expected
                if abs(diff) > tol:
                    self.errmap[comp][idx] *= outlier_map
                    self.flags[comp][idx] = self.OUTLIER_FLAG

    def calculate_phase_tensors(self):
        """(Re)build ``phase_tensors`` and ``CART`` from the impedance data.

        One :class:`PhaseTensor` and one :class:`CART` per period.  Requires
        the full impedance tensor; prints a message and does nothing otherwise
        (use :meth:`define_phase_tensor` for phase-tensor input data).
        """
        self.phase_tensors = []
        self.CART = []
        if set(self.IMPEDANCE_COMPONENTS).issubset(set(self.components)):
            rhoxy, rhoxy_err, rhoxy_log10err = utils.compute_rho(self, calc_comp='xy', errtype='used_error')
            rhoyx, rhoyx_err, rhoyx_log10err = utils.compute_rho(self, calc_comp='yx', errtype='used_error')
            phaxy, phaxy_err = utils.compute_phase(self, calc_comp='xy', errtype='used_error', wrap=True)
            phayx, phayx_err = utils.compute_phase(self, calc_comp='yx', errtype='used_error', wrap=True)

            for ii, period in enumerate(self.periods):
                Z = {impedance: self.data[impedance][ii] for impedance in self.IMPEDANCE_COMPONENTS}
                Z_errors = {impedance: self.used_error[impedance][ii] for impedance in self.IMPEDANCE_COMPONENTS}
                remove_flag = self.used_error['ZXYR'][ii] == self.REMOVE_FLAG

                self.phase_tensors.append(PhaseTensor(period=period, Z=Z, Z_errors=Z_errors,
                                                      rho=[rhoxy[ii], rhoyx[ii],
                                                           rhoxy_err[ii], rhoyx_err[ii]],
                                                      phase=[phaxy[ii], phayx[ii],
                                                             phaxy_err[ii], phayx_err[ii]],
                                                      remove_flag=remove_flag))
                self.CART.append(CART(period=period, Z=Z))
        else:
            print('Phase tensor calculation requires all impedance components.')
            print('If input data is phase tensors, use "define_phase_tensor" method instead.')

    def define_phase_tensor(self):
        """Build ``phase_tensors`` directly from ``PT**`` component data.

        Used when the site's data *is* phase tensors rather than impedances.
        """
        self.phase_tensors = []
        if set(self.PHASE_TENSOR_COMPONENTS).issubset(set(self.components)):
            for ii, period in enumerate(self.periods):
                phi = {component: self.data[component][ii] for component in self.PHASE_TENSOR_COMPONENTS}
                phi_error = {component: self.used_error[component][ii]
                             for component in self.PHASE_TENSOR_COMPONENTS}
                self.phase_tensors.append(PhaseTensor(period=period, phi=phi, phi_error=phi_error))

    def calculate_PT_errors(self, error_realizations):
        """Monte-Carlo the phase-tensor errors for every period at once.

        Draws ``error_realizations`` noisy impedance realizations from the
        stored ``Z_errors``, forms the phase tensor for each, and sets each
        period's ``phi_error`` to the median absolute deviation (floored at
        ``error_floor``).  Vectorised over periods for speed.

        Parameters
        ----------
        error_realizations : int
            Number of Monte-Carlo draws.
        """
        X = np.zeros((4, self.NP))
        Y = np.zeros((4, self.NP))
        ZR_errors = np.zeros((4, self.NP))
        ZI_errors = np.zeros((4, self.NP))
        # Setup some things that don't change each realization
        for idx in range(self.NP):
            X[:, idx] = np.reshape(self.phase_tensors[idx].X, [4,])
            Y[:, idx] = np.reshape(self.phase_tensors[idx].Y, [4,])
            ZR_errors[:, idx] = np.array([self.phase_tensors[idx].Z_errors['ZXXR'], self.phase_tensors[idx].Z_errors['ZXYR'],
                                  self.phase_tensors[idx].Z_errors['ZYXR'], self.phase_tensors[idx].Z_errors['ZYYR']])
            ZI_errors[:, idx] = np.array([self.phase_tensors[idx].Z_errors['ZXXI'], self.phase_tensors[idx].Z_errors['ZXYI'],
                                  self.phase_tensors[idx].Z_errors['ZYXI'], self.phase_tensors[idx].Z_errors['ZYYI']])

        # Set up some things that do change each realization
        pt_r = np.zeros((4, self.NP, error_realizations))
        noise_x = np.reshape(np.random.randn(4*self.NP*error_realizations), [4, self.NP, error_realizations])
        noise_y = np.reshape(np.random.randn(4*self.NP*error_realizations), [4, self.NP, error_realizations])
        Xr = X[:,:, np.newaxis] + ZR_errors[:,:, np.newaxis] * noise_x
        Yr = Y[:,:, np.newaxis] + ZI_errors[:,:, np.newaxis] * noise_y

        # ptr = np.zeros((4, self.NP, error_realizations))
        pt_r[0, :, :] = Xr[3,:,:] * Yr[0,:,:] - Xr[1,:,:] * Yr[2,:,:]
        pt_r[1, :, :] = Xr[3,:,:] * Yr[1,:,:] - Xr[1,:,:] * Yr[3,:,:]
        pt_r[2, :, :] = -Xr[2,:,:] * Yr[0,:,:] + Xr[0,:,:] * Yr[2,:,:]
        pt_r[3, :, :] = -Xr[2,:,:] * Yr[1,:,:] + Xr[0,:,:] * Yr[3,:,:]
        pt_r /= Xr[0,:,:] * Xr[3,:,:] - Xr[1,:,:] * Xr[2,:,:]

        med = np.median(pt_r, axis=2)
        errors = np.median(np.abs(pt_r - np.ones((4, self.NP, error_realizations))*med[:,:,np.newaxis]), axis=2)
        for idx in range(self.NP):
            if not self.phase_tensors[idx].remove_flag:
                self.phase_tensors[idx].phi_error = np.maximum(np.reshape(errors[:, idx], [2, 2]), self.phase_tensors[idx].error_floor)


class RawData(object):
    """Raw transfer-function data read from EDI / j-format files.

    Built from a list file naming the station files (``listfile``).  Each
    station becomes a :class:`Site` at its own native periods (no common
    period axis, unlike :class:`Data`).  :meth:`get_data` resamples a
    selection of sites/periods/components onto a common axis to build a
    :class:`Data` object.

    Attributes
    ----------
    sites : dict
        ``{site_name: Site}``.
    site_names : list of str
        Station names in list-file order.
    listfile, datpath : str
        The list file and the directory the station files were read from.
    locations : numpy.ndarray
        ``(NS, 2)`` array of site positions, ``[X (north), Y (east)]``.
    initialized : bool
        ``True`` once a list file has been read.
    master_periods, narrow_periods : dict
        Period -> site-count maps: every period present anywhere
        (``master``) and the subset common to enough sites within tolerance
        (``narrow``); see :meth:`master_period_list` / :meth:`narrow_period_list`.
    tol, remove_tol, count_tol : float
        Period-matching tolerances (fractions): ``tol`` for borrowing a nearby
        period in :meth:`get_data` (default 0.1), ``remove_tol`` beyond which
        :meth:`Dataset.reset_dummy_periods` removes a point (default 0.2), and
        ``count_tol``, the fraction of sites a period must be found at for
        :meth:`narrow_period_list`. ``low_tol`` / ``high_tol`` and
        ``remove_low_tol`` / ``remove_high_tol`` are old names for ``tol`` and
        ``remove_tol``.
    azimuth : float
        Current data rotation in degrees.
    """
    RAW_COMPONENTS = ('ZXX', 'ZXY',
                      'ZYX', 'ZYY',
                      'TZX', 'TZY')
    ACCEPTED_COMPONENTS = ('ZXXR', 'ZXXI',
                           'ZXYR', 'ZXYI',
                           'ZYXR', 'ZYXI',
                           'ZYYR', 'ZYYI',
                           'TZXR', 'TZXI',
                           'TZYR', 'TZYI')

    def __init__(self, listfile='', datpath='', zero_azimuth=True, edi_locs_from='definemeas', progress_bar=None):
        """Read raw station data listed in ``listfile``.

        Parameters
        ----------
        listfile : str, optional
            File naming the station files (one per line).  With no list file an
            empty, uninitialised instance is created.
        datpath : str, optional
            Directory holding the station files; defaults to the list file's
            directory.
        zero_azimuth : bool, optional
            If ``True`` (default), rotate every site's data to 0 degrees on
            load; otherwise keep the azimuth found in the files.
        edi_locs_from : str, optional
            Which EDI block to take site coordinates from.
        progress_bar : optional
            Qt progress-bar widget for the GUIs.
        """
        if not datpath and listfile:
            datpath = os.path.dirname(listfile)
        self.datpath = datpath
        self.listfile = listfile
        if listfile:
            self.__read__(listfile, datpath, edi_locs_from=edi_locs_from, progress_bar=progress_bar)
            self.initialized = True
        else:
            self.sites = {}
            self.datpath = ''
            self.site_names = []
            self.locations = []
            self.initialized = False
        # self.origin = self.center
        self.tol = 0.1
        self.count_tol = 0.5
        self.remove_tol = 0.2
        self.master_periods = self.master_period_list()
        self.narrow_periods = self.narrow_period_list()
        self._spatial_units = 'm'
        self.original_azimuth = self.check_azi()
        if self.original_azimuth and not zero_azimuth:
            # Note this may not be true if the EDI files have been rotated.
            self.azimuth = self.original_azimuth
            print('Rotating locations to match azimuth in EDIs')
            self.locations = utils.rotate_locs(self.locations, self.original_azimuth)
        elif self.original_azimuth is False:
            self.azimuth = 0
            print('EDI rotation is inconsistent. Rotating raw data to 0 degrees')
            for site in self.site_names:
                self.sites[site].rotate_data(azi=0)
        elif self.original_azimuth and zero_azimuth:
            print('Rotating data to 0 degrees')
            for site in self.site_names:
                self.sites[site].rotate_data(azi=0)
            self.azimuth = 0
        else:
            self.azimuth = 0
        # for site_name in self.site_names:
        #     self.sites[site_name].rotate_data(azi=0)

    @property
    def origin(self):
        """``(x, y)`` centre of the site bounding box."""
        min_x, max_x = (min(self.locations[:, 1]), max(self.locations[:, 1]))
        min_y, max_y = (min(self.locations[:, 0]), max(self.locations[:, 0]))
        center = (min_x + (max_x - min_x) / 2,
                  min_y + (max_y - min_y) / 2)
        return center

    def check_azi(self):
        """Return the common site azimuth (0 if no sites), or ``False`` if they disagree."""
        azi = []
        for site in self.sites.values():
            azi.append(site.azimuth)
        if len(set(azi)) > 1:
            print('Inconsistent set of azimuths in raw data files')
            return False
        elif len(set(azi)) == 0:
            return 0
        else:
            return azi[0]

    @property
    def spatial_units(self):
        return self._spatial_units

    @spatial_units.setter
    def spatial_units(self, units):
        try:
            units = units.lower()
            if units in ('m', 'km'):
                if units != self._spatial_units:
                    self._spatial_units = units
                    if units == 'm':
                        self.locations *= 1000
                    else:
                        self.locations /= 1000
                    for site in self.site_names:
                        self.sites[site].spatial_units = units
            else:
                print('Units {} not understood'.format(units))
                return
        except ValueError:
            print('Units {} not understood'.format(units))

    @property
    def NS(self):
        """Number of sites."""
        return len(self.site_names)

    def __read__(self, listfile, datpath='', edi_locs_from='definemeas', progress_bar=None):
        """Read the list file and every station file it names (via :mod:`gateway_mt.IO`).

        Populates ``site_names``, ``sites`` and ``locations``.

        Parameters
        ----------
        listfile : str
            File naming the station files, one per line.
        datpath : str, optional
            Directory holding the station files.
        edi_locs_from : str, optional
            Which EDI block to take site coordinates from.
        progress_bar : optional
            Qt progress-bar widget for the GUIs.
        """
        self.site_names = IO.read_sites(listfile)
        all_data = IO.read_raw_data(self.site_names, datpath, 
                                    edi_locs_from=edi_locs_from, progress_bar=progress_bar)
        self.sites = {}
        cc = 0
        for site_name, site in all_data.items():
            try:
                if progress_bar:
                    if cc == 0:
                        progress_bar.input_init.emit('raw')
                        cc += 1
                    progress_bar.counter.emit()
                #     progress_bar.setLabelText('Initializing sites...')
                #     progress_bar.setValue(cc)
                    cc += 1
                self.sites.update({site_name:
                                   Site(name=site_name,
                                        data=site['data'],
                                        errors=site['errors'],
                                        errmap=site.get('errmap', None),
                                        periods=site['periods'],
                                        locations=site['locations'],
                                        azimuth=site['azimuth'],
                                        flags=None
                                        )})
            except WSFileError as e:
                print(e.message)
                print('Skipping site...')
                print(site_name)
                self.site_names.remove(site_name)
        # Back-check site list to remove those that didn't get read
        self.site_names = [site for site in self.site_names if site in self.sites.keys()]
        dummy_sites = self.check_dummy_data(threshold=0.00001)
        if dummy_sites:
            self.remove_components(sites=dummy_sites,
                                   components=['TZXR', 'TZXI', 'TZYR', 'TZYI'])
         # Check this. It looks like more periods are being removed than should be?
         # Take out the call to 'remove_periods' and manually check what it wants to take out.
        dummy_periods = self.check_dummy_periods()
        if dummy_periods:
            self.remove_periods(site_dict=dummy_periods)
        self.set_remove_flags()
        self.azimuth = 0
        self.locations = self.get_locs()
        self.datpath = datpath
        self.listfile = listfile
        # if progress_bar:
        #     progress_bar.setValue(progress_bar.maximum())


    def set_remove_flags(self):
        """Set :data:`~gateway_mt.IO.REMOVE_FLAG` errors on data points that are -9999 or > 1e5."""
        for site in self.site_names:
            for comp in self.sites[site].components:
                for ii in range(self.sites[site].NP):
                    if (self.sites[site].data[comp][ii] == -9999 or self.sites[site].data[comp][ii] > 1e5):
                        self.sites[site].errors[comp][ii] = self.sites[site].REMOVE_FLAG
                        self.sites[site].used_error[comp][ii] = self.sites[site].REMOVE_FLAG


    def average_rho(self, fwidth=0.85, comp='det'):
        """Smoothed apparent resistivity per site and the geometric mean over sites.

        Parameters
        ----------
        fwidth : float, optional
            :func:`gateway_mt.utils.geotools_filter` width.  Default 0.85.
        comp : str, optional
            Component/invariant for :func:`gateway_mt.utils.compute_rho`.  Default
            ``'det'``.

        Returns
        -------
        mean : float
            Geometric mean over sites of the per-site mean smoothed rho.
        avg : list of float
            Per-site mean smoothed rho.
        all_avg : list of numpy.ndarray
            Per-site smoothed rho curves.
        """
        avg = []
        all_avg = []
        for site in self.sites.values():
            to_smooth = utils.compute_rho(site, calc_comp=comp, errtype='none')[0]
            smoothed_data = utils.geotools_filter(np.log10(site.periods),
                                                  to_smooth,
                                                  fwidth=fwidth, use_log=True)
            avg.append(np.mean(smoothed_data))
            all_avg.append(smoothed_data)
        return 10 ** np.nanmean(np.log10(avg)), avg, all_avg

    def remove_periods(self, site_dict):
        """Remove per-site periods.

        Parameters
        ----------
        site_dict : dict
            ``{site_name: [periods to remove]}``.
        """
        for site, periods in site_dict.items():
            self.sites[site].remove_periods(periods=periods)

    def remove_components(self, sites=None, components=None):
        """Remove ``components`` from each of ``sites``."""
        for site in sites:
            self.sites[site].remove_components(components=components)

    def check_dummy_periods(self, threshold=1e-10):
        """Find periods whose components are all (nearly) equal or huge.

        Such periods are usually infilled placeholders.

        Returns
        -------
        dict
            ``{site_name: [suspect periods]}``.
        """
        sites = {}
        for site in self.sites.values():
            periods = []
            for ii, p in enumerate(site.periods):
                # First check the impedances
                # vals = [site.data[comp][ii] for comp in site.components if comp[0] == 'Z']
                vals = [site.data[comp][ii] for comp in site.components]
                if all(abs(abs(np.array(vals)) - abs(vals[0])) < threshold) or any(np.array(vals) > 1e10):
                    # print(site.name)
                    # Then check the tippers
                    # vals = [site.data[comp][ii] for comp in site.components if comp[0] == 'T']
                    # if all(abs(abs(np.array(vals)) - abs(vals[0])) < threshold):
                    periods.append(p)
            if periods:
                sites.update({site.name: periods})
        return sites

    def check_dummy_data(self, threshold=0.00001):
        """Return the names of sites whose ``TZXR`` is everywhere below ``threshold`` (dummy tipper)."""
        sites = []
        for site in self.sites.values():
            if 'TZXR' in site.components:
                if np.all(abs(site.data['TZXR']) < threshold):
                    sites.append(site.name)
        return sites

    def get_locs(self, sites=None, azi=0, mode=None):
        """Return an ``(N, 2)`` array of site positions.

        Parameters
        ----------
        sites : list of str, optional
            Sites (and order); all by default.
        azi : float, optional
            Rotate the positions by this many degrees if non-zero and
            different from ``self.azimuth``.
        mode : {'utm', 'centered', 'latlong', 'lambert'}, optional
            Coordinate system of the returned positions.  ``'utm'`` (default)
            and ``'centered'`` use the stored ``X``/``Y``; ``'latlong'`` uses
            ``Lat``/``Long``; ``'lambert'`` projects lat/long to EPSG:3979.
        """
        if not mode:
            mode = 'utm'
        if mode.lower() == 'utm' or mode.lower() == 'centered':
            X = 'X'
            Y = 'Y'
        elif mode.lower() in ('latlong', 'lambert'):
            X = 'Lat'
            Y = 'Long'
        if not sites:
            sites = self.site_names
        locs = np.array([[self.sites[name].locations[X],
                          self.sites[name].locations[Y]]
                         for name in sites])
        if mode.lower() == 'lambert':
            locs = np.fliplr(np.array(utils.to_lambert(locs[:, 0], locs[:, 1])).T)
            if self.spatial_units == 'km':
                locs = locs / 1000
        if (azi != 0) and (azi != self.azimuth):
            locs = utils.rotate_locs(locs, azi)
        if mode.lower() == 'centered':
            locs = utils.center_locs(locs)[0]
        return locs

    def to_utm(self, zone, letter):
        """Overwrite ``locations`` with UTM easting/northing for the given ``zone``/``letter``."""
        latlons = self.get_locs(mode='latlong')
        for ii in range(self.NS):
            E, N = utils.project((latlons[ii, 1],
                                  latlons[ii, 0]),
                                 zone=zone, letter=letter)[2:]
            self.locations[ii, 1], self.locations[ii, 0] = E, N

    def write_locations(self, out_file, file_format='csv', verbose=0):
        """Write the site locations (:func:`gateway_mt.IO.write_locations`); data is written in metres."""
        units = deepcopy(self.spatial_units)
        self.spatial_units = 'm'
        IO.write_locations(self, out_file=out_file, file_format=file_format, verbose=verbose)
        self.spatial_units = units

    def write_phase_tensors(self, out_file, verbose=False, scale_factor=1/50, period_idx=None):
        """Write phase-tensor ellipse data (:func:`gateway_mt.IO.write_phase_tensors`)."""
        IO.write_phase_tensors(self, out_file=out_file, verbose=verbose,
                                        scale_factor=scale_factor, period_idx=period_idx)

    def write_induction_arrows(self, out_file, verbose=False, scale_factor=1/50, period_idx=None):
        """Write induction-arrow data (:func:`gateway_mt.IO.write_induction_arrows`)."""
        IO.write_induction_arrows(self, out_file=out_file, verbose=verbose,
                                     scale_factor=scale_factor, period_idx=period_idx)

    def master_period_list(self):
        """Every period present in any site, mapped to the fraction of sites that have it.

        Returns
        -------
        dict
            ``{period: fraction_of_sites}`` (both keys and values truncated to
            5 sig. figs.).
        """
        periods = []
        for site in self.sites.values():
            periods.append(list(site.periods))
        periods = [utils.truncate(p) for sublist in periods for p in sublist]
        lp = len(self.sites)
        return {utils.truncate(period):
                utils.truncate(periods.count(period) / lp) for period in set(periods)}

    def narrow_period_list(self, periods=None, count_tol=None, low_tol=None, high_tol=None, tol=None):
        """Periods held (within tolerance) by at least ``count_tol`` of the sites.

        Parameters
        ----------
        periods : list of float, optional
            Candidate periods; the well-populated entries of
            :attr:`master_periods` by default.
        count_tol : float, optional
            Minimum fraction of sites that must have the period.
        low_tol, high_tol : float, optional
            Fractional period-match tolerance below / above 1 s.

        Returns
        -------
        dict
            ``{period: fraction_of_sites}`` for the surviving periods.
        """
        self.set_tols(hTol=high_tol, lTol=low_tol, cTol=count_tol, tol=tol)
        if periods is None:
            periods = [p for p, v in self.master_periods.items() if v >= self.count_tol]
        counter = {period: 0 for period in periods}
        for site in self.sites.values():
            for p in periods:
                mult = self.tol
                if any((site.periods >= p - p * mult) * (site.periods <= p + p * mult)):
                    counter[p] += 1
        return {utils.truncate(p):
                utils.truncate(val / len(self.sites)) for p, val in counter.items()
                if val / len(self.sites) >= self.count_tol}

    @utils.enforce_input(sites=list, periods=list, components=list, lTol=float, hTol=float, tol=float)
    def get_data(self, sites=None, periods=None, components=None,
                 lTol=None, hTol=None, tol=None):
        """Resample a selection of sites onto a common axis, as a ``{name: Site}`` dict.

        This is what a :class:`Data` object is built from.  When ``periods`` is
        auto-chosen and there are more than 16 of them, it is thinned to 12
        log-spaced values.

        Parameters
        ----------
        sites : list of str, optional
            Sites to include; all by default.
        periods : list of float, optional
            Common periods; the :attr:`narrow_periods` keys by default.
        components : list of str, optional
            Default is all real/imaginary parts of :attr:`RAW_COMPONENTS`.
        lTol, hTol : float, optional
            Fractional period-match tolerance below / above 1 s.

        Returns
        -------
        dict
            ``{site_name: Site}`` on the common period axis.
        """
        self.set_tols(hTol=hTol, lTol=lTol, cTol=None, tol=tol)
        auto_periods = False
        if sites is None:
            sites = self.sites
        else:
            sites = {site_name: self.sites[site_name] for site_name in sites}
        if periods is None:
            periods = list(self.narrow_periods.keys())
            auto_periods = True
        if components is None:
            components = []
            for comp in self.RAW_COMPONENTS:
                components.append(''.join([comp, 'R']))
                components.append(''.join([comp, 'I']))
        if len(periods) > 16 and auto_periods:
            minp = np.log10(min(periods))
            maxp = np.log10(max(periods))
            logp = np.logspace(minp, maxp, 12)
            periods = utils.closest_periods(wanted_p=logp, available_p=periods)
        ret_sites = {}
        for site in sites.values():
            # print(site.name)
            ret_sites.update({site.name: site.get_data(periods=periods, components=components,
                                                       tol=self.tol)})
        return ret_sites

    def rotate_sites(self, azi=0):
        """Rotate the locations and every site's data to azimuth ``azi`` (degrees)."""
        if azi != self.azimuth:
            if azi < 0:
                azi = 360 + azi
            theta = azi - self.azimuth
            self.azimuth = azi
            locs = self.locations
            self.locations = utils.rotate_locs(locs, theta)
            for site_name in self.site_names:
                self.sites[site_name].rotate_data(azi)

    # Old names from when short and long periods had separate tolerances
    @property
    def low_tol(self):
        """float: Old name for :attr:`tol`."""
        return self.tol

    @low_tol.setter
    def low_tol(self, value):
        self.tol = value

    high_tol = low_tol

    @property
    def remove_low_tol(self):
        """float: Old name for :attr:`remove_tol`."""
        return self.remove_tol

    @remove_low_tol.setter
    def remove_low_tol(self, value):
        self.remove_tol = value

    remove_high_tol = remove_low_tol

    def set_tols(self, hTol=None, lTol=None, cTol=None, tol=None):
        """Update ``tol`` (from ``tol``, or the old ``hTol`` / ``lTol``) and ``count_tol`` from any non-None argument."""
        if any(t is not None for t in (tol, hTol, lTol)):
            self.tol = resolve_tolerance(tol, lTol, hTol)
        if cTol is not None:
            self.count_tol = cTol

    def remove_sites(self, sites):
        """Remove sites (via :meth:`Data.remove_sites`) and rebuild the period lists."""
        self = Data.remove_sites(self, sites=sites)
        self.master_periods = self.master_period_list()
        self.narrow_periods = self.narrow_period_list()

    def add_site(self, site):
        """Add a :class:`Site` and rebuild ``master_periods`` / ``narrow_periods``."""
        self.sites.update({site.name: site})
        self.site_names.append(site.name)
        self.master_periods = self.master_period_list()
        self.narrow_periods = self.narrow_period_list()

    def check_compromised_data(self, threshold=0.75):
        """See :meth:`Data.check_compromised_data`."""
        return Data.check_compromised_data(self, threshold=threshold)

    def to_vtk(self, outfile, UTM, origin=None, sea_level=0, use_elevation=False):
        """Write the site locations as a VTK point set (:func:`gateway_mt.IO.sites_to_vtk`)."""
        if not origin:
            origin = self.origin
        Data.to_vtk(self, outfile=outfile, origin=origin,
                    UTM=UTM, sea_level=sea_level, use_elevation=use_elevation)

    def write_waldim(self):
        """Write a WALDIM-style ``list.dat`` of site names and lat/long into the CWD."""
        locs = self.get_locs(mode='latlong')
        with open('list.dat', 'w') as f:
            f.write('INFO\n')
            f.write('{}\n'.format(self.NS))
            for ii, s in enumerate(self.site_names):
                f.write('{} {:>7.5f} {:>7.5f}\n'.format(s, locs[ii, 0], locs[ii, 1]))



class PhaseTensor(object):
    """The MT phase tensor for a single period (Caldwell et al., 2004).

    Constructed either from an impedance tensor (pass ``Z`` as a dict of the
    eight ``Z**{R,I}`` components) or from a pre-computed phase tensor (pass
    ``phi``).  :meth:`calculate_phase_parameters` fills in the derived
    quantities: ``phi_1``/``phi_2``/``phi_3``, ``phi_min``/``phi_max``,
    ``alpha``, ``beta`` (skew), ``Lambda``, ``azimuth``, ``det_phi``,
    ``skew_phi`` and ``dimensionality``.

    ``__sub__`` returns a difference phase tensor; the formula is chosen by
    ``self.difference_definition`` (``'booker'``, ``'heise'``, ``'hill'``,
    ``'castro'``, ``'roots_1'``, ``'roots_2'``) and the result also carries
    ``diff_*`` attributes with the per-parameter differences.

    Parameters
    ----------
    period : float
    Z : dict, optional
        ``{'ZXXR': ..., 'ZXXI': ..., ...}``.
    Z_errors : dict, optional
        Same keys as ``Z``; used when ``calculate_errors`` is True.
    rho, phase : sequence, optional
        ``(xy, yx, xy_error, yx_error)`` apparent resistivity / phase, stored
        for reference.
    phi : dict, optional
        Pre-computed phase tensor (alternative to ``Z``).
    phi_error : dict, optional
    remove_flag : bool, optional
        Mark this period's tensor as flagged-for-removal.
    calculate_errors : bool, optional
        Monte-Carlo the phase-tensor errors from ``Z_errors``.
    error_realizations : int, optional
        Number of Monte-Carlo draws.  Default 10000.
    """
    def __init__(self, period, Z=None, Z_errors=None, rho=None, phase=None, phi=None, phi_error=None, remove_flag=False, calculate_errors=False, error_realizations=10000):
        # Are alpha, beta, azimuth considered clockwise from 'y', or counter-clockwise from 'x'
        self._rotation_axis = 'x'
        self.difference_definition = 'Booker' # Allowable values: Booker, Hill, Castro, Roots_1, Roots_2
        self.X, self.Y, self.phi = np.zeros((2, 2)), np.zeros((2, 2)), np.zeros((2, 2))
        self.error_floor = np.tan(np.deg2rad(3))
        self.period = period
        self.Z = Z
        self.Z_errors = Z_errors
        self.remove_flag = remove_flag
        self.error_realizations = error_realizations
        self.det_phi = 0
        self.skew_phi = 0
        self.phi_1 = 0
        self.phi_2 = 0
        self.phi_max = 0
        self.phi_min = 0
        self.alpha = 0
        self.beta = 0
        self.Lambda = 0
        self.azimuth = 0
        self.skew_threshold = 3
        self.lambda_threshold = 0.1
        if not rho:
            rho = (0, 0, 0, 0)
        if not phase:
            phase = (0, 0, 0, 0)
        self.rhoxy = rho[0]
        self.rhoyx = rho[1]
        self.phasexy = phase[0]
        self.phaseyx = phase[1]
        self.rhoxy_error = rho[2]
        self.rhoyx_error = rho[3]
        self.phasexy_error = phase[2]
        self.phaseyx_error = phase[3]
        if Z:
            self.valid_data = True
            self.form_tensors(Z)
            self.set_phase_tensor(self.calculate_phase_tensor())
            if remove_flag:
                self.phi_error = np.array(((IO.REMOVE_FLAG, IO.REMOVE_FLAG),
                                           (IO.REMOVE_FLAG, IO.REMOVE_FLAG)))
            elif calculate_errors:
                self.calculate_errors()
            else:
                self.phi_error = np.array(((self.error_floor, self.error_floor),
                                           (self.error_floor, self.error_floor)))
        elif phi:
            self.valid_data = True
            for k, v in phi.items():
                setattr(self, k, v)
            if phi_error:
                self.phi_error = np.zeros((2, 2))
                for k, v in phi_error.items():
                    setattr(self, k + '_error', v)
            else:
                self.phi_error = np.array(((self.error_floor, self.error_floor),
                                           (self.error_floor, self.error_floor)))
        else:
            self.valid_data = False
        if self.valid_data:
            self.calculate_phase_parameters()

    @property
    def absbeta(self):
        """``|beta|`` (skew magnitude, radians)."""
        return abs(self.beta)

    @property
    def dimensionality(self):
        """1, 2 or 3 from the skew (``beta``) and anisotropy (``Lambda``) thresholds."""
        if np.rad2deg(self.beta) > self.skew_threshold:
            return 3
        else:
            if self.Lambda > self.lambda_threshold:
                return 2
            else:
                return 1

    @property
    def rotation_axis(self):
        """Reference axis for ``alpha``/``beta``: ``'x'`` or ``'y'``.

        Setting it recomputes ``alpha`` and ``beta`` in the new convention.
        """
        return self._rotation_axis

    @rotation_axis.setter
    def rotation_axis(self, value):
        if value in ('x', 'y'):
            self._rotation_axis = value
            self.alpha, self.beta = self.calculate_rotation_parameters()
            # self.azimuth = -self.alpha + self.beta
        else:
            print('Rotation axis must be x or y')


    # PTXX/PTXY/PTYX/PTYY and their *_error variants are named views onto the
    # elements of ``phi`` / ``phi_error``.
    @property
    def PTXX(self):
        return self.phi[0, 0]

    @PTXX.setter
    def PTXX(self, value):
        self.phi[0, 0] = value

    @property
    def PTXY(self):
        return self.phi[0, 1]

    @PTXY.setter
    def PTXY(self, value):
        self.phi[0, 1] = value

    @property
    def PTYX(self):
        return self.phi[1, 0]

    @PTYX.setter
    def PTYX(self, value):
        self.phi[1, 0] = value

    @property
    def PTYY(self):
        return self.phi[1, 1]

    @PTYY.setter
    def PTYY(self, value):
        self.phi[1, 1] = value

    @property
    def PTXX_error(self):
        return self.phi_error[0, 0]

    @property
    def PTXY_error(self):
        return self.phi_error[0, 1]

    @property
    def PTYX_error(self):
        return self.phi_error[1, 0]

    @property
    def PTYY_error(self):
        return self.phi_error[1, 1]

    @PTXX_error.setter
    def PTXX_error(self, value):
        self.phi_error[0, 0] = value

    @PTXY_error.setter
    def PTXY_error(self, value):
        self.phi_error[0, 1] = value

    @PTYX_error.setter
    def PTYX_error(self, value):
        self.phi_error[1, 0] = value

    @PTYY_error.setter
    def PTYY_error(self, value):
        self.phi_error[1, 1] = value

    def form_tensors(self, Z):
        """Populate ``X`` (real) and ``Y`` (imag) 2x2 tensors from a ``Z`` dict.

        The rows/columns are ordered so that ``phi = X**-1 . Y`` gives the
        standard phase tensor; ``Y`` carries the ``exp(-i w t)`` sign.  Sets
        ``valid_data = False`` if a component is missing.
        """
        try:
            self.X = np.array(((Z['ZYYR'], Z['ZYXR']),
                               (Z['ZXYR'], Z['ZXXR'])))
            self.Y = -1 * np.array(((Z['ZYYI'], Z['ZYXI']),
                                    (Z['ZXYI'], Z['ZXXI'])))
        except KeyError:
            self.valid_data = False

    def calculate_errors(self):
        """Monte-Carlo ``phi_error`` for this one period from ``Z_errors``.

        Draws ``error_realizations`` noisy tensors, forms the phase tensor for
        each, and takes 1.4 times the median absolute deviation.  See
        :meth:`Site.calculate_PT_errors` for the vectorised all-periods version.
        """
        pt_r = np.zeros((4, self.error_realizations))
        ZR_errors = np.array([self.Z_errors['ZXXR'], self.Z_errors['ZXYR'],
                              self.Z_errors['ZYXR'], self.Z_errors['ZYYR']])
        ZI_errors = np.array([self.Z_errors['ZXXI'], self.Z_errors['ZXYI'],
                              self.Z_errors['ZYXI'], self.Z_errors['ZYYI']])
        for ii in range(self.error_realizations):
            Xr = self.X + np.reshape((ZR_errors.T * np.random.randn((4))).T, [2, 2])
            Yr = self.Y + np.reshape((ZI_errors.T * np.random.randn((4))).T, [2, 2])
            pt_r[:, ii] = np.reshape(self.calculate_phase_tensor(X=Xr, Y=Yr), [1, 4])
            # pt_r[0, ii] = np.remainder(pt_r[0, ii], np.pi/2)
            # pt_r[1, ii] = np.remainder(pt_r[1, ii], np.pi/2)
            # pt_r[2, ii] = np.remainder(pt_r[2, ii], np.pi/2)
            # pt_r[3, ii] = np.remainder(pt_r[3, ii], np.pi/2)
        med = np.median(pt_r, axis=1)
        errors = np.median(np.abs(pt_r - (np.ones((self.error_realizations, 4))*med).T), axis=1) * 1.4
        self.phi_error = np.array([[errors[0], errors[1]],
                                   [errors[2], errors[3]]])

    def calculate_phase_tensor(self, X=None, Y=None):
        """Return ``phi = X**-1 . Y`` (closed-form 2x2 inverse).

        Parameters
        ----------
        X, Y : numpy.ndarray, optional
            Real and imaginary impedance tensors; ``self.X`` / ``self.Y`` by
            default.  Used with explicit arguments during Monte-Carlo error
            estimation.

        Returns
        -------
        numpy.ndarray or None
            The ``(2, 2)`` phase tensor, or ``None`` (and ``valid_data`` set
            False) on a linear-algebra error.
        """
        try:
            if X is None:
                X = self.X
            if Y is None:
                Y = self.Y
            phi = np.zeros((2, 2))
            phi[0, 0] = X[1, 1] * Y[0, 0] - X[0, 1] * Y[1, 0]
            phi[0, 1] = X[1, 1] * Y[0, 1] - X[0, 1] * Y[1, 1]
            phi[1, 0] = -X[1, 0] * Y[0, 0] + X[0, 0] * Y[1, 0]
            phi[1, 1] = -X[1, 0] * Y[0, 1] + X[0, 0] * Y[1, 1]
            phi /= X[0, 0] * X[1, 1] - X[0, 1] * X[1, 0]
            return phi
        except np.linalg.LinAlgError:
            # Error with data. Use dummy data and set flag
            self.valid_data = False

    def set_phase_tensor(self, phi):
        """Copy a ``(2, 2)`` array into ``self.phi`` element-wise."""
        self.phi[0, 0] = phi[0, 0]
        self.phi[0, 1] = phi[0, 1]
        self.phi[1, 0] = phi[1, 0]
        self.phi[1, 1] = phi[1, 1]

    def calculate_rotation_parameters(self):
        """Return ``(alpha, beta)`` in radians for the current ``rotation_axis``.

        ``'x'`` measures counter-clockwise from east (Caldwell convention);
        ``'y'`` measures clockwise from north (typical MT convention).
        """
        if self.rotation_axis.lower() == 'x':
            alpha = 0.5 * np.arctan2((self.phi[0, 1] + self.phi[1, 0]), (self.phi[0, 0] - self.phi[1, 1]))
            beta = 0.5 * np.arctan2((self.phi[0, 1] - self.phi[1, 0]), (self.phi[0, 0] + self.phi[1, 1]))
        elif self.rotation_axis.lower() == 'y':
        #############
        # This method defines then clockwise from north, in the more typically MT way.
            alpha = 0.5 * np.arctan2((self.phi[1, 0] + self.phi[0, 1]), (self.phi[1, 1] - self.phi[0, 0]))
            beta = -0.5 * np.arctan2((self.phi[0, 1] - self.phi[1, 0]), (self.phi[0, 0] + self.phi[1, 1]))
        return alpha, beta

    def calculate_phase_parameters(self):
        """Derive every scalar phase-tensor parameter from ``self.phi``.

        Sets ``det_phi``, ``skew_phi``, ``phi_1``/``phi_2``/``phi_3``,
        ``phi_min``/``phi_max``, ``phi_split*``, ``alpha``, ``beta``,
        ``Lambda``, ``azimuth`` and ``delta``.  ``phi_min``/``phi_max`` follow
        Moorkamp (2007) (no ``abs`` on the determinant).
        """
        det_phi = self.phi[0, 0] * self.phi[1, 1] - self.phi[0, 1] * self.phi[1, 0]
        skew_phi = (self.phi[0, 1] - self.phi[1, 0])
        phi_1 = (self.phi[0, 0] + self.phi[1, 1]) / 2
        phi_2 = np.sqrt(np.abs(det_phi))
        phi_3 = skew_phi / 2
        # Alternative method for calculating phi_min and phi_max given by Moorkamp (2007)
        # sig_1 = 0.5 * np.sqrt(((self.phi[0,0] - self.phi[1,1])**2 + (self.phi[0,1] + self.phi[1,0])**2))
        # sig_2 = 0.5 * np.sqrt(((self.phi[0,0] + self.phi[1,1])**2 + (self.phi[0,1] - self.phi[1,0])**2))
        # phi_max = sig_2 + sig_1
        # phi_min = sig_2 - sig_1
        # Note there is no abs on det_phi here by recommendation of Moorkamp (2007)
        # (a degenerate tensor, e.g. with no impedance data, gives NaN)
        with np.errstate(invalid='ignore'):
            phi_max = (np.sqrt((phi_1 * phi_1) + (phi_3 * phi_3)) +
                       np.sqrt((phi_1 * phi_1) + (phi_3 * phi_3) - (det_phi)))
            phi_min = (np.sqrt((phi_1 * phi_1) + (phi_3 * phi_3)) -
                       np.sqrt((phi_1 * phi_1) + (phi_3 * phi_3) - (det_phi)))
        # alpha = 0.5 * np.arctan2((self.phi[0, 0] - self.phi[1, 1]), (self.phi[0, 1] - self.phi[1, 0]))
        # Lambda = (phi_max - phi_min) / (phi_max + phi_min)
        Lambda = (np.sqrt((self.phi[0, 0] - self.phi[1, 1]) ** 2 +
                          (self.phi[0, 1] + self.phi[1, 0]) ** 2) /
                  np.sqrt((self.phi[0, 0] + self.phi[1, 1]) ** 2 +
                          (self.phi[0, 1] - self.phi[1, 0]) ** 2))
        # beta = 0.5 * np.arctan(2 * phi_3 / 2 * phi_1)
        # beta = 0.5 * np.arctan2((self.phi[0, 0] + self.phi[1, 1]), (self.phi[0, 1] - self.phi[1, 0]))
        #############
        # This definition (I think) is that suggested in Caldwell et al., where angles are measured
        # counter-clockwise from east (typical cartesian method)
        # azimuth = 0.5 * np.pi - (alpha - beta)
        alpha, beta = self.calculate_rotation_parameters()
        azimuth = (alpha - beta)
        # A bit of arithmetic to make sure that the azimuth is between -90 to 90 degrees
        # azi_min = -np.pi / 2
        # azi_max = np.pi / 2
        # azimuth = (((azimuth - azi_min) % (azi_max - azi_min)) + (azi_max - azi_min)) % (azi_max - azi_min) + azi_min
        self.det_phi = (det_phi)
        self.skew_phi = skew_phi
        self.phi_1 = phi_1
        self.phi_2 = phi_2
        self.phi_3 = phi_3
        self.phi_max = phi_max
        self.phi_min = phi_min
        self.phi_split_pt = np.rad2deg(abs(np.arctan(phi_max) - np.arctan(phi_min)))
        self.phi_split_z = self.phasexy - self.phaseyx
        self.phi_split = self.phasexy - self.phaseyx
        self.alpha = alpha
        self.Lambda = Lambda
        self.beta = beta
        self.azimuth = azimuth
        self.delta = np.linalg.norm(self.phi)
        # det = np.sqrt((self.X[1, 0] + 1j * self.Y[1, 0]) *
                      # (self.X[0, 1] + 1j * self.Y[0, 1]) -
                      # (self.X[1, 1] + 1j * self.Y[1, 1]) *
                      # (self.X[0, 0] + 1j * self.Y[0, 0]))

    def __add__(self, y):
        """Element-wise tensor sum; derived parameters recomputed from it."""
        new_phi = PhaseTensor(self.period, None)
        new_phi.phi = self.phi + y.phi
        new_phi.calculate_phase_parameters()
        return new_phi

    def __sub__(self, y):
        """Return a difference phase tensor ``self`` minus ``y``.

        The tensor formula is selected by ``self.difference_definition``
        (``'booker'``, ``'heise'``, ``'hill'``, ``'castro'``, ``'roots_1'``,
        ``'roots_2'``, see the inline notes for each).  The result also
        carries ``diff_*`` attributes holding the per-parameter differences
        (``diff_phi_1``, ``diff_beta``, ``diff_azimuth``, ``delta``, ...),
        computed as ``response - data``.
        """
        new_phi = PhaseTensor(self.period, None)
        if self.difference_definition.lower() == 'booker':
            # Definition proposed by Booker, 2014 - simply one minus the other
            new_phi.phi = self.phi - y.phi
            
        elif self.difference_definition.lower() == 'heise':
            # Definition used in Heise et al., 2008
            inv_phi = np.linalg.inv(y.phi)
            new_phi.phi = np.identity(2) - 0.5 * (np.matmul(inv_phi, self.phi) + np.matmul(self.phi, inv_phi))
            
        elif self.difference_definition.lower() == 'hill':
            # Definition used by Hill (2015, 2020), which is Bookers definition plus a normalization factor
            new_phi.phi = self.phi - (y.phi / np.sqrt(np.linalg.norm(self.phi)))
        elif self.difference_definition.lower() == 'castro':
            # Definition Cesar talked about - the ellipse itself is that of new_phi, but the fill parameters represent the differences
            # Should add a line or some sort of indication as to how the new ellipse is rotated from the old one
            # new_phi.phi = y.phi
            new_phi = deepcopy(y)
        elif self.difference_definition.lower() == 'roots_1':
            # The 2*identity means that identical PTs will plot as circles.
            # This is the Heise method but the reverse plotting philosophy (circles are zero change instead of lots of change)
            # Removing the 2x makes them vanish (i.e., infinitely thin), and then thin ellipses represent minor changes
            # The main problem with this is that the orientation of the difference ellipse doesn't make much sense
            # i.e., in the case an ellipse only gets skinnier (no change in azimuth), the difference ellipse plots 90 degrees to the original
            inv_phi = np.linalg.inv(y.phi)
            new_phi.phi = 2*np.identity(2) - 0.5 * (np.matmul(inv_phi, self.phi) + np.matmul(self.phi, inv_phi))
        elif self.difference_definition.lower() == 'roots_2':
            new_phi.phi = np.identity(2) - (self.phi - y.phi)
        if self.difference_definition.lower() != 'castro':
            new_phi.calculate_phase_parameters()
        # In all cases we should probably define the differences (color plottable values) as the actual differences
        fact = -1 # -1 if  you want response - data, fact = 1 for data - response
                  # Probably makes sense to do resp - data (so that a +ve value represents a +ve change)
        new_phi.diff_phi_1 = fact * np.tan(np.arctan(self.phi_1) - np.arctan(y.phi_1))
        new_phi.diff_phi_2 = fact * np.tan(np.arctan(self.phi_2) - np.arctan(y.phi_2))
        new_phi.diff_phi_3 = fact * np.tan(np.arctan(self.phi_3) - np.arctan(y.phi_3))
        new_phi.diff_phi_max = fact * np.tan(np.arctan(self.phi_max) - np.arctan(y.phi_max))
        new_phi.diff_phi_min = fact * np.tan(np.arctan(self.phi_min) - np.arctan(y.phi_min))
        new_phi.diff_phi_split_pt = fact * (self.phi_split_pt - y.phi_split_pt)
        new_phi.diff_phi_split_z = fact * (self.phi_split_z - y.phi_split_z)
        new_phi.diff_phi_split = fact * (self.phi_split - y.phi_split)
        new_phi.diff_alpha = fact * (self.alpha - y.alpha)
        new_phi.diff_Lambda = fact * (self.Lambda - y.Lambda)
        new_phi.diff_beta = fact * (self.beta - y.beta)
        new_phi.diff_azimuth = fact * (self.azimuth - y.azimuth)
        new_phi.diff_delta = (100 * (np.linalg.norm(self.phi - y.phi) / np.linalg.norm(self.phi)))
        new_phi.delta = (100 * (np.linalg.norm(self.phi - y.phi) / np.linalg.norm(self.phi)))
        new_phi.diff_det_phi = fact * np.tan(np.arctan(self.det_phi) - np.arctan(y.det_phi))
        new_phi.diff_skew_phi = fact * (self.skew_phi - y.skew_phi)
        new_phi.diff_dimensionality = fact * (self.dimensionality - y.dimensionality)
        return new_phi

class CART(PhaseTensor):
    """Complex apparent-resistivity tensor ("CART"), a phase-tensor variant.

    Subclass of :class:`PhaseTensor` that builds its tensor from a complex
    apparent-resistivity formulation (:meth:`calculate_CART`, via the response
    tensors ``Ua``/``Va`` derived from the real and imaginary parts of Z)
    rather than directly from ``phi = X**-1 . Y``.  Overrides the rotation and
    phase-parameter calculations and the ``__add__``/``__sub__`` operators
    accordingly.
    """
    def __init__(self, period, Z=None, rho=None, phase=None, phi=None, phi_error=None):
        # Are alpha, beta, azimuth considered clockwise from 'y', or counter-clockwise from 'x'
        self._rotation_axis = 'x'
        self.X, self.Y, self.phi = np.zeros((2, 2)), np.zeros((2, 2)), np.zeros((2, 2))
        self.error_floor = np.tan(np.deg2rad(3))
        self.period = period
        self.Z = Z
        self.det_phi = 0
        self.skew_phi = 0
        self.phi_1 = 0
        self.phi_2 = 0
        self.phi_max = 0
        self.phi_min = 0
        self.alpha = 0
        self.beta = 0
        self.Lambda = 0
        self.azimuth = 0
        if not rho:
            rho = (0, 0, 0, 0)
        if not phase:
            phase = (0, 0, 0, 0)
        self.rhoxy = rho[0]
        self.rhoyx = rho[1]
        self.phasexy = phase[0]
        self.phaseyx = phase[1]
        self.rhoxy_error = rho[2]
        self.rhoyx_error = rho[3]
        self.phasexy_error = phase[2]
        self.phaseyx_error = phase[3]
        if Z:
            self.valid_data = True
            self.form_tensors(Z)
            self.calculate_CART()
            self.phi_error = np.array(((self.error_floor, self.error_floor),
                                       (self.error_floor, self.error_floor)))
        elif phi:
            self.valid_data = True
            for k, v in phi.items():
                setattr(self, k, v)
            if phi_error:
                self.phi_error = np.zeros((2, 2))
                for k, v in phi_error.items():
                    setattr(self, k + '_error', v)
            else:
                self.phi_error = np.array(((self.error_floor, self.error_floor),
                                           (self.error_floor, self.error_floor)))
        else:
            self.valid_data = False
        if self.valid_data:
            self.calculate_phase_parameters()

    @property
    def rotation_axis(self):
        return self._rotation_axis

    @rotation_axis.setter
    def rotation_axis(self, value):
        if value in ('x', 'y'):
            self._rotation_axis = value
            for tensor in ('phi', 'Ua', 'Va'):
                alpha, beta = self.calculate_rotation_parameters(tensor=getattr(self, tensor))
                if tensor == 'phi':
                    self.alpha, self.beta = alpha, beta
                else:
                    setattr(self, '_'.join([tensor, 'alpha']), alpha)
                    setattr(self, '_'.join([tensor, 'beta']), beta)
        else:
            print('Rotation axis must be x or y')

    def calculate_rotation_parameters(self, tensor):
        """Return ``(alpha, beta)`` for an arbitrary 2x2 ``tensor``.

        Unlike :meth:`PhaseTensor.calculate_rotation_parameters` this takes the
        tensor explicitly (CART rotates ``phi``, ``Ua`` and ``Va`` together)
        and derives the angle from the eigen-decomposition of the
        skew-removed tensor.
        """
        if self.rotation_axis.lower() == 'x':
            x, y = 0, 1
            # alpha = 0.5 * np.arctan2((tensor[0, 1] + tensor[1, 0]), (tensor[0, 0] - tensor[1, 1]))
            # beta = 0.5 * np.arctan2((tensor[0, 1] - tensor[1, 0]), (tensor[0, 0] + tensor[1, 1]))
        elif self.rotation_axis.lower() == 'y':
            x, y = 1, 0
        #############
        # This method defines then clockwise from north, in the more typically MT way.
            # alpha = 0.5 * np.arctan2((tensor[1, 0] + tensor[0, 1]), (tensor[1, 1] - tensor[0, 0]))
            # beta = -0.5 * np.arctan2((tensor[0, 1] - tensor[1, 0]), (tensor[0, 0] + tensor[1, 1]))
        skew = tensor[x, y] - tensor[y, x]
        trace = tensor[x, x] + tensor[y, y]
        psi_new = np.arctan2(skew, trace)
        # if psi_new < -np.pi / 2:
        #     psi_new = psi_new + np.pi
        # elif psi_new > np.pi / 2:
        #     psi_new = psi_new - np.pi
        Rpsi_new = np.array(((np.cos(psi_new), np.sin(psi_new)), (-np.sin(psi_new), np.cos(psi_new))))
        PT_phi_new = np.matmul(tensor, Rpsi_new.T)
        theta = 0.5 * np.arctan2(tensor[x, y] + tensor[y, x], tensor[x, x] - tensor[y, y]) - (0.5 * psi_new)
        if not np.any(np.isnan(PT_phi_new)):
            v, d = np.linalg.eig(PT_phi_new)
            eigs = d[1, 1], d[0, 0]
        else:
            eigs = [np.nan, np.nan]
        maxind = np.argmax(np.abs(eigs))
        minind = np.argmin(np.abs(eigs))
        tensor_max = eigs[maxind]
        tensor_min = eigs[minind]
        # if tensor_min <= 0 and tensor_max < 0:
        #     theta += (np.pi / 2)
        # elif tensor_min > 0 and tensor_max < 0:            
        #     theta += (np.pi / 2)
        beta = psi_new / 2
        alpha = theta + 0.5 * psi_new
        return alpha, beta

    def calculate_CART(self):
        """Build the response tensors ``Ua``/``Va`` and ``phi`` from ``X``/``Y``.

        Implements the complex apparent-resistivity ("CART") formulation:
        ``Ua``/``Va`` are quadratic combinations of the real (``X``) and
        imaginary (``Y``) impedance parts scaled by ``-1 / (mu * omega)``, and
        ``phi = Ua**-1 . Va``.
        """
        omega = 2 * np.pi / self.period
        MU = 4 * np.pi * 1e-7
        U = deepcopy(self.X)
        V = deepcopy(self.Y)
        # Must be some issue with units. This is not right for my data
        # C = - MU / (omega * scale_factor)
        # This one works?
        C = - 1 / (MU * omega)
        RT = np.zeros((2, 2))
        RT_I = np.zeros((2, 2))
        RT[0, 0] = C * (U[0,0] * V[1,1] + U[1,1] * V[0,0] - 2 * U[0,1] * V[0,1])
        RT[0, 1] = C * (U[0,0] * (V[0,1] - V[1,0]) + V[0,0] * (U[0,1] - U[1,0]))
        RT[1, 0] = C * (U[1,1] * (V[1,0] - V[0,1]) + V[1,1] * (U[1,0] - U[0,1]))
        RT[1, 1] = C * (U[0,0] * V[1,1] + U[1,1] * V[0,0] - 2 * U[1,0] * V[1,0])
        RT_I[0, 0] = -C * (U[0,0] * U[1,1] - V[0,0] * V[1,1] - U[0,1]**2 + V[0,1]**2)
        RT_I[0, 1] = -C * (U[0,0] * (U[0,1] - U[1,0]) + V[0,0] * (V[1,0] - V[0,1]))
        RT_I[1, 0] = -C * (U[1,1] * (U[1,0] - U[0,1]) + V[1,1] * (V[0,1] - V[1,0]))
        RT_I[1, 1] = -C * (U[0,0] * U[1,1] - V[0,0] * V[1,1] - U[1,0]**2 + V[1,0]**2)
        self.Ua = RT
        self.Va = RT_I
        self.phi[0, 0] = RT[1, 1] * RT_I[0, 0] - RT[0, 1] * RT_I[1, 0]
        self.phi[0, 1] = RT[1, 1] * RT_I[0, 1] - RT[0, 1] * RT_I[1, 1]
        self.phi[1, 0] = -RT[1, 0] * RT_I[0, 0] + RT[0, 0] * RT_I[1, 0]
        self.phi[1, 1] = -RT[1, 0] * RT_I[0, 1] + RT[0, 0] * RT_I[1, 1]
        self.phi /= RT[0, 0] * RT[1, 1] - RT[0, 1] * RT[1, 0]

    def calculate_phase_parameters(self):
        """Derive the scalar parameters for each of ``phi``, ``Ua`` and ``Va``.

        Same quantities as :meth:`PhaseTensor.calculate_phase_parameters` but
        computed for all three CART tensors and stored with ``phi_*`` /
        ``Ua_*`` / ``Va_*`` prefixes.
        """
        x, y = 0, 1
        for param in ('phi', 'Ua', 'Va'):
            tensor = getattr(self, param)
            det_phi = tensor[0, 0] * tensor[1, 1] - tensor[0, 1] * tensor[1, 0]
            skew_phi = (tensor[0, 1] - tensor[1, 0])
            phi_1 = (tensor[0, 0] + tensor[1, 1]) / 2
            phi_2 = np.sqrt(np.abs(det_phi))
            phi_3 = skew_phi / 2
            # pi1 = 0.5 * np.sqrt((tensor[0, 0] - tensor[1, 1]) ** 2 +
                  # (tensor[0, 1] + tensor[1, 0]) ** 2)
            # pi2 = 0.5 * np.sqrt((tensor[0, 0] + tensor[1, 1]) ** 2 +
                    # (tensor[0, 1] - tensor[1, 0]) ** 2)
            # phi_max = pi1 + pi2
            # phi_min = pi2 - pi1
            # Note there is no abs on det_phi here by recommendation of Moorkamp (2007)
            # phi_max = (np.sqrt((phi_1 * phi_1) + (phi_3 * phi_3)) +
                       # np.sqrt((phi_1 * phi_1) + (phi_3 * phi_3) - (det_phi)))
            # phi_min = (np.sqrt((phi_1 * phi_1) + (phi_3 * phi_3)) -
                       # np.sqrt((phi_1 * phi_1) + (phi_3 * phi_3) - (det_phi)))
            skew = tensor[x, y] - tensor[y, x]
            trace = tensor[x, x] + tensor[y, y]
            psi_new = np.arctan2(skew, trace)
            if psi_new < -np.pi / 2:
                psi_new = psi_new + np.pi
            elif psi_new > np.pi / 2:
                psi_new = psi_new - np.pi
            Rpsi_new = np.array(((np.cos(psi_new), np.sin(psi_new)), (-np.sin(psi_new), np.cos(psi_new))))
            PT_phi_new = np.matmul(tensor, Rpsi_new.T)
            if not np.any(np.isnan(PT_phi_new)):
                v, d = np.linalg.eig(PT_phi_new)
                eigs = v[1], v[0]
            else:
                eigs = [np.nan, np.nan]
            maxind = np.argmax(np.abs(eigs))
            minind = np.argmin(np.abs(eigs))
            phi_max = eigs[maxind]
            phi_min = eigs[minind]
            with np.errstate(invalid='ignore', divide='ignore'):  # NaN / inf for degenerate tensors
                Lambda = phi_max / phi_min
            # Lambda = (np.sqrt((tensor[0, 0] - tensor[1, 1]) ** 2 +
            #                   (tensor[0, 1] + tensor[1, 0]) ** 2) /
            #           np.sqrt((tensor[0, 0] + tensor[1, 1]) ** 2 +
            #                   (tensor[0, 1] - tensor[1, 0]) ** 2))
            alpha, beta = self.calculate_rotation_parameters(tensor)
            azimuth = (alpha - beta)
            delta = np.linalg.norm(tensor)
            if param == 'phi':
                self.det_phi = (det_phi)
                self.skew_phi = skew_phi
                self.phi_1 = phi_1
                self.phi_2 = phi_2
                self.phi_3 = phi_3
                self.phi_max = phi_max
                self.phi_min = phi_min
                self.phi_split_Z = self.phasexy - self.phaseyx
                self.phi_split_pt = np.rad2deg(abs(np.arctan(phi_max) - np.arctan(phi_min)))
                self.phi_split = np.tan(abs(np.arctan(phi_max) - np.arctan(phi_min)))
                self.alpha = alpha
                self.Lambda = Lambda
                self.beta = beta
                self.azimuth = azimuth
                self.delta = np.linalg.norm(self.phi)
            else:
                setattr(self, '_'.join([param, 'det_phi']), det_phi)
                setattr(self, '_'.join([param, 'skew_phi']), skew_phi)
                setattr(self, '_'.join([param, 'phi_1']), phi_1)
                setattr(self, '_'.join([param, 'phi_2']), phi_2)
                setattr(self, '_'.join([param, 'phi_3']), phi_3)
                setattr(self, '_'.join([param, 'phi_max']), phi_max)
                setattr(self, '_'.join([param, 'phi_split_pt']), np.rad2deg(abs(np.arctan(phi_max) - np.arctan(phi_min))))
                setattr(self, '_'.join([param, 'phi_split_z']), self.phasexy - self.phaseyx)
                setattr(self, '_'.join([param, 'phi_split']), np.tan(abs(np.arctan(phi_max) - np.arctan(phi_min))))
                setattr(self, '_'.join([param, 'phi_min']), phi_min)
                setattr(self, '_'.join([param, 'alpha']), alpha)
                setattr(self, '_'.join([param, 'beta']), beta)
                setattr(self, '_'.join([param, 'azimuth']), azimuth)
                setattr(self, '_'.join([param, 'Lambda']), Lambda)
                setattr(self, '_'.join([param, 'delta']), delta)

    def __add__(self, y):
        """Element-wise sum of the ``phi`` tensors; parameters recomputed."""
        new_phi = CART(self.period, None)
        new_phi.phi = self.phi + y.phi
        new_phi.calculate_phase_parameters()
        return new_phi

    def __sub__(self, y):
        """Return a difference CART for ``self`` vs ``y``.

        ``phi``, ``Ua`` and ``Va`` are each reduced to the normalised absolute
        difference of the two, and ``delta`` / ``Ua_delta`` / ``Va_delta`` hold
        the percentage change in Frobenius norm.
        """
        new_phi = CART(self.period, None)
        inv_phi = np.linalg.inv(self.phi)
        new_phi.phi = np.identity(2) - 0.5 * (np.matmul(inv_phi, y.phi) + np.matmul(y.phi, inv_phi))
        inv_Ua = np.linalg.inv(self.Ua)
        new_phi.Ua = np.identity(2) - 0.5 * (np.matmul(inv_Ua, y.Ua) + np.matmul(y.Ua, inv_Ua))
        inv_Va = np.linalg.inv(self.Va)
        new_phi.Va = np.identity(2) - 0.5 * (np.matmul(inv_Va, y.Va) + np.matmul(y.Va, inv_Va))
        new_phi.calculate_phase_parameters()
        new_phi.phi = np.abs(self.phi - y.phi)
        new_phi.delta = 100 * (np.linalg.norm(new_phi.phi) / np.linalg.norm(self.phi))
        new_phi.phi /= np.linalg.norm(self.phi)
        new_phi.Ua = np.abs(self.Ua - y.Ua)
        new_phi.Ua_delta = 100 * (np.linalg.norm(new_phi.Ua) / np.linalg.norm(self.Ua))
        new_phi.Ua /= np.linalg.norm(self.Ua)
        new_phi.Va = np.abs(self.Va - y.Va)
        new_phi.Va_delta = 100 * (np.linalg.norm(new_phi.Va) / np.linalg.norm(self.Va))
        new_phi.Va /= np.linalg.norm(self.Va)
        return new_phi