#!/usr/bin/env python
"""Interactive GUI for inspecting and editing MT inversion data.

``data_plot`` is the main gateway_mt window for working with an inversion data
set before running an inversion: it loads one or more ``Dataset``\\ s
(inversion data, forward responses, raw EDIs, model), draws the MT
response curves one site per subplot (via
:class:`gateway_mt.gplot.DataPlotManager`), and lets you edit periods, flag
data, adjust the error tree / error floors, rotate azimuth, sort / add /
remove sites, and write the result back out as WSINV3DMT / ModEM /
GoFEM.  A companion window (:class:`MapMain`, wrapping
:class:`gateway_mt.gplot.MapView`) shows the plan-view map: locations,
induction arrows, phase-tensor ellipses / bars, plan pseudosections, RMS
maps and model slices.

Launching
---------
Installed as the ``data_plot`` console script (``main``).  With no flag
a file-picker dialog is shown; otherwise:

``-d``
    Use the default start file named ``pystart`` in the working directory.
``-n <file>``
    Use ``<file>`` as the start file.
``-b``
    Browse for the start file (falls back to the file-picker dialog).
``-l``
    List the datasets in the chosen start file and prompt which to load.
``-c d1:d2:...``
    Load only the named datasets from the start file.
``-h``
    Print the flag help and exit.

Start-file (``pystart``) format
-------------------------------
A plain-text file; parsed by
:meth:`gateway_mt.GUI_common.classes.FileInputParser.read_pystart`.  Each
dataset begins with a ``% name`` line, followed by ``keyword value``
lines:

======== =====================================================================
keyword  meaning
======== =====================================================================
``path`` common directory prepended to any following bare filenames
``list`` site-name list file (same file j2ws3d takes)
``data`` inversion data file
``resp`` forward-response file
``raw``  directory holding the ``.dat`` / EDI files (if not next to ``list``)
``mod``  model file
======== =====================================================================

Multiple datasets may appear in one file; any combination of data / raw
data / response is allowed as long as at least one is present.

Example::

    python data_plot.py -n abi-gren -c abi0:abi45:abi90
"""
import numpy as np
import re
from PyQt5.uic import loadUiType
from PyQt5 import QtWidgets, QtCore, QtGui
from matplotlib.figure import Figure
from matplotlib.pyplot import imread
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.backends.backend_qt5agg import (
    FigureCanvasQTAgg as FigureCanvas,
    NavigationToolbar2QT as NavigationToolbar)
import sys
import os
from gateway_mt import gplot, utils, data_structures, IO
from gateway_mt import resources
from gateway_mt.GUI_common.classes import FileDialog, ColourMenu, TwoInputDialog, FileInputParser, MyPopupDialog
from gateway_mt.GUI_common.windows import Modeling1D
from gateway_mt.GUI_common.common_functions import check_key_presses
from gateway_mt.IO import debug_print
try:
    import importlib.resources as pkg_resources
except ImportError:
    import importlib_resources as pkg_resources


path = os.path.dirname(os.path.realpath(__file__))
with pkg_resources.path(resources, 'data_plot.jpg') as p:
    data_plot_jpg = str(p)

Ui_MainWindow, QMainWindow = loadUiType(os.path.join(path, 'data_plot.ui'))
UI_MapViewWindow, QMapViewMain = loadUiType(os.path.join(path, 'map_viewer.ui'))


class MapMain(QMapViewMain, UI_MapViewWindow):
    """Plan-view map window (``map_viewer.ui``).

    Thin controller around a :class:`gateway_mt.gplot.MapView` (``self.map``):
    the menu actions and toggles read GUI widgets, set attributes on
    ``self.map``, and call :meth:`update_map`. That reads the controls
    into a :class:`gateway_mt.gplot.MapSettings` (:meth:`map_settings`)
    and redraws with :meth:`gateway_mt.gplot.MapView.draw`.
    Constructed by :class:`DataMain`.

    Most handlers follow one shape and are not documented individually:
    a ``set_<thing>`` method reads a value (a ``QInputDialog``, a menu
    action, a combo box), stores it on ``self.map``, and calls
    :meth:`update_map` if the affected layer is showing.  The
    ``set_*_cax`` family sets the matching ``MapView`` colour-axis range.

    Parameters
    ----------
    dataset : gateway_mt.data_structures.Dataset
        The dataset to map.
    sites : list of str
        All site names, in plot order.
    active_sites : list of str
        The highlighted subset.
    """

    #: ``pseudoFillType`` entries (lower case) and the quantity each plots.
    PSEUDOSECTION_FILLS = {'apparent resistivity': 'Rho', 'phase': 'Pha', 'tipper amplitude': 'tip',
                           'bostick depth': 'bost', 'beta': 'beta', 'abs. beta': 'absbeta',
                           'pt azimuth': 'azimuth', 'pt split': 'pt_split', 'phi_max': 'phi_max',
                           'phi_min': 'phi_min'}
    #: ``arrowType`` entries (lower case) and the arrows each draws.
    ARROW_TYPES = {'real': ['R'], 'imaginary': ['I'], 'both': ['R', 'I']}
    #: Phase-tensor types, in ``phaseTensorType`` order.
    PT_TYPES = ('phi', 'phi_a', 'Ua', 'Va')

    def __init__(self, dataset, sites, active_sites):
        super(MapMain, self).__init__()
        self.setupUi(self)
        self.active_period = 0
        self.map = gplot.MapView()
        self.fig = self.map.window['figure']
        self.background_image = {'extent': [], 'image': []}
        self.init_map(dataset, sites, active_sites)
        self.periods = self.map.site_data['data'].periods
        self.colourMenu = ColourMenu(self)
        self.menuBar().addMenu(self.colourMenu)
        self.set_period_label()
        self.add_mpl(self.map.window['figure'])
        self.connect_widgets()

    def connect_widgets(self):
        """Wire every menu action / toggle / combo to its handler.

        Induction and phase-tensor controls are enabled only for the
        inversion types that carry those components (tipper -> 3 / 5,
        impedance -> 1 / 5 / 6); the rest are disabled and the matching
        pseudosection fill options removed.
        """
        #  Connect induction arrow toggles
        if self.map.dataset.data.inv_type in (3, 5):
            self.toggle_dataInduction.clicked.connect(self.update_map)
            self.toggle_responseInduction.clicked.connect(self.update_map)
            self.toggle_normalizeInduction.clicked.connect(self.update_map)
            self.arrowType.currentIndexChanged.connect(self.update_map)
        else:
            self.toggle_dataInduction.setEnabled(False)
            self.toggle_responseInduction.setEnabled(False)
            self.toggle_normalizeInduction.setEnabled(False)
            self.pseudoFillType.removeItem(self.pseudoFillType.findText('Tipper Amplitude'))
            self.arrowType.setEnabled(False)
        #  Connect phase tensor toggles
        if self.map.dataset.data.inv_type in (1, 5, 6):
            self.toggle_dataPhaseTensor.clicked.connect(self.data_phase_tensor)
            self.toggle_responsePhaseTensor.clicked.connect(self.resp_phase_tensor)
            self.toggle_nonePhaseTensor.clicked.connect(self.none_phase_tensor)
            self.PhaseTensor_fill.currentIndexChanged.connect(self.update_map)
            self.Bar_fill.currentIndexChanged.connect(self.update_map)
            self.PTDifference.currentIndexChanged.connect(self.pt_diff_definition)
            self.phaseTensorType.addItem('Φ')
            self.phaseTensorType.addItem('Φₐ')
            self.phaseTensorType.addItem('Uₐ')
            self.phaseTensorType.addItem('Vₐ')
            self.phaseTensorType.currentIndexChanged.connect(self.update_map)
        else:
            self.toggle_dataPhaseTensor.setEnabled(False)
            self.toggle_responsePhaseTensor.setEnabled(False)
            self.toggle_nonePhaseTensor.setEnabled(False)
            self.PhaseTensor_fill.setEnabled(False)
            self.Bar_fill.setEnabled(False)
            self.phaseTensorType.setEnabled(False)
            self.PTDifference.setEnabled(False)
            self.pseudoFillType.removeItem(self.pseudoFillType.findText('Beta'))
            self.pseudoFillType.removeItem(self.pseudoFillType.findText('Abs. Beta'))
            self.pseudoFillType.removeItem(self.pseudoFillType.findText('PT Azimuth'))
        #  Connect pseudo-section plotting toggles
        # self.toggle_rhoPseudo.clicked.connect(self.update_map)
        # self.toggle_phasePseudo.clicked.connect(self.update_map)
        # self.toggle_tipPseudo.clicked.connect(self.update_map)
        # self.toggle_depthPseudo.clicked.connect(self.update_map)
        self.toggle_dataPseudo.clicked.connect(self.update_map)
        self.toggle_responsePseudo.clicked.connect(self.update_map)
        self.Pseudosection_fill.currentIndexChanged.connect(self.update_map)
        self.pseudoFillType.currentIndexChanged.connect(self.update_map)
        self.nInterp.editingFinished.connect(self.update_map)
        self.Interpolant.insertItems(0, ['RBF-Linear', 'Linear', 'Cubic', 'Nearest'])
        if self.map.has_nn:
            self.Interpolant.insertItem(0, 'Natural')
            self.Interpolant.setCurrentIndex(0)
        self.Interpolant.currentIndexChanged.connect(self.update_map)
        ###################################################
        #  Set up period scroll bar
        self.PeriodScrollBar.valueChanged.connect(self.change_period)
        self.PeriodScrollBar.setMinimum(1)
        self.PeriodScrollBar.setMaximum(len(self.map.site_data['data'].periods))
        ###################################################
        #  Set up colour map selections
        self.colourMenu.action_group.triggered.connect(self.set_colourmap)
        self.colourMenu.map.invert_cmap.triggered.connect(self.set_colourmap)
        ###################################################
        # Reordering submenus
        self.colourMenu.removeAction(self.colourMenu.limits)
        self.colourMenu.removeAction(self.colourMenu.lut)
        self.colourMenu.limits = self.colourMenu.addMenu('Colour Limits')
        self.colourMenu.lut = self.colourMenu.addAction('# Colour Intervals')
        self.colourMenu.rho_limits = self.colourMenu.limits.addAction('Rho')
        self.colourMenu.aniso_limits = self.colourMenu.limits.addAction('Anisotropic Ratio')
        self.colourMenu.phase_limits = self.colourMenu.limits.addAction('Phase')
        self.colourMenu.phase_split_limits = self.colourMenu.limits.addAction('Phase Splits')
        self.colourMenu.difference_limits = self.colourMenu.limits.addAction('Difference')
        self.colourMenu.delta_limits = self.colourMenu.limits.addAction('Delta')
        self.colourMenu.skew_limits = self.colourMenu.limits.addAction('Skew')
        self.colourMenu.tipper_limits = self.colourMenu.limits.addAction('Tipper')
        self.colourMenu.rms_limits = self.colourMenu.limits.addAction('RMS')
        ###################################################
        self.colourMenu.lut.triggered.connect(self.set_lut)
        self.groupColourmaps = QtWidgets.QActionGroup(self)
        self.colourMenu.rho_limits.triggered.connect(self.set_rho_cax)
        self.colourMenu.aniso_limits.triggered.connect(self.set_aniso_cax)
        self.colourMenu.phase_limits.triggered.connect(self.set_phase_cax)
        self.colourMenu.delta_limits.triggered.connect(self.set_delta_cax)
        self.colourMenu.phase_split_limits.triggered.connect(self.set_phase_split_cax)
        self.colourMenu.difference_limits.triggered.connect(self.set_difference_cax)
        self.colourMenu.tipper_limits.triggered.connect(self.set_tipper_cax)
        self.colourMenu.skew_limits.triggered.connect(self.set_skew_cax)
        self.colourMenu.rms_limits.triggered.connect(self.set_rms_cax)
        ###################################################
        self.PTRotGroup = QtWidgets.QActionGroup(self)
        self.actionPTRotAxisX.setActionGroup(self.PTRotGroup)
        self.actionPTRotAxisY.setActionGroup(self.PTRotGroup)
        self.PTRotGroup.triggered.connect(self.update_map)
        ###################################################
        self.inductionConventionGroup = QtWidgets.QActionGroup(self)
        self.inductionConventionGroup.addAction(self.actionParkinson)
        self.inductionConventionGroup.addAction(self.actionWeise)
        self.inductionConventionGroup.setExclusive(True)
        self.inductionConventionGroup.triggered.connect(self.update_map)
        ###################################################
        # Annotate Options
        self.groupAnnotate = QtWidgets.QActionGroup(self)
        self.actionAnnotate_All.setActionGroup(self.groupAnnotate)
        self.actionAnnotate_None.setActionGroup(self.groupAnnotate)
        self.actionAnnotate_Active.setActionGroup(self.groupAnnotate)
        self.groupAnnotate.triggered.connect(self.set_annotations)
        # Marker Options
        self.actionMarker_Size.triggered.connect(self.set_marker_size)
        self.actionMarker_Shape.triggered.connect(self.set_marker_shape)
        self.actionMarker_Colour.triggered.connect(self.set_marker_colour)
        self.actionFilled.triggered.connect(self.set_marker_fill)
        # Phase Tensor Options
        self.actionPhaseTensorScale.triggered.connect(self.set_pt_scale)
        self.actionMinimumAxisRatio.triggered.connect(self.set_pt_axis_ratio)
        self.actionPTPhaseErrorTolerance.triggered.connect(self.set_pt_phase_error_tol)
        self.actionPTRhoErrorTolerance.triggered.connect(self.set_pt_rho_error_tol)
        self.actionEqualAspect.triggered.connect(self.update_map)
        self.actionDeltaScalingFactor.triggered.connect(self.set_delta_scale)
        # Induction Arrow Options
        self.actionInductionScale.triggered.connect(self.set_induction_scale)
        self.actionInductionErrorTolerance.triggered.connect(self.set_induction_error_tol)
        self.actionInductionCutoff.triggered.connect(self.set_induction_cutoff)
        # RMS plotting
        if self.map.dataset.response.sites:
            self.plotRMS.clicked.connect(self.update_map)
        else:
            self.plotRMS.setEnabled(False)
        self.action_rmsColour.triggered.connect(self.set_rms_plot)
        self.action_rmsSize.triggered.connect(self.set_rms_plot)
        self.action_rmsLabels.triggered.connect(self.set_rms_plot)
        # Model plan view plotting
        if self.map.dataset.model.file:
            self.toggle_planView.clicked.connect(self.update_map)
            self.planSlice.valueChanged.connect(self.update_map)
            self.planSlice.setMinimum(0)
            self.planSlice.setMaximum(self.map.dataset.model.nz - 1)
            if not self.map.dataset.model.isotropic:
                self.rhoAxis.addItem('rho_x / rho_y')
                self.rhoAxis.addItem('rho_x / rho_z')
                self.rhoAxis.addItem('rho_y / rho_z')
                self.rhoAxis.currentIndexChanged.connect(self.update_map)
            else:
                self.rhoAxis.setEnabled(False)
        else:
            self.toggle_planView.setEnabled(False)
            self.planSlice.setEnabled(False)
            self.rhoAxis.setEnabled(False)
        # JPEG Loading
        self.actionLoad_JPEG.triggered.connect(self.load_jpeg)
        self.actionShow_JPEG.triggered.connect(self.show_jpeg)
        self.actionOpacity.triggered.connect(self.set_image_opacity)
        # Coordinate System
        self.groupCoords = QtWidgets.QActionGroup(self)
        self.action_coordUTM.setActionGroup(self.groupCoords)
        self.action_coordLocal.setActionGroup(self.groupCoords)
        self.action_coordLatlong.setActionGroup(self.groupCoords)
        self.action_coordLambert.setActionGroup(self.groupCoords)
        self.groupCoords.triggered.connect(self.coord_system)
        # Spatial Units
        self.unitsGroup = QtWidgets.QActionGroup(self)
        self.unitsGroup.addAction(self.actionKilometers)
        self.unitsGroup.addAction(self.actionMeters)
        self.unitsGroup.setExclusive(True)
        self.unitsGroup.triggered.connect(self.set_spatial_units)
        # Hook up the font size menu
        self.actionFontSettings.triggered.connect(self.set_fontsize)
        # Pseudosection options
        self.actionIncludeOutliers.triggered.connect(self.set_pseudosection_options)
        self.actionStandardDeviation.triggered.connect(self.set_pseudosection_std)

    @property
    def PT_type(self):
        """str: Phase-tensor family selected in the ``phaseTensorType``
        combo: ``'phi'`` / ``'phi_a'`` / ``'Ua'`` / ``'Va'`` (defaults
        to ``'phi'``)."""
        index = self.phaseTensorType.currentIndex()
        return self.PT_TYPES[index] if 0 <= index < len(self.PT_TYPES) else 'phi'

    def set_rms_plot(self):
        self.map.rms_plot_style = []
        if self.action_rmsColour.isChecked():
            self.map.rms_plot_style += ['colour']
        if self.action_rmsSize.isChecked():
            self.map.rms_plot_style += ['size']
        if self.action_rmsLabels.isChecked():
            self.map.rms_plot_style += ['labels']
        self.update_map()

    def set_pseudosection_options(self):
        """Push the "include outliers" checkbox to ``map.include_outliers``
        and redraw if a pseudosection is showing."""
        self.map.include_outliers = self.actionIncludeOutliers.isChecked()
        if self.toggle_dataPseudo.checkState() or self.toggle_responsePseudo.checkState():
            self.update_map()

    def set_pseudosection_std(self):
        val, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                           '# Standard Deviations',
                                                           'Value: ',
                                                           self.map.allowed_std, 0, 100, 2)
        if ok_pressed:
            self.map.allowed_std = val
            self.set_pseudosection_options()

    def set_pt_rot_axis(self):
        """Set the phase-tensor rotation reference axis (``'x'`` / ``'y'``)
        from the menu (see
        :meth:`gateway_mt.gplot.MapView.set_pt_rotation_axis`)."""
        self.map.set_pt_rotation_axis('x' if self.actionPTRotAxisX.isChecked() else 'y')

    def coord_system(self):
        """Switch the map coordinate system from the menu selection
        (local / UTM / lat-long / Lambert).  If the target system can't
        be verified (no raw-data locations), warn and fall back to
        local."""
        can_do = 1
        if self.action_coordLocal.isChecked():
            if self.map.verify_coordinate_system('local'):
                self.map.coordinate_system = 'local'
        elif self.action_coordUTM.isChecked():
            if self.map.verify_coordinate_system('utm'):
                self.map.coordinate_system = 'utm'
            else:
                can_do = 0

        elif self.action_coordLatlong.isChecked():
            if self.map.verify_coordinate_system('latlong'):
                self.map.coordinate_system = 'latlong'
            else:
                can_do = 0
        elif self.action_coordLambert.isChecked():
            if self.map.verify_coordinate_system('lambert'):
                self.map.coordinate_system = 'lambert'
            else:
                can_do = 0
        if can_do:
            self.update_map()
        else:
            QtWidgets.QMessageBox.warning(self, '...', 'Unable to change coordinate system.')
            self.action_coordLocal.setChecked(True)

    def set_image_opacity(self):
        val, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                           'Opacity',
                                                           'Value: ',
                                                           self.map.image_opacity, 0, 1, 2)
        if ok_pressed:
            self.map.image_opacity = val
            if self.actionShow_JPEG.isChecked():
                self.update_map()

    def show_jpeg(self):
        if self.actionShow_JPEG.isChecked():
            if self.background_image['extent']:
                self.update_map()
                print('Updating')
            else:
                self.actionShow_JPEG.setChecked(0)
                print('Not Updating')
        else:
            self.update_map()

    def load_jpeg(self):
        """Load a georeferenced background image: read the JPEG plus its
        ``.jgw`` world file, compute the data-coordinate extent (scaled to
        km if needed) and store both in ``self.background_image``."""
        file_name = QtWidgets.QFileDialog.getOpenFileName(self, 'Get JPEG', '', 'Image Files (*.jpg *.jpeg)')[0]
        if file_name:
            im = imread(file_name)
            with open(file_name.split('.')[0] + '.jgw', 'r') as f:
                xsize = float(f.readline())
                dummy = f.readline()
                dummy = f.readline()
                ysize = 1 * float(f.readline())
                x1 = float(f.readline())
                y2 = float(f.readline())
            x2 = x1 + xsize * im.shape[1]
            y1 = y2 + ysize * im.shape[0]
            if self.map.spatial_units == 'km':
                x1, x2, y1, y2 = [x/1000 for x in [x1, x2, y1, y2]]
            self.background_image['image'] = im
            self.background_image['extent'] = [x1, x2, y1, y2]
            self.actionShow_JPEG.setChecked(True)
            self.update_map()

    def data_phase_tensor(self):
        """Handle the "data" phase-tensor checkbox: clear "none", clear
        "response" if the exclusive toggle is on, and redraw.
        :meth:`resp_phase_tensor` / :meth:`none_phase_tensor` are the
        mirror handlers for the other two checkboxes."""
        if self.toggle_dataPhaseTensor.isChecked():
            self.toggle_nonePhaseTensor.setCheckState(0)
        if self.toggle_PTExclusive.isChecked():
            self.toggle_responsePhaseTensor.setCheckState(0)
        self.update_map()

    def resp_phase_tensor(self):
        if self.toggle_responsePhaseTensor.isChecked():
            self.toggle_nonePhaseTensor.setCheckState(0)
        if self.toggle_PTExclusive.isChecked():
            self.toggle_dataPhaseTensor.setCheckState(0)
        self.update_map()

    def none_phase_tensor(self):
        if self.toggle_nonePhaseTensor.isChecked():
            self.toggle_dataPhaseTensor.setCheckState(0)
            self.toggle_responsePhaseTensor.setCheckState(0)
        self.update_map()

    def set_marker_fill(self):
        if self.actionFilled.isChecked():
            self.map.site_fill = True
        else:
            self.map.site_fill = False
        self.update_map()

    def set_spatial_units(self):
        """Switch the map axes between metres and kilometres, refresh the
        site locations and redraw."""
        if self.actionKilometers.isChecked():
            self.map.set_spatial_units('km')
        elif self.actionMeters.isChecked():
            self.map.set_spatial_units('m')
        self.map.set_locations()
        self.update_map()

    def set_fontsize(self):
        values, ret = TwoInputDialog.get_inputs(label_1='Tick Label Size',
                                                label_2='Axes Label Size',
                                                initial_1=str(self.map.tick_fontsize),
                                                initial_2=str(self.map.label_fontsize),
                                                parent=self,
                                                expected=float)
        if ret:
            self.map.tick_fontsize = values[0]
            self.map.label_fontsize = values[1]
            self.update_map()

    def set_pt_axis_ratio(self):
        d, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                         'Ratio',
                                                         'Value:',
                                                         self.map.min_pt_ratio,
                                                         0.01, 1, 2)
        if ok_pressed:
            self.map.min_pt_ratio = d
            if not self.toggle_nonePhaseTensor.isChecked():
                self.update_map()

    def set_delta_scale(self):
        d, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                         'Scale',
                                                         'Value:',
                                                         self.map.pt_delta_scale,
                                                         0.01, 100, 2)
        if ok_pressed:
            self.map.pt_delta_scale = d
            if not self.toggle_nonePhaseTensor.isChecked():
                self.update_map()

    def set_pt_scale(self):
        d, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                         'Scale',
                                                         'Value:',
                                                         self.map.pt_scale,
                                                         0.01, 100, 2)
        if ok_pressed:
            self.map.pt_scale = d
            if not self.toggle_nonePhaseTensor.isChecked():
                self.update_map()

    def set_induction_cutoff(self):
        d, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                         'Scale',
                                                         'Value:',
                                                         self.map.induction_cutoff,
                                                         0.01, 100, 2)
        if ok_pressed:
            self.map.induction_cutoff = d
            if self.toggle_dataInduction.isChecked() or self.toggle_responseInduction.isChecked():
                self.update_map()

    def set_induction_scale(self):
        d, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                         'Scale',
                                                         'Value:',
                                                         self.map.induction_scale,
                                                         0.01, 100, 2)
        if ok_pressed:
            self.map.induction_scale = d
            if self.toggle_dataInduction.isChecked() or self.toggle_responseInduction.isChecked():
                self.update_map()

    def set_induction_error_tol(self):
        d, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                         'Tolerance',
                                                         'Value:',
                                                         self.map.induction_error_tol,
                                                         0.01, 100, 2)
        if ok_pressed:
            self.map.induction_error_tol = d
            if self.toggle_dataInduction.isChecked() or self.toggle_responseInduction.isChecked():
                self.update_map()

    def set_pt_rho_error_tol(self):
        d, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                         'Tolerance',
                                                         'Value:',
                                                         self.map.rho_error_tol,
                                                         0.0001, 100, 2)
        if ok_pressed:
            self.map.rho_error_tol = d
            if not self.toggle_nonePhaseTensor.isChecked():
                self.update_map()

    def set_pt_phase_error_tol(self):
        d, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                         'Tolerance',
                                                         'Value:',
                                                         self.map.phase_error_tol,
                                                         0, 180, 1)
        if ok_pressed:
            self.map.phase_error_tol = d
            if not self.toggle_nonePhaseTensor.isChecked():
                self.update_map()

    def pt_diff_definition(self):
        """Set ``map.pt_difference_definition`` from the ``PTDifference``
        combo (Booker / Hill / Heise / Castro / Roots_1 / Roots_2) and
        redraw when a data-minus-response tensor is showing."""
        index = self.PTDifference.currentIndex()
        definition = self.PTDifference.itemText(index)
        if definition in ('Booker', 'Hill', 'Heise', 'Castro', 'Roots_1', 'Roots_2'):
            self.map.pt_difference_definition = definition
        if self.toggle_dataPhaseTensor.isChecked() and self.toggle_responsePhaseTensor.isChecked():
            self.update_map()

    def set_annotations(self):
        """Set which site names are labelled (all / none / active) from
        the Annotate menu group and redraw."""
        if self.actionAnnotate_All.isChecked():
            self.map.annotate_sites = 'all'
        elif self.actionAnnotate_None.isChecked():
            self.map.annotate_sites = 'none'
        elif self.actionAnnotate_Active.isChecked():
            self.map.annotate_sites = 'active'
        self.update_map()

    def set_marker_size(self):
        d, ok_pressed = QtWidgets.QInputDialog.getDouble(self,
                                                         'Marker Size',
                                                         'Value:',
                                                         self.map.markersize,
                                                         0.1, 20, 2)
        if ok_pressed and d != self.map.markersize:
            self.map.markersize = d
            self.update_map()

    def set_marker_colour(self):
        colours = ['Black', 'Blue', 'Red', 'Green', 'Cyan', 'Yellow', 'Magenta']
        codes = {'Black': 'k',
                 'Blue': 'b',
                 'Red': 'r',
                 'Green': 'g',
                 'Cyan': 'c',
                 'Yellow': 'y',
                 'Magenta': 'm'}
        d, ok_pressed = QtWidgets.QInputDialog.getItem(self,
                                                       'Marker Colour',
                                                       'Colour:',
                                                       colours,
                                                       0, False)
        if ok_pressed:
            code = codes[d]
            self.map.site_interior = code
            self.update_map()

    def set_marker_shape(self):
        shapes = ['.', 'o', '*', 'x', '^', 'v']
        d, ok_pressed = QtWidgets.QInputDialog.getItem(self,
                                                       'Marker Shape',
                                                       'Shape:',
                                                       shapes,
                                                       0, False)
        if ok_pressed:
            self.map.site_marker = d
            self.update_map()

    def set_lut(self):
        inputs, ret = self.colourMenu.set_lut(initial=self.map.lut)
        if ret:
            self.map.lut = inputs
            self.update_map()

    def set_cax(self, initial_1, initial_2):
        """Prompt for a ``[lower, upper]`` colour-axis range (seeded with
        the current values) and return it as floats, or ``None`` if the
        dialog was cancelled or the inputs were invalid.  Shared by every
        ``set_*_cax`` handler."""
        inputs, ret = self.colourMenu.set_clim(initial_1=str(initial_1),
                                               initial_2=str(initial_2))
        if not ret:
            return None
        try:
            lower, upper = float(inputs[0]), float(inputs[1])
        except ValueError:
            print('Bad inputs to clim')
            return None
        if lower < upper:
            return lower, upper
        print('Invalid colour limits')
        return None

    def set_rho_cax(self):
        limits = self.set_cax(self.map.rho_cax[0], self.map.rho_cax[1])
        if limits is not None and limits != self.map.rho_cax:
            self.map.rho_cax = limits
            self.map.model_cax = limits
            self.update_map()

    def set_aniso_cax(self):
        limits = self.set_cax(self.map.aniso_cax[0], self.map.aniso_cax[1])
        if limits is not None and limits != self.map.aniso_cax:
            self.map.aniso_cax = limits
            self.update_map()

    def set_difference_cax(self):
        limits = self.set_cax(self.map.diff_cax[0], self.map.diff_cax[1])
        if limits is not None and limits != self.map.diff_cax:
            self.map.diff_cax = limits
            self.update_map()

    def set_phase_cax(self):
        limits = self.set_cax(self.map.phase_cax[0], self.map.phase_cax[1])
        if limits is not None and limits != self.map.phase_cax:
            self.map.phase_cax = limits
            self.update_map()

    def set_delta_cax(self):
        limits = self.set_cax(self.map.delta_cax[0], self.map.delta_cax[1])
        if limits is not None and limits != self.map.delta_cax:
            self.map.delta_cax = limits
            self.update_map()

    def set_phase_split_cax(self):
        limits = self.set_cax(self.map.phase_split_cax[0], self.map.phase_split_cax[1])
        if limits is not None and limits != self.map.phase_split_cax:
            self.map.phase_split_cax = limits
            self.update_map()

    def set_tipper_cax(self):
        limits = self.set_cax(self.map.tipper_cax[0], self.map.tipper_cax[1])
        if limits is not None and limits != self.map.tipper_cax:
            self.map.tipper_cax = limits
            self.update_map()

    def set_skew_cax(self):
        limits = self.set_cax(self.map.skew_cax[0], self.map.skew_cax[1])
        if limits is not None and limits != self.map.skew_cax:
            self.map.skew_cax = limits
            self.update_map()

    def set_rms_cax(self):
        limits = self.set_cax(self.map.rms_cax[0], self.map.rms_cax[1])
        if limits is not None and limits != self.map.rms_cax:
            self.map.rms_cax = limits
            if self.plotRMS.checkState():
                self.update_map()

    def set_colourmap(self):
        """Set ``map.colourmap`` / ``map.invert_cmap`` from the Colour
        menu and redraw."""
        self.map.colourmap = self.colourMenu.action_group.checkedAction().text()
        self.map.invert_cmap = self.colourMenu.map.invert_cmap.isChecked()
        self.update_map()

    def set_period_label(self):
        """Refresh the "Period / Frequency" label for the active period."""
        period = self.periods[self.active_period]
        self.periodLabel.setText('Period: {:>6.4g} s\n Frequency: {:>6.4g} Hz'.format(period,
                                                                                      1 / period))

    def change_period(self, idx):
        """Period scroll-bar handler: set the active period (1-based
        ``idx``), update the label and redraw."""
        self.active_period = idx - 1
        self.set_period_label()
        self.update_map()

    def DEBUG_FUNC(self):
        """Developer scratch method: not wired to any widget."""
        print('This is a debug function')
        X, Y = [], []
        for site in self.map.site_names:
            if 'TZXR' in self.map.site_data['data'].sites[site].components:
                X.append(self.map.site_data['data'].sites[site].data['TZXR'][-1])
            else:
                X.append(0)
            if 'TZYR' in self.map.site_data['data'].sites[site].components:
                Y.append(self.map.site_data['data'].sites[site].data['TZYR'][-1])
            else:
                Y.append(0)

    def add_mpl(self, fig):
        """Embed ``fig`` in a :class:`FigureCanvas` plus navigation
        toolbar inside the ``mplvl`` layout."""
        self.canvas = FigureCanvas(fig)
        self.mplvl.addWidget(self.canvas)
        self.toolbar = NavigationToolbar(canvas=self.canvas,
                                         parent=self.mplwindow, coordinates=True)
        self.canvas.draw()
        self.mplvl.addWidget(self.toolbar)

    def init_map(self, dataset, sites, active_sites):
        """Load ``dataset`` into ``self.map`` and compute the initial
        site locations (generic / active / all) in the current
        coordinate system (see
        :meth:`gateway_mt.gplot.MapView.load_dataset`)."""
        units = 'km' if self.actionKilometers.isChecked() else 'm' if self.actionMeters.isChecked() else None
        self.map.load_dataset(dataset, sites=sites, active_sites=active_sites, spatial_units=units)
        if self.map.model:
            self.planSlice.setMaximum(self.map.dataset.model.nz - 1)

    def update_map(self):
        """Redraw the whole map from the current controls (see
        :meth:`map_settings` and :meth:`gateway_mt.gplot.MapView.draw`).

        Every change triggers a full redraw; there is no incremental path
        yet.
        """
        self.x_lim = self.map.window['axes'][0].get_xlim()
        self.y_lim = self.map.window['axes'][0].get_ylim()
        settings = self.map_settings()
        self.map.draw(settings)
        if settings.plan_slice is not None:
            depth = self.map.model.dz[settings.plan_slice]
            self.planDepth.setText('{:0.6g} {}'.format(depth, self.map.model.spatial_units))
        self.set_axis_settings()
        self.canvas.draw()

    def map_settings(self):
        """Read the controls into a :class:`gateway_mt.gplot.MapSettings`.

        Showing the model plan view unticks the pseudosection boxes, and
        any data type without sites is unticked (see the ``get_*_toggles``
        methods).
        """
        plan_view = bool(self.toggle_planView.checkState())
        if plan_view:
            self.toggle_responsePseudo.setCheckState(0)
            self.toggle_dataPseudo.setCheckState(0)
        pseudosection = self.get_pseudosection_toggles()
        phase_tensors = self.get_PT_toggles()
        induction = self.get_induction_toggles()
        show_image = self.actionShow_JPEG.isChecked() and len(self.background_image['extent'])
        return gplot.MapSettings(
            period_idx=self.active_period,
            image=self.background_image['image'] if show_image else None,
            image_extent=self.background_image['extent'],
            plan_slice=self.planSlice.value() if plan_view else None,
            rho_axis=self.rhoAxis.currentText(),
            pseudosection=pseudosection['data'] if pseudosection['fill'] else [],
            pseudosection_fill=''.join([pseudosection['fill'] or '', pseudosection['component']]),
            interpolant=self.Interpolant.currentText().lower(),
            n_interp=self.nInterp.value(),
            plot_rms=bool(self.plotRMS.checkState()),
            phase_tensors=[] if 'None' in phase_tensors['data'] else phase_tensors['data'],
            pt_fill=phase_tensors['fill'],
            pt_bar_fill=self.Bar_fill.currentText(),
            pt_type=self.PT_type,
            pt_rotation_axis='x' if self.actionPTRotAxisX.isChecked() else 'y',
            induction_arrows=induction['data'],
            normalize_arrows=induction['normalize'],
            arrow_type=self.ARROW_TYPES.get(self.arrowType.currentText().lower(), ['R', 'I']),
            arrow_convention='weise' if self.actionWeise.isChecked() else 'parkinson',
            equal_aspect=self.actionEqualAspect.isChecked())

    def set_axis_settings(self):
        """Apply the equal-aspect and lock-axis menu options and refresh
        the navigation toolbar history."""
        if self.actionEqualAspect.isChecked():
            self.map.window['axes'][0].set_aspect('equal')
        else:
            self.map.window['axes'][0].set_aspect('auto')
        self.toolbar.update()
        self.toolbar.push_current()
        if self.actionLockAxis.isChecked():
            self.map.window['axes'][0].set_xlim(self.x_lim)
            self.map.window['axes'][0].set_ylim(self.y_lim)

    def get_pseudosection_toggles(self):
        """Collect the pseudosection state into
        ``{'data': [...], 'fill': <param>, 'component': <XY/YX/...>}``
        from the data/response checkboxes and the two fill combos."""
        toggles = {'data': [], 'fill': None, 'component': None}
        if self.toggle_dataPseudo.checkState() and self.map.dataset.data.sites:
            toggles['data'].append('data')
        if self.toggle_responsePseudo.checkState() and self.map.dataset.response.sites:
            toggles['data'].append('response')
        else:
            self.toggle_responsePseudo.setCheckState(0)
        toggles['fill'] = self.PSEUDOSECTION_FILLS.get(self.pseudoFillType.currentText().lower())
        index = self.Pseudosection_fill.currentIndex()
        toggles['component'] = self.Pseudosection_fill.itemText(index)
        return toggles

    def get_PT_toggles(self):
        """Collect the phase-tensor state into
        ``{'data': [...], 'fill': <PhaseTensor_fill text>}``.  Forces
        ``'None'`` (and unchecks data / response) when nothing is
        selected."""
        toggles = {'data': [], 'fill': 'Alpha'}
        if self.toggle_dataPhaseTensor.checkState() and self.map.dataset.data.sites:
            toggles['data'].append('data')
        if self.toggle_responsePhaseTensor.checkState() and self.map.dataset.response.sites:
            toggles['data'].append('response')
        if self.toggle_nonePhaseTensor.checkState() or not toggles['data']:
            toggles['data'].append('None')
            self.toggle_nonePhaseTensor.setCheckState(2)
            self.toggle_dataPhaseTensor.setCheckState(0)
            self.toggle_responsePhaseTensor.setCheckState(0)
        index = self.PhaseTensor_fill.currentIndex()
        toggles['fill'] = self.PhaseTensor_fill.itemText(index)
        return toggles

    def get_induction_toggles(self):
        """Collect the induction-arrow state into
        ``{'data': [...], 'normalize': bool}``, unchecking any data type
        that has no sites."""
        toggles = {'data': [], 'normalize': False}
        if self.toggle_dataInduction.checkState() and self.map.dataset.data.sites:
            toggles['data'].append('data')
        else:
            self.toggle_dataInduction.setCheckState(0)
        if self.toggle_responseInduction.checkState() and self.map.dataset.response.sites:
            toggles['data'].append('response')
        else:
            self.toggle_responseInduction.setCheckState(0)
        if self.toggle_normalizeInduction.checkState():
            toggles['normalize'] = True

        return toggles


class DataMain(QMainWindow, Ui_MainWindow):
    """Main data-plotting / editing window (``data_plot.ui``).

    Loads every dataset named in ``dataset_dict`` into a
    :class:`gateway_mt.data_structures.Dataset`, keeps them in
    ``self.stored_datasets`` (the active one is ``self.dataset``), and
    drives a :class:`gateway_mt.gplot.DataPlotManager` (``self.dpm``) that draws
    the response curves one site per subplot.  Also owns a
    :class:`MapMain` (``self.map_view``) and, on demand, a 1-D modelling
    window.

    The left panel selects data types / components / scaling / errors and
    the sites to show; the plot area supports click-to-edit (add / remove
    periods, flag / unflag data) via :meth:`onpick` / :meth:`onpick_flagged`;
    the right panel holds the error tree, error floors and RMS tables.
    The File menu writes the edited dataset back out (list + WSINV3DMT /
    ModEM / GoFEM).

    Parameters
    ----------
    dataset_dict : dict
        ``{name: {'data': ..., 'list': ..., 'response': ..., 'raw_path':
        ..., 'model': ...}}``, as returned by
        :func:`parse_commandline` / ``FileInputParser``.  Missing keys
        default to ``''``.  A ``list`` file shared between datasets is
        loaded once and reused.
    edi_locs_from : {'definemeas', 'listfile'}, optional
        Where ``RawData`` should take EDI locations from.

    Attributes
    ----------
    dataset : gateway_mt.data_structures.Dataset
        The active dataset.
    stored_datasets : dict
        ``{name: Dataset}`` for every dataset loaded.
    dpm : gateway_mt.gplot.DataPlotManager
    map_view : MapMain
    site_names : list of str
        The sites currently plotted (property; also drives the subplot
        count).
    stored_sites : dict
        The active dataset's
        :attr:`~gateway_mt.data_structures.Dataset.removed_sites`: data
        for the sites removed, so they can be re-added.

    Notes
    -----
    Many handlers share one shape and are not documented individually: a
    ``set_<thing>_limits`` method prompts for a ``[lower, upper]`` pair
    and writes it into ``dpm.ax_lim_dict``; the other small ``set_*`` /
    ``toggle_*`` handlers read a widget, set an attribute on ``self.dpm``
    (or ``self.dataset``) and call :meth:`update_dpm`.
    """

    def __init__(self, dataset_dict, edi_locs_from='definemeas'):
        """Load every dataset, build the widgets / plot manager / map
        window and draw the initial figure (first six sites)."""
        super(DataMain, self).__init__()
        self.fig_dpi = 300
        self.pick_tol = 0.05
        self.DEBUG = False
        self.setupUi(self)
        self.cid = {'DataSelect': []}
        self.old_val = ''
        self.fig = Figure()
        self.file_dialog = FileDialog(self)
        self.map = {'fig': None, 'canvas': None, 'axis': None,
                    'plots': {'all': None, 'highlight': None, 'mesh': None}}
        list_files = {}
        for ii, (dname, files) in enumerate(dataset_dict.items()):
            files = {file_type: files.get(file_type, '')
                     for file_type in ('data', 'raw_path', 'response', 'list', 'model')}
            # If a list has already been loaded, copy it instead of reloading.
            load_raw = None
            if files['list']:
                if files['list'] in list_files.keys():
                    load_raw = self.stored_datasets[list_files[files['list']]].raw_data
                else:
                    load_raw = files['list']
                    list_files.update({files['list']: dname})
            dataset = data_structures.Dataset(listfile=load_raw,
                                              datafile=files['data'],
                                              responsefile=files['response'],
                                              datpath=files['raw_path'],
                                              modelfile=files['model'],
                                              edi_locs_from=edi_locs_from)
            azis = []
            message = 'Inconsistent azimuths found in data set {}.\n'.format(dname)
            if dataset.raw_data.sites:
                azis.append(dataset.raw_data.azimuth)
                message += 'Raw Data: {}, '.format(dataset.raw_data.azimuth)
            if dataset.data.sites:
                azis.append(dataset.data.azimuth)
                message += 'Inversion Data: {}, '.format(dataset.data.azimuth)
            if dataset.response.sites:
                azis.append(dataset.response.azimuth)
                message += 'Response: {}'.format(dataset.response.azimuth)
            if dataset.raw_data.original_azimuth is False:
                message += '\nAzimuths not consistent in raw data (varies by EDI). Data has been rotated to 0 degrees'
            if len(set(azis)) > 1 or dataset.raw_data.original_azimuth is False:
                QtWidgets.QMessageBox.warning(self, 'Failed azimuth check', message)
            if ii == 0:
                self.stored_datasets = {dname: dataset}
                self.dataset = dataset
                self.current_dataset = dname
            else:
                self.stored_datasets.update({dname: dataset})
        self.site_names = self.dataset.data.site_names[:6]
        self.ptActionGroup = QtWidgets.QActionGroup(self.menuPhase_Tensor_Units)
        self.update_error_floor_table()
        self.setup_widgets()
        self.init_dpm()
        self.update_error_tree()
        self.addmpl(self.dpm.fig)
        self.dpm.plot_data()
        self.expand_tree_nodes(to_expand=self.site_names, expand=True)
        # Connect the error tree after so it doesn't run during it's init
        self.error_tree.itemChanged.connect(self.post_edit_error)
        # self.update_comp_list()
        self.update_comp_table()
        if self.dataset.rms:
            self.init_rms_tables()
        self.stored_key_presses = []
        self.map_view = MapMain(dataset=self.dataset,
                                active_sites=self.site_names,
                                sites=self.dataset.data.site_names)
        self.modeling_window = None
        self.stacked_data_window = None
        self.synthetic_window = None

        self.set_nparam_labels()

    @property
    def stored_sites(self):
        return self.dataset.removed_sites

    def launch_1D_window(self):
        if not self.modeling_window:
            # periods = self.dataset.data.periods
            self.modeling_window = Modeling1D(dataset=self.dataset)
            self.toggle1DResponse.setEnabled(True)
            self.toggle1DResponse.clicked.connect(self.plot_1D_response)
            self.dpm.site1D = self.modeling_window.synthetic_window.site
            self.dpm.sites.update({'1d': [self.dpm.site1D] * len(self.dpm.sites['data'])})
            self.modeling_window.synthetic_window.updated.connect(self.update_1D_response)

            self.stacked_data_window = self.modeling_window.data_window
            self.synthetic_window = self.modeling_window.synthetic_window
        self.modeling_window.show()
    def update_1D_response(self):
        """Push the 1-D modelling window's synthetic site to the stacked
        data window and, if the ``1d`` overlay is on, to the plot."""
        if self.stacked_data_window:
            self.stacked_data_window.synthetic_response = self.synthetic_window.site
            if self.stacked_data_window.checkResponse.checkState():
                self.stacked_data_window.plot_data()
        if self.dpm.toggles['1d']:
            self.update_dpm()

    def plot_1D_response(self, event):
        """Toggle the 1-D synthetic-response overlay (``toggle1DResponse``
        checkbox)."""
        if self.synthetic_window.Z is not []:
            self.dpm.toggles['1d'] = event
            self.update_dpm()
        else:
            self.toggle1DResponse.setCheckState(0)

    def plot_smoothed_data(self, event):
        """Toggle the smoothed-data overlay, if smoothed data exists."""
        if self.dataset.smoothed_data:
            print(['Setting toggle to {}'.format(event)])
            self.dpm.toggles['smoothed_data'] = event
            self.update_dpm()

    def init_rms_tables(self):
        """Recompute RMS and (re)populate the station and period RMS
        tables: rows per site / period, columns ``Total`` + each
        component."""
        self.dataset.rms = self.dataset.calculate_RMS()
        ordered_comps = [comp for comp in self.dataset.data.ACCEPTED_COMPONENTS
                         if comp in self.dataset.data.components]
        header = ['Total'] + ordered_comps
        periods = ['Total'] + list(self.dataset.data.periods)
        self.stationRMS.setRowCount(self.dataset.data.NS)
        self.stationRMS.setColumnCount(self.dataset.data.NR + 1)
        self.periodRMS.setRowCount(self.dataset.data.NP + 1)
        self.periodRMS.setColumnCount(self.dataset.data.NR + 1)
        for ii, label in enumerate(header):
            self.stationRMS.setHorizontalHeaderItem(ii, QtWidgets.QTableWidgetItem(label))
            self.periodRMS.setHorizontalHeaderItem(ii, QtWidgets.QTableWidgetItem(label))
            for jj, site in enumerate(self.dataset.data.site_names):
                if ii == 0:
                    self.stationRMS.setVerticalHeaderItem(jj, QtWidgets.QTableWidgetItem(site))
                # node = QtWidgets.QTableWidgetItem(str(self.dataset.rms['Station'][site][label])[:4])
                rms = self.dataset.rms['Station'][site][label]
                node = QtWidgets.QTableWidgetItem('--' if rms is np.ma.masked else '{:5.2f}'.format(rms))
                node.setFlags(QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable)
                self.stationRMS.setItem(jj, ii, node)
            for jj, period in enumerate(periods):
                if jj > 0:
                    if period < 1:
                        period = utils.truncate(- 1 / period)
                    period = str(period)
                if ii == 0:
                    self.periodRMS.setVerticalHeaderItem(jj, QtWidgets.QTableWidgetItem(str(period)))
                if jj == 0:
                    node = QtWidgets.QTableWidgetItem('{:5.2f}'.format(self.dataset.rms['Component'][label]))
                    node.setFlags(QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable)
                    self.periodRMS.setItem(jj, ii, QtWidgets.QTableWidgetItem(node))
                else:
                    node = QtWidgets.QTableWidgetItem('{:5.2f}'.format(self.dataset.rms['Period'][label][jj - 1]))
                    node.setFlags(QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable)
                    self.periodRMS.setItem(jj, ii, QtWidgets.QTableWidgetItem(node))
        for ii in range(len(header)):
            self.stationRMS.horizontalHeader().setSectionResizeMode(ii,
                                                                    QtWidgets.QHeaderView.ResizeToContents)
            self.periodRMS.horizontalHeader().setSectionResizeMode(ii,
                                                                   QtWidgets.QHeaderView.ResizeToContents)

    def update_rms_info(self):
        """Placeholder (does nothing yet)."""
        pass

    def set_nparam_labels(self):
        """Refresh the "Periods: N / Sites: N" labels on both panels."""
        self.label_NP.setText('Periods: ' + str(self.dataset.data.NP))
        self.label_NS.setText('Sites: ' + str(self.dataset.data.NS))
        self.label_NP_2.setText('Periods: ' + str(self.dataset.data.NP))
        self.label_NS_2.setText('Sites: ' + str(self.dataset.data.NS))

    @property
    def site_names(self):
        """list of str: The sites currently plotted (also the subplot
        count)."""
        return self._site_names

    @site_names.setter
    def site_names(self, names):
        self._site_names = names

    def update_error_floor_table(self):
        """Build the 5-row error-floor table (diagonal / off-diagonal
        impedance, tipper, rho, phase) from ``data.error_floors``."""
        self.errorFloorTable.setSizeAdjustPolicy(QtWidgets.QAbstractScrollArea.AdjustToContents)
        horizontal_headers = ['Error Floor']
        vertical_headers = ['Diagonal Impedance', 'Off-Diagonal Impedance', 'Tipper', 'Rho', 'Phase']
        self.errorFloorTable.setColumnCount(len(horizontal_headers))
        self.errorFloorTable.setRowCount(len(vertical_headers))
        for ii, label in enumerate(horizontal_headers):
            self.errorFloorTable.setHorizontalHeaderItem(ii, QtWidgets.QTableWidgetItem(label))
        for ii, label in enumerate(vertical_headers):
            self.errorFloorTable.setVerticalHeaderItem(ii, QtWidgets.QTableWidgetItem(label))
        for col, dtype in enumerate(vertical_headers):
            node = QtWidgets.QTableWidgetItem(str(self.dataset.data.error_floors[dtype]))
            node.setFlags(QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable | QtCore.Qt.ItemIsEditable)
            self.errorFloorTable.setItem(1, col - 1, node)
        for ii in range(len(horizontal_headers)):
            self.errorFloorTable.horizontalHeader().setSectionResizeMode(ii,
                                                                         QtWidgets.QHeaderView.ResizeToContents)
        for ii in range(len(vertical_headers)):
            self.errorFloorTable.verticalHeader().setSectionResizeMode(ii,
                                                                       QtWidgets.QHeaderView.ResizeToContents)
        self.errorFloorTable.resizeColumnsToContents()
        self.errorFloorTable.resizeRowsToContents()

    def update_comp_table(self):
        """Populate the component table from the dataset's available
        components, grouped into Impedance / Tipper / Rho / Phase /
        Bostick / phase-tensor columns (with the derived Det / AAV / GAV /
        SSQ rows once all four impedance components are present)."""
        ordered_comps = [comp for comp in self.dataset.data.ACCEPTED_COMPONENTS
                         if comp in self.dataset.data.components]
        c = 0
        possible_comps = ('Impedance', 'Tipper', 'Rho', 'Phase', 'Bostick', 'PhsTensor')
        all_comps = {'Impedance': [],
                     'Rho': [],
                     'Tipper': [],
                     'Phase': [],
                     'Bostick': [],
                     'PhsTensor': []}
        if 'TZXR' in ordered_comps:
            all_comps.update({'Tipper': [comp for comp in ordered_comps if comp[0].upper() == 'T']})
            ordered_comps.remove('TZXR')
            ordered_comps.remove('TZXI')
            ordered_comps.remove('TZYR')
            ordered_comps.remove('TZYI')
        if 'PTXX' in ordered_comps:
            all_comps.update({'PhsTensor': [comp for comp in ordered_comps if comp[0].upper() == 'P']})
            all_comps['PhsTensor'] += ['Phi_max', 'Phi_min', 'Beta', 'Azimuth']
            ordered_comps.remove('PTXX')
            ordered_comps.remove('PTXY')
            ordered_comps.remove('PTYX')
            ordered_comps.remove('PTYY')
        if 'ZXXR' in ordered_comps:
            all_comps['Impedance'].append('ZXXR')
            all_comps['Impedance'].append('ZXXI')
            all_comps['Rho'].append('RhoXX')
            all_comps['Phase'].append('PhaXX')
            all_comps['Bostick'].append('BostXX')
            c += 1
        if 'ZXYR' in ordered_comps:
            all_comps['Impedance'].append('ZXYR')
            all_comps['Impedance'].append('ZXYI')
            all_comps['Rho'].append('RhoXY')
            all_comps['Phase'].append('PhaXY')
            all_comps['Bostick'].append('BostXY')
            c += 1
        if 'ZYXR' in ordered_comps:
            all_comps['Impedance'].append('ZYXR')
            all_comps['Impedance'].append('ZYXI')
            all_comps['Rho'].append('RhoYX')
            all_comps['Phase'].append('PhaYX')
            all_comps['Bostick'].append('BostYX')
            c += 1
        if 'ZYYR' in ordered_comps:
            all_comps['Impedance'].append('ZYYR')
            all_comps['Impedance'].append('ZYYI')
            all_comps['Rho'].append('RhoYY')
            all_comps['Phase'].append('PhaYY')
            all_comps['Bostick'].append('BostYY')
            c += 1
        if c == 4:
            all_comps['Rho'].append('RhoDet')
            all_comps['Rho'].append('RhoAAV')
            all_comps['Rho'].append('RhoGAV')
            all_comps['Rho'].append('RhoSSQ')
            all_comps['Phase'].append('PhaDet')
            all_comps['Phase'].append('PhaAAV')
            all_comps['Phase'].append('PhaGAV')
            all_comps['Phase'].append('PhaSSQ')
            all_comps['Bostick'].append('BostDet')
            all_comps['Bostick'].append('BostAAV')
            all_comps['Bostick'].append('BostGAV')
            all_comps['Bostick'].append('BostSSQ')
            if not all_comps['PhsTensor']:  # If it hasn't already been added...
                all_comps['PhsTensor'].append('PTXX')
                all_comps['PhsTensor'].append('PTXY')
                all_comps['PhsTensor'].append('PTYX')
                all_comps['PhsTensor'].append('PTYY')
                all_comps['PhsTensor'].append('Phi_max')
                all_comps['PhsTensor'].append('Phi_min')
                all_comps['PhsTensor'].append('Beta')
                all_comps['PhsTensor'].append('Azimuth')
        if 'PTXX' in all_comps['PhsTensor']:
            self.calculatePtErrors.clicked.connect(self.calculate_PT_errors)
        else:
            self.calculatePtErrors.setEnabled(False)
        # If none of the Impedance if's above triggered, remove all the associated headers
        # Will have to change this if we ever do Rho / Phase inversion
        # header = ['Impedance', 'Rho', 'Phase', 'Bostick', 'PhsTensor']
        header = [comp for comp in possible_comps if all_comps[comp]]
        tmp = {comp: val for comp, val in all_comps.items() if val}  # Delete empties
        all_comps = tmp
        # if 'Tipper' in all_comps.keys():
        #     header.insert(1, 'Tipper')
        self.comp_table.setColumnCount(len(header))
        max_len = max([len(comp) for comp in all_comps.values()])
        self.comp_table.setRowCount(max_len)
        for ii, label in enumerate(header):
            self.comp_table.setHorizontalHeaderItem(ii, QtWidgets.QTableWidgetItem(label))
        for col, dtype in enumerate(header):
            for row, comp in enumerate(all_comps[dtype]):
                node = QtWidgets.QTableWidgetItem(all_comps[dtype][row])
                node.setFlags(QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable)
                self.comp_table.setItem(row, col, node)
        for ii in range(len(header)):
            self.comp_table.horizontalHeader().setSectionResizeMode(ii,
                                                                    QtWidgets.QHeaderView.ResizeToContents)
        for ii in range(max_len):
            self.comp_table.verticalHeader().setSectionResizeMode(ii,
                                                                  QtWidgets.QHeaderView.ResizeToContents)
        # This will take away the scroll bar and make sure the table expands to contents
        # It also makes the dock bigger than it needs to be, so I've disabled it.
        # self.comp_table.setSizeAdjustPolicy(QtWidgets.QAbstractScrollArea.AdjustToContents)


    def update_comp_list(self):
        """Populate the ``comp_list`` widget.

        Superseded by :meth:`update_comp_table`; neither this method nor
        :meth:`list_click` is wired up any more (the connections in
        ``__init__`` / :meth:`setup_widgets` are commented out).
        """
        ordered_comps = [comp for comp in self.dataset.data.ACCEPTED_COMPONENTS
                         if comp in self.dataset.data.components]
        c = 0
        if 'ZXXR' in ordered_comps:
            ordered_comps.append('RhoXX')
            ordered_comps.append('PhaXX')
            c += 1
        if 'ZXYR' in ordered_comps:
            ordered_comps.append('RhoXY')
            ordered_comps.append('PhaXY')
            c += 1
        if 'ZYYR' in ordered_comps:
            ordered_comps.append('RhoYY')
            ordered_comps.append('PhaYY')
            c += 1
        if 'ZYXR' in ordered_comps:
            ordered_comps.append('RhoYX')
            ordered_comps.append('PhaYX')
            c += 1
        if c == 4:
            ordered_comps.append('RhoDet')
            ordered_comps.append('PhaDet')
            if 'PTXX' not in ordered_comps:
                ordered_comps.append('PTXX')
                ordered_comps.append('PTXY')
                ordered_comps.append('PTYX')
                ordered_comps.append('PTYY')

        self.comp_list.addItems(ordered_comps)
        labels = [self.comp_list.item(x) for x in range(self.comp_list.count())]
        labels = next(label for label in labels if label.text() in self.dpm.components)
        self.comp_list.setItemSelected(labels, True)

    def comp_table_click(self):
        """Component-table selection handler: reject a selection that
        mixes components of different units (impedance vs rho vs phase
        ...), otherwise set ``dpm.components`` and redraw."""
        comps = [x.text() for x in self.comp_table.selectedItems()]
        if not all([x[0] == comps[0][0] for x in comps]):
            QtWidgets.QMessageBox.question(self, 'Message',
                                           'Can\'t mix components with different units',
                                           QtWidgets.QMessageBox.Ok)
            comps = self.dpm.components
            items = self.comp_table.selectedItems()
            self.comp_table.itemSelectionChanged.disconnect(self.comp_table_click)
            for item in items:
                if item.text() not in comps:
                    # print(item.text())
                    self.comp_table.setCurrentItem(item, QtCore.QItemSelectionModel.Deselect)
            self.comp_table.itemSelectionChanged.connect(self.comp_table_click)
            return
        else:
            self.dpm.components = comps
            self.update_dpm(updated_sites=self.dpm.site_names,
                            updated_comps=self.dpm.components)

    def list_click(self):
        """``comp_list`` selection handler: the list-widget counterpart
        of :meth:`comp_table_click`.  Not currently wired up (see
        :meth:`update_comp_list`)."""
        comps = [x.text() for x in self.comp_list.selectedItems()]
        if not all([x[0] == comps[0][0] for x in comps]):
            QtWidgets.QMessageBox.question(self, 'Message',
                                           'Can\'t mix components with different units',
                                           QtWidgets.QMessageBox.Ok)
            comps = self.dpm.components
            for ii in range(self.comp_list.count()):
                item = self.comp_list.item(ii)
                if item.text() in comps:
                    self.comp_list.setItemSelected(item, True)
                else:
                    self.comp_list.setItemSelected(item, False)
            return
        else:
            self.dpm.components = comps
            self.update_dpm(updated_sites=self.dpm.site_names,
                            updated_comps=self.dpm.components)

    def calculate_PT_errors(self):
        """Recompute phase-tensor errors by Monte-Carlo with the number
        of realizations from the ``nPtRealizations`` spin box, then
        redraw."""
        n_realizations = self.nPtRealizations.value()
        self.dataset.data.calculate_PT_errors(n_realizations)
        self.update_dpm()

    @property
    def dTypes(self):
        """list of str: The data types whose toggle checkbox is on
        (``'raw_data'`` / ``'data'`` / ``'response'`` /
        ``'smoothed_data'``)."""
        return list(filter(None,
                           ['raw_data' * bool(self.toggleRaw.checkState()),
                            'data' * bool(self.toggleData.checkState()),
                            'response' * bool(self.toggleResponse.checkState()),
                            'smoothed_data' * bool(self.toggleSmoothedData.checkState())]))

    def init_dpm(self):
        """Create the :class:`~gateway_mt.gplot.DataPlotManager`, load the
        initial sites / data types, and set the period scaling from the
        menu."""
        self.dpm = gplot.DataPlotManager(fig=self.fig)
        self.dpm.sites = self.dataset.get_sites(site_names=self.site_names,
                                                dTypes=self.dTypes)
        self.dpm.sites.update({'1d': []})
        self.dpm.sites.update({'smoothed_data': []})
        if self.actionSqrtScaling.isChecked():
            self.dpm.scale = 'sqrt(periods)'
        elif self.actionLogScaling.isChecked():
            self.dpm.scale = 'log10'
        if 'ZXYR' not in self.dataset.data.components:
            self.dpm.components = [self.dataset.data.components[0]]

    def setup_widgets(self):
        """Wire every button / combo / menu action to its handler and set
        the initial widget states from the loaded dataset (data-type
        toggles, azimuth, site list, inversion-type group, error-plot
        checkboxes, phase-tensor units, Z scaling, ...)."""
        self.selectPoints.clicked.connect(self.select_points)
        self.selectFlagged.clicked.connect(self.select_flagged_data)
        self.select_points_state = False
        # self.error_table.itemChanged.connect(self.change_errmap)
        self.error_tree.itemDoubleClicked.connect(self.edit_error_tree)
        self.BackButton.clicked.connect(self.Back)
        self.ForwardButton.clicked.connect(self.Forward)
        # self.WriteDataButton.clicked.connect(self.WriteData)
        # self.comp_list.itemSelectionChanged.connect(self.list_click)
        self.comp_table.itemSelectionChanged.connect(self.comp_table_click)
        self.errorFloorTable.cellChanged.connect(self.error_floor_changed)
        self.toggleRaw.clicked.connect(self.toggle_raw)
        self.toggleData.clicked.connect(self.toggle_data)
        self.toggleResponse.clicked.connect(self.toggle_response)
        # self.scalingBox.currentIndexChanged.connect(self.change_scaling)
        self.DEBUG_BUTTON.clicked.connect(self.DEBUG_METHOD)
        self.printPeriods.clicked.connect(self.print_periods)
        self.toggleRaw.setCheckState(bool(self.dataset.raw_data.sites) * 2)
        self.toggleData.setCheckState(bool(self.dataset.data.sites) * 2)
        self.toggleResponse.setCheckState(bool(self.dataset.response.sites) * 2)
        self.azimuthEdit.setValue(int(self.dataset.azimuth % 360))
        self.azimuthEdit.valueChanged.connect(self.set_azimuth)
        self.removeSites.clicked.connect(self.remove_sites)
        self.addSites.clicked.connect(self.add_sites)
        self.recalculateRMS.clicked.connect(self.init_rms_tables)
        if not(self.toggleResponse.checkState() and self.toggleData.checkState()):
            self.recalculateRMS.setEnabled(False)
        if len(self.stored_datasets) > 1:
            self.removeSites.setEnabled(False)
            self.addSites.setEnabled(False)
        self.currentDataset.addItems([dsets for dsets in self.stored_datasets.keys()])
        self.currentDataset.currentIndexChanged.connect(self.change_dataset)
        self.siteList.addItems(self.dataset.data.site_names)
        self.numSubplots.setValue((len(self.site_names)))
        self.numSubplots.valueChanged.connect(self.num_subplots)
        # self.dataErrRadio.toggled.connect(self.dummy_update_dpm)
        # self.usedErrRadio.toggled.connect(self.dummy_update_dpm)
        # self.noErrRadio.toggled.connect(self.dummy_update_dpm)
        self.refreshErrorTree.clicked.connect(self.update_error_tree)
        self.resetErrors.clicked.connect(self.reset_errors)
        self.rawErrors.clicked.connect(self.use_raw_errors)
        self.rawErrors.setEnabled(bool(self.dataset.raw_data.sites))
        self.showMap.clicked.connect(self.show_map)
        self.sortSites.addItems(['Default', 'West-East',
                                 'South-North', 'Clustering', 'Selection'])
        self.sortSites.currentIndexChanged.connect(self.sort_sites)
        self.showOutliers.clicked.connect(self.toggle_outliers)
        self.outlierThreshold.editingFinished.connect(self.set_outlier_threshold)
        #  Set up the menu items
        self.actionList_File.triggered.connect(self.write_list)
        # self.actionData_File.triggered.connect(self.WriteData)
        self.actionWriteWSINV3DMT.triggered.connect(self.write_wsinv3dmt)
        self.actionWriteModEM.triggered.connect(self.write_ModEM)
        self.actionWriteGoFEM.triggered.connect(self.write_gofem)
        self.actionWriteFEMTIC.triggered.connect(self.write_femtic)
        self.writeCurrentPlot.triggered.connect(self.write_current_plot)
        self.writeAllPlots.triggered.connect(self.write_all_plots)
        self.actionPhase_Wrap.triggered.connect(self.set_phase_wrap)
        self.regErrors.clicked.connect(self.regulate_errors)
        if self.dataset.raw_data.initialized:
            self.medianSize.setMaximum(min([site.NP for site in self.dataset.raw_data.sites.values()]))
        else:
            self.medianSize.setMaximum(self.dataset.data.NP)
        self.LockAxes.clicked.connect(self.link_axes)
        #  Set up Inversion Type action group
        self.InversionTypeGroup = QtWidgets.QActionGroup(self)
        self.InversionTypeGroup.addAction(self.inv_type1)
        self.InversionTypeGroup.addAction(self.inv_type2)
        self.InversionTypeGroup.addAction(self.inv_type3)
        self.InversionTypeGroup.addAction(self.inv_type4)
        self.InversionTypeGroup.addAction(self.inv_type5)
        self.InversionTypeGroup.addAction(self.inv_type8)
        self.InversionTypeGroup.addAction(self.inv_type9)
        self.InversionTypeGroup.addAction(self.inv_type10)
        # self.AzimuthScrollBar.valueChanged.connect(self.azimuth_scroll)
        #  Set up connect to which errors are plotted
        self.invErrorCheck.stateChanged.connect(self.set_plotted_errors)
        self.rawErrorCheck.stateChanged.connect(self.set_plotted_errors)
        # Set up units for phase tensors
        self.ptActionGroup.addAction(self.actionDegrees)
        self.ptActionGroup.addAction(self.actionUnitless)
        self.ptActionGroup.setExclusive(True)
        self.ptActionGroup.triggered.connect(self.change_pt_units)  
        # Scaling factors for Z
        self.zScaleActionGroup = QtWidgets.QActionGroup(self)
        self.zScaleActionGroup.addAction(self.actionSqrtScaling)
        self.zScaleActionGroup.addAction(self.actionLogScaling)
        self.zScaleActionGroup.setExclusive(True)
        self.zScaleActionGroup.triggered.connect(self.change_scaling)
        # self.actionDegrees.changed.connect(self.dummy_update_dpm)
        # self.actionUnitless.changed.connect(self.dummy_update_dpm)
        # Super hacky axis limits setters. Fix this at some point
        # self.axmin_hack.editingFinished.connect(self.set_axis_bounds)
        # self.axmax_hack.editingFinished.connect(self.set_axis_bounds)
        self.actionRhoLimits.triggered.connect(self.set_rho_limits)
        self.actionPhaseLimits.triggered.connect(self.set_phase_limits)
        self.actionTipperLimits.triggered.connect(self.set_tipper_limits)
        self.actionImpedanceLimits.triggered.connect(self.set_impedance_limits)
        self.actionSkewLimits.triggered.connect(self.set_skew_limits)
        self.actionAzimuthLimits.triggered.connect(self.set_azimuth_limits)
        self.resetDummyErrors.clicked.connect(self.reset_dummy_errors)
        if self.dataset.raw_data.initialized:
            self.periodToleranceFlag.setValue(self.dataset.raw_data.tol * 100)
            self.periodToleranceRemove.setValue(self.dataset.raw_data.remove_tol * 100)
            self.periodToleranceFlag.valueChanged.connect(self.set_period_tolerance)
            self.periodToleranceRemove.valueChanged.connect(self.set_period_tolerance)
        else:
            self.periodToleranceRemove.setEnabled(False)

        self.plotFlaggedData.clicked.connect(self.plot_flagged_data)

        self.actionLaunch1DModeling.triggered.connect(self.launch_1D_window)
        # self.actionLaunchModeler.triggered.connect(self.launch_modeler)
        # self.actionLaunchStackedData.triggered.connect(self.launch_stacked_data)

    def set_plotted_errors(self):
        """Set which data types show error bars (``dpm.which_errors``)
        from the "inversion" / "raw" error checkboxes."""
        self.dpm.which_errors = []
        if self.invErrorCheck.checkState():
            self.dpm.which_errors.append('data')
        if self.rawErrorCheck.checkState():
            self.dpm.which_errors.append('raw_data')
        self.update_dpm()

    def set_period_tolerance(self):
        """Copy the flag / remove period tolerances (%) onto ``raw_data`` (as fractions)."""
        self.dataset.raw_data.tol = self.periodToleranceFlag.value() / 100
        self.dataset.raw_data.remove_tol = self.periodToleranceRemove.value() / 100

    def plot_flagged_data(self):
        """Toggle whether points flagged with ``REMOVE_FLAG`` are still
        drawn."""
        self.dpm.plot_flagged_data = self.plotFlaggedData.isChecked()
        self.update_dpm()

    def reset_dummy_errors(self):
        """Re-check the dummy periods / components against the raw data
        (:meth:`~gateway_mt.data_structures.Dataset.reset_dummy_periods`)
        and rebuild the tree / plot."""
        self.dataset.reset_dummy_periods()
        self.dataset.reset_dummy_components()
        self.update_error_tree()
        self.update_dpm()

    def set_rho_limits(self):
        limits, ret = TwoInputDialog.get_inputs(label_1='Lower Limit', label_2='Upper Limit',
                                     initial_1=str(self.dpm.ax_lim_dict['rho'][0]),
                                     initial_2=str(self.dpm.ax_lim_dict['rho'][1]),
                                     parent=self,
                                     expected=float)
        if ret:
            if ret[0] < ret[1]:
                self.dpm.ax_lim_dict['rho'] = list(ret)
                self.update_dpm()

    def set_phase_limits(self):
        limits, ret = TwoInputDialog.get_inputs(label_1='Lower Limit', label_2='Upper Limit',
                                     initial_1=str(self.dpm.ax_lim_dict['phase'][0]),
                                     initial_2=str(self.dpm.ax_lim_dict['phase'][1]),
                                     parent=self,
                                     expected=float)
        if ret:
            if ret[0] < ret[1]:
                self.dpm.ax_lim_dict['phase'] = list(ret)
                self.update_dpm()

    def set_impedance_limits(self):
        limits, ret = TwoInputDialog.get_inputs(label_1='Lower Limit', label_2='Upper Limit',
                                     initial_1=str(self.dpm.ax_lim_dict['impedance'][0]),
                                     initial_2=str(self.dpm.ax_lim_dict['impedance'][1]),
                                     parent=self,
                                     expected=float)
        if ret:
            if ret[0] < ret[1]:
                self.dpm.ax_lim_dict['impedance'] = list(ret)
                self.update_dpm()

    def set_tipper_limits(self):
        limits, ret = TwoInputDialog.get_inputs(label_1='Lower Limit', label_2='Upper Limit',
                                     initial_1=str(self.dpm.ax_lim_dict['tipper'][0]),
                                     initial_2=str(self.dpm.ax_lim_dict['tipper'][1]),
                                     parent=self,
                                     expected=float)
        if ret:
            if ret[0] < ret[1]:
                self.dpm.ax_lim_dict['tipper'] = list(ret)
                self.update_dpm()

    def set_skew_limits(self):
        limits, ret = TwoInputDialog.get_inputs(label_1='Lower Limit', label_2='Upper Limit',
                                     initial_1=str(self.dpm.ax_lim_dict['skew'][0]),
                                     initial_2=str(self.dpm.ax_lim_dict['skew'][1]),
                                     parent=self,
                                     expected=float)
        if ret:
            if ret[0] < ret[1]:
                self.dpm.ax_lim_dict['skew'] = list(ret)
                self.update_dpm()

    def set_azimuth_limits(self):
        limits, ret = TwoInputDialog.get_inputs(label_1='Lower Limit', label_2='Upper Limit',
                                     initial_1=str(self.dpm.ax_lim_dict['azimuth'][0]),
                                     initial_2=str(self.dpm.ax_lim_dict['azimuth'][1]),
                                     parent=self,
                                     expected=float)
        if ret:
            if ret[0] < ret[1]:
                self.dpm.ax_lim_dict['azimuth'] = list(ret)
                self.update_dpm()

    def change_pt_units(self):
        """Switch phase-tensor components between degrees and unitless,
        redrawing if a phase-tensor component is currently plotted."""
        if self.actionDegrees.isChecked():
            self.dpm.pt_units = 'degrees'
        elif self.actionUnitless.isChecked():
            self.dpm.pt_units = 'unitless'
        if set(self.dpm.components).issubset(set(self.dataset.data.PHASE_TENSOR_COMPONENTS)):
            self.update_dpm()

    def reset_errors(self):
        """Restore every point's used error to its raw value and rebuild
        the tree / plot."""
        self.dataset.data.reset_errors()
        self.update_error_tree()
        self.update_dpm()

    def use_raw_errors(self):
        """Reset every error to the raw data error, raised to the error
        floor, with the error multipliers reset to 1
        (:meth:`~gateway_mt.data_structures.Dataset.reset_to_raw_errors`),
        and rebuild the tree / plot. Sites or components without raw
        errors are left as they were, and listed in a message."""
        try:
            skipped_sites, skipped_components = self.dataset.reset_to_raw_errors()
        except ValueError as e:
            QtWidgets.QMessageBox.warning(self, 'Use Raw Errors', str(e))
            return
        self.update_error_tree()
        self.update_dpm()
        notes = []
        if skipped_sites:
            notes.append('No raw data for {}: errors left as they were.'.format(', '.join(skipped_sites)))
        by_components = {}
        for site, components in skipped_components.items():
            by_components.setdefault(tuple(components), []).append(site)
        for components, sites in by_components.items():
            where = 'any site' if len(sites) == len(self.dataset.data.site_names) else ', '.join(sites)
            notes.append('No raw errors for {} at {}: errors left as they were.'.format(', '.join(components), where))
        if notes:
            QtWidgets.QMessageBox.information(self, 'Use Raw Errors', '\n'.join(notes))

    def error_floor_changed(self, row, column):
        """Error-floor table edit: parse the new value (restore the old
        one on a bad entry), store it in ``data.error_floors`` and
        re-apply the floor."""
        value = self.errorFloorTable.item(row, column).text()
        component = self.errorFloorTable.verticalHeaderItem(row).text()
        try:
            value = float(value)
        except ValueError:
            self.errorFloorTable.setItem(row, column, QtWidgets.QTableWidgetItem(self.dataset.data.error_floors[component]))
        self.dataset.data.error_floors[component] = value
        self.dataset.data.apply_error_floor()
        self.update_dpm()

    def set_phase_wrap(self):
        """Toggle phase wrapping (``dpm.wrap_phase``); redraw if a phase
        component is showing."""
        if self.actionPhase_Wrap.isChecked():
            self.dpm.wrap_phase = 1
        else:
            self.dpm.wrap_phase = 0
        if 'pha' in self.dpm.components[0].lower():
            self.dummy_update_dpm(toggled=True)

    def set_axis_bounds(self):
        """Apply the manual y-limit text boxes (``axmin_hack`` /
        ``axmax_hack``) to every subplot."""
        try:
            self.dpm.min_ylim = float(self.axmin_hack.text())
            self.dpm.max_ylim = float(self.axmax_hack.text())
            for axnum, ii in enumerate(self.site_names):
                self.dpm.set_bounds(Min=0, Max=4, axnum=axnum)
            self.canvas.draw()
        except ValueError:
            return

    def link_axes(self):
        """Toggle shared y-bounds across all subplots (``LockAxes``
        checkbox) and redraw."""
        if self.LockAxes.checkState():
            self.dpm.link_axes_bounds = True
        else:
            self.dpm.link_axes_bounds = False
        self.dpm.redraw_axes()
        self.update_dpm()

    def write_current_plot(self):
        """Save the current figure to a PDF chosen in a file dialog."""
        filename, ret = self.file_dialog.write_file(ext='.pdf')
        if ret:
            file, extention = os.path.splitext(filename)
            if not extention:
                extention = '.pdf'
            self.dpm.fig.savefig(''.join([file, extention]), dpi=self.fig_dpi)

    def write_all_plots(self):
        """Page through every site, ``num_subplots`` at a time, and save
        each page: a multi-page PDF if the chosen extension is
        ``.pdf``, otherwise one numbered file per page.  Restores the
        original site selection afterwards."""
        filename, ret = self.file_dialog.write_file(ext='.pdf')
        if ret:
            file, extention = os.path.splitext(filename)
            if not extention:
                extention = '.pdf'
            extention = extention.lower()
            full_file = ''.join([file, extention])
            num_plots = len(self.site_names)
            NS = self.dataset.data.NS
            original_sites = self.site_names
            for ii in range(0, NS, num_plots):
                fig_number = int((ii / num_plots) + 1)
                print('Saving figure {} of {}'.format(fig_number, int(np.ceil(NS / num_plots))))
                sites = self.dataset.data.site_names[ii: ii + num_plots]
                self.dpm.sites = self.dataset.get_sites(site_names=sites, dTypes='all')
                self.dpm.plot_data()
                if extention == '.pdf':
                    if ii == 0:
                        pp = PdfPages(full_file)
                    self.dpm.fig.savefig(pp, format='pdf', dpi=self.fig_dpi)
                else:
                    self.dpm.fig.savefig(''.join([file, str(fig_number), extention]), dpi=self.fig_dpi)
            if extention == '.pdf':
                pp.close()
            print('Done!')
            self.dpm.sites = self.dataset.get_sites(site_names=original_sites, dTypes='all')

    def regulate_errors(self):
        """Recompute the error maps from the "regulate errors" panel
        (filter width, multiplier, median window, threshold, smooth-by),
        rebuild the tree / plot and enable the smoothed-data overlay."""
        print('Recalculating error maps...')
        fwidth = float(self.width.text())
        mult = float(self.mult.text())
        median_window = int(self.medianSize.text())
        threshold = float(self.threshold.text())
        smooth_by = self.regSmoothBy.currentText().lower()
        self.dataset.regulate_errors(multiplier=mult, fwidth=fwidth, median_window=median_window, threshold=threshold, smooth_by=smooth_by)
        print('Updating error tree...')
        self.update_error_tree()
        print('Done!')
        self.update_dpm()
        self.toggleSmoothedData.setEnabled(True)
        self.toggleSmoothedData.clicked.connect(self.plot_smoothed_data)

    def sort_sites(self, index=None):
        """Re-order the site list.

        ``index`` selects the ``sortSites`` combo entry: Default,
        West-East, South-North, Clustering, or Selection.  For every mode
        except Selection the dataset is sorted, the list refreshed and the
        back / forward / subplot controls enabled.  Selection mode
        disables those and instead lets the user pick sites directly
        (:meth:`plot_selected_sites`).
        """
        if index is None:
            index = self.sortSites.currentIndex()
        sort_type = self.sortSites.itemText(index)
        try:
            self.siteList.itemSelectionChanged.disconnect(self.plot_selected_sites)
        except TypeError:
            pass
        if sort_type != 'Selection':
            self.dataset.sort_sites(self.sortSites.itemText(index))
            self.siteList.clear()
            self.siteList.addItems(self.dataset.data.site_names)
            self.update_map_data()
            self.ForwardButton.setEnabled(True)
            self.BackButton.setEnabled(True)
            self.numSubplots.setEnabled(True)
        else:
            self.ForwardButton.setEnabled(False)
            self.BackButton.setEnabled(False)
            self.removeSites.setEnabled(False)
            self.addSites.setEnabled(False)
            self.numSubplots.setEnabled(False)
            self.siteList.itemSelectionChanged.connect(self.plot_selected_sites)

    def plot_selected_sites(self):
        """Plot exactly the sites highlighted in the site list (Selection
        sort mode): rebuild ``dpm.sites`` for every data type, redraw the
        curves, and sync the error tree, subplot count and map
        annotations."""
        sites_to_add = [site.text() for site in self.siteList.selectedItems()]
        self.collapse_tree_nodes(to_collapse=self.dpm.site_names)
        self.site_names = sites_to_add
        sites = self.dataset.get_sites(site_names=self.site_names, dTypes='all')

        for dType in self.dpm.sites.keys():
            self.dpm.sites[dType] = []
            if self.dataset.has_dType(dType) or dType == '1d':
                for site in sites_to_add:
                    if dType == '1d':
                        self.dpm.sites[dType].append(self.dpm.site1D)
                    else:
                        self.dpm.sites[dType].append(getattr(self.dataset, dType).sites[site])

        self.dpm.plot_data()
        self.dpm.fig.canvas.draw()
        self.update_dpm()

        self.expand_tree_nodes(to_expand=self.site_names, expand=True)
        self.numSubplots.setValue((len(sites_to_add)))
        self.map_view.map.active_sites = self.site_names
        for annotation in self.map_view.map.actors['annotation']:
            del annotation
        self.map_view.map.actors['annotation'] = []
        self.map_view.x_lim = self.map_view.map.window['axes'][0].get_xlim()
        self.map_view.y_lim = self.map_view.map.window['axes'][0].get_ylim()
        self.map_view.map.plot_annotate()
        self.map_view.set_axis_settings()
        self.map_view.canvas.draw()

    def show_map(self):
        """Refresh and raise the :class:`MapMain` window."""
        self.map_view.update_map()
        self.map_view.show()

    def update_map_data(self):
        """Re-seed the map window with the current dataset (periods,
        scroll-bar range, site locations)."""
        self.map_view.periods = self.dataset.data.periods
        self.map_view.PeriodScrollBar.setMaximum(len(self.dataset.data.periods))
        self.map_view.dataset = self.dataset
        self.map_view.init_map(dataset=self.dataset,
                               sites=self.dataset.data.site_names,
                               active_sites=self.site_names)

    def draw_map(self):
        """Draw a minimal site map onto the embedded ``self.map`` figure.

        Predates :class:`MapMain` and is no longer wired to anything.
        """
        if not self.map['fig']:
            self.map['fig'] = Figure()
        if not self.map['canvas']:
            self.map['canvas'] = FigureCanvas(self.map['fig'])
        if not self.map['axis']:
            self.map['axis'] = self.map['fig'].add_subplot(111)
        else:
            self.map['axis'].clear()
        sites = []
        for index in range(self.siteList.count()):
            sites.append(self.siteList.item(index).text())
        # locs, _ = utils.center_locs(self.dataset.data.get_locs(site_list=sites))
        # clocs, _ = utils.center_locs(self.dataset.data.get_locs(site_list=self.site_names))
        locs = self.dataset.data.get_locs(site_list=sites, azi=self.dataset.data.azimuth)
        clocs = self.dataset.data.get_locs(site_list=self.site_names, azi=self.dataset.data.azimuth)
        # ymesh, Ny = utils.generate_mesh(site_locs=locs[:, 1], min_x=self.yMeshMin.value(), DEBUG=False)
        # xmesh, Nx = utils.generate_mesh(site_locs=locs[:, 0], min_x=self.xMeshMin.value(), DEBUG=False)
        # y, x = np.meshgrid(ymesh, xmesh)
        # c = np.ones_like(x)
        # self.map['axis'].pcolor(y, x, c, facecolor='none', edgecolor='k')
        self.map['plots']['all'] = self.map['axis'].plot(locs[:, 1], locs[:, 0], 'k+')
        self.map['plots']['highlight'] = self.map['axis'].plot(clocs[:, 1], clocs[:, 0], 'ro')
        for ii, (ix, iy) in enumerate(clocs):
            self.map['axis'].annotate(self.site_names[ii], xy=(iy, ix))
        self.map['canvas'].draw()

    def dummy_update_dpm(self, toggled=True):
        """:meth:`update_dpm` wrapper for signals that pass a bool; does
        nothing when ``toggled`` is false."""
        if toggled:
            self.update_dpm(updated_sites=None, updated_comps=None, remove_sites=None)

    def set_data_toggles(self):
        """Uncheck (and disable in ``dpm.toggles``) any of raw / data /
        response that the current dataset does not have."""
        if not self.dataset.has_dType('raw_data'):
            self.toggleRaw.setCheckState(0)
            self.dpm.toggles['raw_data'] = False
        if not self.dataset.has_dType('data'):
            self.toggleData.setCheckState(0)
            self.dpm.toggles['data'] = False
        if not self.dataset.has_dType('response'):
            self.toggleResponse.setCheckState(0)
            self.dpm.toggles['response'] = False

    def change_dataset(self, index):
        """Switch the active dataset to the one selected in the
        ``currentDataset`` combo, re-seeding the map, data-type toggles,
        site sort, error tree and plot (keeping the same site selection
        where the names still exist)."""
        dset = self.currentDataset.itemText(index)
        self.current_dataset = dset
        self.dataset = self.stored_datasets[dset]
        if self.dataset.data.sites and self.dataset.response.sites:
            self.recalculateRMS.setEnabled(True)
        else:
            self.recalculateRMS.setEnabled(False)
        # Try to keep the same selection if possible
        if (self.sortSites.currentText() == 'Selection' and set(self.site_names).issubset(set(self.dataset.data.site_names))):
            shift_sites = False
        else:
            self.site_names = self.shift_site_names(shift=0)
            shift_sites = True
        self.map_view.init_map(dataset=self.dataset,
                               sites=self.dataset.data.site_names,
                               active_sites=self.site_names)
        self.set_data_toggles()
        self.sort_sites()
        self.rmSitesList.clear()
        self.rmSitesList.addItems(list(self.dataset.removed_sites))
        self.update_error_tree()
        # Call if using different sites, otherwise just plot the new data
        if shift_sites:
            self.back_or_forward_button(shift=0)
        else:
            # This will replace the site data with that from the new dataset (same site names though)
            self.dpm.replace_sites(sites_in=self.dataset.get_sites(site_names=self.site_names, dTypes='all'),
                                   sites_out=self.site_names)
            self.update_dpm()
        self.expand_tree_nodes(to_expand=self.site_names, expand=True)
        self.map_view.update_map()
        self.set_nparam_labels()
        # if self.dataset.rms:
            # self.init_rms_tables()
        # else:
            # self.init_rms_tables()
        # self.error_tree.itemChanged.connect(self.post_edit_error)

    def num_subplots(self):
        """Grow or shrink the plotted-site set to match the
        ``numSubplots`` spin box, appending the next unplotted sites or
        dropping from the end, then redraw."""
        numplots = self.numSubplots.value()
        if not numplots:
            self.numSubplots.setValue(self.dpm.num_sites)
            return
        current_num = self.dpm.num_sites
        if numplots != current_num:
            num_to_add = numplots - current_num
            if num_to_add > 0:
                for dType in self.dpm.sites.keys():
                    if self.dataset.has_dType(dType) or dType == '1d':
                        # tmp_sites = self.site_names
                        sites_to_add = [site for site in self.dataset.data.site_names
                                        if site not in self.site_names][:num_to_add]
                        for site in sites_to_add:
                            if dType == '1d':
                                self.dpm.sites[dType].append(self.dpm.site1D)
                            else:
                                self.dpm.sites[dType].append(getattr(self.dataset, dType).sites[site])
                        # for ii in range(num_to_add):
                        #     site_name = next(site for site in self.dataset.data.site_names
                        #                      if site not in tmp_sites)
                        #     tmp_sites.append(site_name)
                        #     self.dpm.sites[dType].append(getattr(self.dataset, dType).sites[site_name])
            else:
                for dType in self.dpm.sites.keys():
                    if self.dpm.sites[dType]:
                        for ii in range(abs(num_to_add)):
                            self.dpm.sites[dType].pop(-1)
            self.site_names = self.dpm.site_names
            # self.dpm.draw_all()
            self.dpm.plot_data()
            self.dpm.fig.canvas.draw()
            self.update_dpm()

    def remove_sites(self):
        """Move the sites selected in ``siteList`` to the removed list.

        The dataset keeps their data (:attr:`stored_sites`), so
        :meth:`add_sites` can restore them. Any that were on screen are
        replaced (see :func:`replacement_sites`). If there aren't enough
        sites left to replace them all, the extra subplots are dropped.
        Then the map and labels refresh.
        """
        site_names = []
        min_row = np.inf
        for site in self.siteList.selectedItems():
            min_row = min(min_row, self.siteList.row(site))
            site_names.append(site.text())
            self.rmSitesList.addItem(self.siteList.takeItem(self.siteList.row(site)))
        min_row = max(min_row - 1, 0)
        self.siteList.scrollToItem(self.siteList.item(min_row), hint=1)
        self.dataset.remove_sites(sites=site_names)
        intersect = [name for name in self.dpm.site_names if name in site_names]
        if intersect:
            new_sites = replacement_sites(self.dataset.data.site_names, self.dpm.site_names, len(intersect))
            if new_sites:
                nsites = self.dataset.get_sites(site_names=new_sites, dTypes='all')
                self.dpm.replace_sites(sites_out=intersect[:len(new_sites)], sites_in=nsites)
            leftover = intersect[len(new_sites):]
            if leftover:
                keep = [ii for ii, name in enumerate(self.dpm.site_names) if name not in leftover]
                for dType, sites in self.dpm.sites.items():
                    if sites:
                        self.dpm.sites[dType] = [sites[ii] for ii in keep]
                self.dpm.plot_data()
                self.numSubplots.setValue(self.dpm.num_sites)
            self.site_names = self.dpm.site_names
            self.dpm.fig.canvas.draw()
            self.expand_tree_nodes(to_expand=self.site_names, expand=True)
        # Sites were removed, the map should be updated
        self.map_view.init_map(dataset=self.dataset,
                               sites=self.dataset.data.site_names,
                               active_sites=self.site_names)
        # self.map_view.map.site_names = self.dataset.site_names
        # self.map_view.map.active_sites = self.site_names
        # self.map_view.map.set_locations()
        self.map_view.update_map()
        # Also update the label
        self.set_nparam_labels()

    def add_sites(self):
        """Restore the sites selected in the removed list back into the
        dataset (from :attr:`stored_sites`) and refresh the map / labels.

        Not optimised: adding many sites at once can be slow.
        """
        site_names = []
        for site in self.rmSitesList.selectedItems():
            site_names.append(site.text())
            self.siteList.addItem(self.rmSitesList.takeItem(self.rmSitesList.row(site)))
        self.dataset.restore_sites(site_names)
        self.map_view.init_map(dataset=self.dataset,
                               sites=self.dataset.data.site_names,
                               active_sites=self.site_names)
        # self.map_view.map.site_names = self.dataset.site_names
        # self.map_view.map.active_sites = self.site_names
        # self.map_view.map.set_locations()
        self.map_view.update_map()
        self.set_nparam_labels()

    def print_periods(self):
        """Dump the raw-data period table (period, log10, % of sites,
        whether it is in the inversion data, freqset index) into the
        info box."""
        lines = []
        periods = list(self.dataset.raw_data.narrow_periods.keys())
        periods.sort()
        pretty_periods = [(per, self.dataset.raw_data.narrow_periods[per]) for
                          per in periods]
        lines.append('{:>21} {:>15} {:>15}'.format('Period', 'Log(Period)', 'Perc'))
        lines.append('-' * 56)
        for t in pretty_periods:
            k, v = t
            log_k = np.log10(k)
            if k in utils.truncate(self.dataset.data.periods):
                yn = '*'
            else:
                yn = ''
            if k < 1:
                k = -1 / k
            if self.dataset.freqset:
                cp = utils.closest_periods(self.dataset.freqset, [k])[0]
                idx = self.dataset.freqset.index(cp) + 1
            else:
                idx = ''
            lines.append('{:>2} {:>2} {:15.5} {:15.5} {:15.5} {:<2}'.format(yn, idx, k, log_k, v, yn))
        self.debugInfo.setText('\n'.join(lines))
        # for t in self.dataset.data.periods:
        #     if t < 1:
        #         t = -1 / t
        #     print('{}\n'.format(utils.truncate(t)))

    def DEBUG_METHOD(self):
        """Developer scratch method wired to ``DEBUG_BUTTON``."""
        print((self.dataset.data.sites[
              self.dataset.data.site_names[0]].used_error['ZXYR']))

    def azimuth_scroll(self, val):
        """Nudge the azimuth by 1 degree via the scroll bar and re-rotate."""
        current_val = float(self.azimuthEdit.text())
        if val < self.AzimuthScrollBar.value():
            new_val = (current_val - 1) % 359
        else:
            new_val = (current_val + 1) % 359
        self.AzimuthScrollBar.setValue(new_val)
        self.azimuthEdit.setText(str(new_val))
        self.set_azimuth()

    def set_azimuth(self, azi):
        """Rotate every data type to ``azi`` degrees and refresh the plot
        and map (no-op if the dataset is already at that azimuth)."""
        if azi != self.dataset.azimuth:
            azi = azi % 360
            self.dataset.rotate_sites(azi=azi)
            self.update_dpm()
            self.map_view.init_map(dataset=self.dataset,
                                   sites=self.dataset.data.site_names,
                                   active_sites=self.site_names)
            self.azimuthEdit.setValue(azi)
            self.map_view.update_map()

    def change_scaling(self, index):
        """Set the period scaling (sqrt vs log10) from the menu group and
        redraw, refreshing the leftmost-column y-labels."""
        if self.actionSqrtScaling.isChecked():
            self.dpm.scale = 'sqrt(periods)'
        elif self.actionLogScaling.isChecked():
            self.dpm.scale = 'log10'
        self.update_dpm()
        for axnum, site_name in enumerate(self.site_names):
            cols = self.dpm.tiling[1]
            if axnum % cols == 0:
                self.dpm.set_labels(axnum, site_name)

    def set_outlier_threshold(self):
        """Push the outlier-threshold spin box to ``dpm.outlier_thresh``;
        redraw only if outliers are currently hidden."""
        self.dpm.outlier_thresh = self.outlierThreshold.value()
        if not self.dpm.show_outliers:
            self.debugInfo.setText('New thresh: {}'.format(self.dpm.outlier_thresh))
            self.update_dpm()

    def toggle_outliers(self, event):
        """Show / hide outliers in the y-limit calculation."""
        self.dpm.show_outliers = event
        self.update_dpm()

    def toggle_raw(self, event):
        """Show / hide the raw-data curves, keeping at least one data type
        on.  :meth:`toggle_data` / :meth:`toggle_response` are the
        mirror handlers."""
        if self.dataset.raw_data.sites:
            if any([self.toggleRaw.checkState(),
                    self.toggleData.checkState(),
                    self.toggleResponse.checkState()]):
                self.dpm.toggles['raw_data'] = event
                self.update_dpm()
            else:
                self.toggleRaw.setCheckState(2)
        else:
            self.toggleRaw.setCheckState(0)

    def toggle_data(self, event):
        if self.dataset.data.sites:
            if any([self.toggleRaw.checkState(),
                    self.toggleData.checkState(),
                    self.toggleResponse.checkState()]):
                self.dpm.toggles['data'] = event
                self.update_dpm()
            else:
                self.toggleData.setCheckState(2)
        else:
            self.toggleData.setCheckState(0)

    def toggle_response(self, event):
        if self.dataset.response.sites:
            if any([self.toggleRaw.checkState(),
                    self.toggleData.checkState(),
                    self.toggleResponse.checkState()]):
                self.dpm.toggles['response'] = event
                self.update_dpm()
            else:
                self.toggleResponse.setCheckState(2)
        else:
            self.toggleResponse.setCheckState(0)

    def write_wsinv3dmt(self):
        """File-menu action: write the dataset as WSINV3DMT."""
        self.write_data(file_format='WSINV3DMT')

    def write_ModEM(self):
        """File-menu action: write the dataset as ModEM."""
        self.write_data(file_format='ModEM')

    def write_gofem(self):
        """File-menu action: write the dataset as GoFEM."""
        self.write_data(file_format='gofem')

    def write_femtic(self):
        """File-menu action: write the dataset as a FEMTIC ``observe.dat``.

        FEMTIC needs the stations in the frame of its mesh.  For a mesh built
        with mtinv (or any GoFEM mesh), answer Yes and pick the mesh's
        ``receivers_projected.csv``: positions are matched by site name.
        Otherwise the data's own locations are used.  See
        :func:`gateway_mt.IO.write_femtic`.
        """
        if not self._set_checked_inv_type():
            return
        data = self.dataset.data
        locations = None
        QMB = QtWidgets.QMessageBox
        reply = QMB.question(self, 'FEMTIC station positions',
                             'FEMTIC needs the stations in the frame of its mesh.\n\n'
                             'Take the positions from the mesh\'s receiver file '
                             '(receivers_projected.csv, as written by mtinv)?\n'
                             'No uses the data\'s own locations.',
                             QMB.Yes | QMB.No | QMB.Cancel)
        if reply == QMB.Cancel:
            return
        if reply == QMB.Yes:
            receiver_file, _ = QtWidgets.QFileDialog.getOpenFileName(
                self, 'Mesh receiver file', '', 'Receiver files (*.csv);; All Files (*)')
            if not receiver_file:
                return
            locations = IO.read_receivers(receiver_file)
            missing = [site for site in data.site_names if site not in locations]
            if missing:
                QMB.warning(self, 'FEMTIC',
                            '{} site(s) are not in {}:\n{}'.format(len(missing), receiver_file,
                                                                   ', '.join(missing)))
                return
        outfile, _ = QtWidgets.QFileDialog.getSaveFileName(self, 'Save FEMTIC data', 'observe.dat',
                                                           'FEMTIC data (*.dat);; All Files (*)')
        if not outfile:
            return
        try:
            counts = IO.write_femtic(data, outfile, locations=locations)
        except (ValueError, OSError) as err:
            QMB.warning(self, 'FEMTIC', str(err))
            return
        written = ', '.join('{} {} sites'.format(block, n) for block, n in counts.items())
        QMB.information(self, 'FEMTIC',
                        'Wrote {} ({}).\n\nobserve_sites.csv next to it maps FEMTIC\'s station ids '
                        'to site names. FEMTIC reads a file called observe.dat.'.format(outfile, written))

    def _set_checked_inv_type(self):
        """Apply the inversion type checked in the menu to the dataset.

        Also resets the dummy errors if 'Remove Flags' is checked.  Returns
        False, after telling the user, if no type is selected or the data
        lack its components.
        """
        inv_type = self.check_inv_type()
        if not inv_type:
            reply = QtWidgets.QMessageBox.question(self, 'Message',
                                                   'No inversion type selected. Please choose one before writing',
                                                   QtWidgets.QMessageBox.Ok)
            return False
        missing = self.dataset.data.missing_components(inv_type)
        if missing:
            reply = QtWidgets.QMessageBox.question(self, 'Message',
                                                   'Selected inversion type is invalid for current data '
                                                   '(missing {})'.format(', '.join(missing)),
                                                   QtWidgets.QMessageBox.Ok)
            return False
        self.dataset.data.set_inversion_type(inv_type)
        if self.actionRemoveFlags.isChecked():
            self.reset_dummy_errors()
        return True

    def check_inv_type(self):
        """Return the inversion type selected in the menu group (1-10),
        or the dataset's current ``inv_type`` if none is checked."""
        for inv_type in (1, 2, 3, 4, 5, 8, 9, 10):
            if getattr(self, 'inv_type{}'.format(inv_type)).isChecked():
                return inv_type
        return self.dataset.data.inv_type

    def write_data(self, file_format='WSINV3DMT'):
        """Write the active dataset to a data file.

        Validates the selected inversion type against the available
        components, sets 2-D / 3-D dimensionality, offers to write a new
        list file if the sites were re-ordered, prompts for the output
        path (adding the format's extension), optionally centres the
        station coordinates, and (for ModEM with flagged data) offers
        to also write a "removed" version.  Retries on a name clash with
        an overwrite prompt.

        Parameters
        ----------
        file_format : {'WSINV3DMT', 'ModEM', 'gofem'}
        """
        if not self._set_checked_inv_type():
            return
        keep_going = True
        if self.sortSites.itemText(self.sortSites.currentIndex()) != 'Default':
            reply = QtWidgets.QMessageBox.question(self, 'Message',
                                                   'Site order has changed. Write new list?',
                                                   QtWidgets.QMessageBox.Yes, QtWidgets.QMessageBox.No)
            if reply == QtWidgets.QMessageBox.Yes:
                self.write_list()
        while keep_going:
            # outfile, ret = MyPopupDialog.get_file(label='Enter data file')
            outfile, ret = QtWidgets.QFileDialog.getSaveFileName(self, 'Save Data', '',
                                                                 'Data Files (*.dat *.gdat *.data);; All Files (*)')
            if not ret or not outfile:
                break
            if ret and outfile:
                outfile = utils.check_extention(outfile, expected=IO.DATA_FILE_EXTENSIONS[file_format.lower()])
                write_removed = False
                if file_format.lower() == 'modem' and self.dataset.data.has_flagged_data:
                    reply = QtWidgets.QMessageBox.question(self, 'Message',
                                                            'Write both flagged and removed versions?',
                                                            QtWidgets.QMessageBox.Yes, QtWidgets.QMessageBox.No)
                    if reply == QtWidgets.QMessageBox.Yes:
                        write_removed = True
                ox, oy = self.dataset.data.location_centre()
                if (abs(ox) > 0.5) or (abs(oy) > 0.5):
                    reply = QtWidgets.QMessageBox.question(self, 'Message',
                                                            'Data origin is ({:10.3g},{:10.3g}). Do you want to center the stations?'.format(ox, oy),
                                                            QtWidgets.QMessageBox.Yes, QtWidgets.QMessageBox.No)
                    if reply == QtWidgets.QMessageBox.Yes:
                        self.dataset.data.center_locs()
                retval = self.dataset.write_data(outfile=outfile, file_format=file_format, write_removed=write_removed)
            if retval:
                break
            else:
                reply = QtWidgets.QMessageBox.question(self, 'Message',
                                                       'File already Exists. Overwrite?',
                                                       QtWidgets.QMessageBox.Yes, QtWidgets.QMessageBox.No)
                if reply == QtWidgets.QMessageBox.Yes:
                    self.dataset.write_data(outfile=outfile, overwrite=True, file_format=file_format, write_removed=write_removed)
                    break

    def write_list(self):
        """Write the current site list to a ``.lst`` file (with an
        overwrite prompt on a name clash)."""
        keep_going = True
        while keep_going:
            outfile, ret = MyPopupDialog.get_file(label='Enter list file')
            if not ret or not outfile:
                break
            if ret and outfile:
                outfile = utils.check_extention(outfile, expected='lst')
                retval = self.dataset.write_list(outfile=outfile)
            if retval:
                break
            else:
                reply = QtWidgets.QMessageBox.question(self, 'Message',
                                                       'File already Exists. Overwrite?',
                                                       QtWidgets.QMessageBox.Yes, QtWidgets.QMessageBox.No)
                if reply == QtWidgets.QMessageBox.Yes:
                    self.dataset.write_list(outfile=outfile, overwrite=True)
                    break

    def Back(self):
        """Page the plotted sites back by one screenful (see
        :meth:`back_or_forward_button`)."""
        self.back_or_forward_button(shift=-1)

    def Forward(self):
        """Page the plotted sites forward by one screenful."""
        self.back_or_forward_button(shift=1)

    def back_or_forward_button(self, shift):
        """Shift the plotted-site window by ``shift`` screenfuls
        (``-1`` back, ``+1`` forward, ``0`` refresh), swapping the sites
        into the plot manager and syncing the error tree and map
        annotations."""
        for annotation in self.map_view.map.window['axes'][0].texts:
            annotation.remove()

        self.collapse_tree_nodes(to_collapse=self.dpm.site_names)
        self.site_names = self.shift_site_names(shift=shift)
        # If the sites haven't changed
        if set(self.site_names) == set(self.dpm.site_names) and shift != 0:
            return
        sites = self.dataset.get_sites(site_names=self.site_names, dTypes='all')
        self.dpm.replace_sites(sites_in=sites, sites_out=self.dpm.site_names)
        self.update_dpm()
        self.expand_tree_nodes(to_expand=self.site_names, expand=True)
        self.map_view.map.active_sites = self.site_names

        self.map_view.map.actors['annotation'] = []
        self.map_view.x_lim = self.map_view.map.window['axes'][0].get_xlim()
        self.map_view.y_lim = self.map_view.map.window['axes'][0].get_ylim()
        self.map_view.map.plot_annotate()
        self.map_view.set_axis_settings()
        self.map_view.canvas.draw()
        # self.map_view.update_map()

    def shift_site_names(self, shift=1):
        """Return the site-name list ``shift`` screenfuls along from the
        currently-plotted window, clamped to the ends of the dataset."""
        try:
            idx_plotted = [self.dataset.data.site_names.index(x) for x in self.dpm.site_names]
        except ValueError:
            idx_plotted = list(range(len(self.dpm.site_names)))
        idx_toplot = []
        num_plots = len(idx_plotted)
        for ii, idx in enumerate(sorted(idx_plotted)):
            if ii == 0:
                idx_toplot.append(max([0, idx + (shift * num_plots)]))
            else:
                idx_toplot.append(max([0, idx_toplot[-1] + 1]))
        num_sites = len(self.dataset.data.site_names)
        if any(x > num_sites - 1 for x in idx_toplot):
            overflow = idx_toplot[-1] - num_sites
            idx_toplot = [x - overflow - 1 for x in idx_toplot]
        # return(self.dataset.data.site_names[:6])
        return [self.dataset.data.site_names[idx] for idx in idx_toplot]

    @utils.enforce_input(updated_sites=list, updated_comps=list, remove_sites=list)
    def update_dpm(self, updated_sites=None,
                   updated_comps=None, remove_sites=None):
        """Re-plot the subplots for ``updated_sites`` in place.

        Only redraws the axes whose station appears in both
        ``updated_sites`` and the currently-plotted set; each is refreshed
        with :meth:`~gateway_mt.gplot.DataPlotManager.redraw_single_axis` after
        pointing ``dpm.sites['data']`` at the current ``Dataset`` site.
        To swap one station for another, call
        :meth:`~gateway_mt.gplot.DataPlotManager.replace_sites` first.

        Parameters
        ----------
        updated_sites : list of str, optional
            Stations to redraw (default: all plotted).
        updated_comps : list of str, optional
            Currently informational (default: ``dpm.components``).
        remove_sites : list of str, optional
            Unused.
        """
        if updated_sites is None:
            updated_sites = self.dpm.site_names
        if updated_comps is None:
            updated_comps = self.dpm.components
        dpm_sites = self.dpm.site_names
        updated_sites = list(set(updated_sites).intersection(set(dpm_sites)))  # Sites to be updated
        for site_name in updated_sites:
            ind = next(ii for ii, site in
                       enumerate(self.dpm.site_names) if site == site_name)
            self.dpm.sites['data'][ind] = self.dataset.data.sites[site_name]
            # print('single axes time')
            # t = time.time()
            self.dpm.redraw_single_axis(site_name=site_name, axnum=ind)
            # print(time.time() - t)
        # print(time.time() - t)
        # t = time.time()
        if self.dpm.link_axes_bounds is True:
            limits = self.dpm.ax_lim_dict[self.get_component_fullname()]
            self.dpm.link_axes(y_bounds=limits)
        self.dpm.set_axis_scales()
        self.dpm.fig.canvas.draw()

    def get_component_fullname(self):
        """Map the current first component to a key in
        ``dpm.ax_lim_dict``: ``'impedance'`` / ``'tipper'`` / ``'phase'``
        / ``'rho'`` / ``'beta'`` / ``'azimuth'``."""
        if self.dpm.components[0].lower().startswith('z'):
            return 'impedance'
        elif self.dpm.components[0].lower().startswith('t'):
            return 'tipper'
        elif self.dpm.components[0].lower().startswith('p'):
            return 'phase'
        elif self.dpm.components[0].lower().startswith('r'):
            return 'rho'
        elif self.dpm.components[0].lower().startswith('bost'):
            return 'rho'
        elif self.dpm.components[0].lower() == 'beta':
            return 'beta'
        elif self.dpm.components[0].lower() == 'azimuth':
            return 'azimuth'

    def edit_error_tree(self, column):
        """
        Is triggered when a cell in the error tree is double clicked, and determines
        whether or not that cell is editable. If it is, it allows you to edit the item
        which then calls post_edit_error.
        """
        self.stored_key_presses = QtWidgets.QApplication.keyboardModifiers()
        self.check_key_presses(verbose=True)
        if self.error_tree.selectedIndexes():
            item = self.error_tree.itemFromIndex(self.error_tree.selectedIndexes()[0])
        else:
            item = []
        column = self.error_tree.currentColumn()
        if column >= 2 and item:
            if item.flags():
                self.current_tree_item = item
                self.current_tree_col = column
                self.old_val = item.text(column)
                self.error_tree.editItem(item, column)

    def check_key_presses(self, verbose=False):
        """Decode ``self.stored_key_presses`` into
        ``{'Control': bool, 'Shift': bool, 'Alt': bool}``: the
        modifier keys that widen an error-tree edit to all components /
        periods / sites.  With ``verbose`` it also prints which axis the
        edit will span."""
        return check_key_presses(self.stored_key_presses, verbose=verbose)

    def update_error_tree(self):
        """Rebuild the error tree: one top-level node per site, a child
        per period, and a column per component holding that point's error
        map multiplier.  Disconnects / reconnects the ``itemChanged``
        signal around the rebuild so it doesn't fire during construction.
        """
        try:
            self.error_tree.itemChanged.disconnect()
        except TypeError:
            tree_connected = False
        else:
            tree_connected = True
        self.error_tree.clear()
        ordered_comps = [comp for comp in self.dataset.data.ACCEPTED_COMPONENTS
                         if comp in self.dataset.data.components]
        header = [['Site'], ['Period'], ordered_comps]
        header = [item for sublist in header for item in sublist]
        # QtWidgets.QTreeWidgetItem(['Site', 'Period', 'Component'])
        self.error_tree.setColumnCount(len(header))
        self.error_tree.setHeaderItem(QtWidgets.QTreeWidgetItem(header))
        periods = sorted(self.dataset.data.periods)
        # for site in self.site_names: # Gives the tree for only the plotted sites
        self.tree_dict = {site: [] for site in self.dataset.data.site_names}
        for site in reversed(self.dataset.data.site_names):
            sitenode = QtWidgets.QTreeWidgetItem([site])
            self.tree_dict.update({site: sitenode})  # Stuff the site nodes into here
            self.error_tree.insertTopLevelItem(0, sitenode)
            for ii, p in enumerate(periods):
                # self.error_tree.insertTopLevelItem(1, QtWidgets.QTreeWidgetItem([str(p)]))
                # sitenode.addChild(QtWidgets.QTreeWidgetItem([str(p)]))
                p = period_label(p)
                pnode = QtWidgets.QTreeWidgetItem(sitenode, [str(p)])
                pnode.setFlags(QtCore.Qt.ItemIsEditable |
                               QtCore.Qt.ItemIsEnabled | QtCore.Qt.ItemIsSelectable)
                pnode.setText(0, '')
                pnode.setText(1, str(p))
                try:
                    for jj, comp in enumerate(ordered_comps):
                        pnode.setText(2 + jj, str(int(self.dataset.data.sites[site].errmap[comp][ii])))
                except OverflowError as e:
                    debug_print([site, p], 'inferr.log')

        if tree_connected:
            self.error_tree.itemChanged.connect(self.post_edit_error)
            # print('Reconnecting tree')

    def expand_tree_nodes(self, to_expand, expand=True):
        """Expand (or, with ``expand=False``, collapse) the error-tree
        site nodes named in ``to_expand``."""
        for site in to_expand:
            sitenode = self.tree_dict[site]
            if (sitenode.isExpanded() and not expand):
                sitenode.setExpanded(False)
            elif not sitenode.isExpanded() and expand:
                sitenode.setExpanded(True)

    def collapse_tree_nodes(self, to_collapse):
        """Collapse every error-tree node (``to_collapse`` is ignored)."""
        self.error_tree.collapseAll()

    def post_edit_error(self, item, column):
        """Apply an error-tree edit.

        Parses the new integer multiplier and writes it into
        ``data.errmap`` for every affected point, then redraws. The
        modifier keys held during the edit widen the target (Ctrl = all
        components, Shift = all periods, Alt = all sites).  A
        zero or non-integer entry is rejected and the old value
        restored.
        """
        self.error_tree.itemChanged.disconnect()
        if column != self.current_tree_col or item != self.current_tree_item:
            return
        key_presses = self.check_key_presses()
        comps = []
        site_names = []
        periods = []
        child_index = []
        parents = []
        initial_parent = item.parent()
        try:
            new_val, use_val = error_multiplier(item.text(column))
        except ValueError:
            print('The multiplier must be a non-zero integer')
            item.setText(column, self.old_val)
            self.error_tree.itemChanged.connect(self.post_edit_error)
            return

        # Go over headers (Components)
        if key_presses['Control']:
            columns = range(2, self.error_tree.columnCount())
        # Or just get the current columns
        else:
            columns = [column]
        # Go over all of the periods
        if key_presses['Shift']:
            child_index = range(initial_parent.childCount())
        else:
            child_index = [item.parent().indexOfChild(item)]
        # Go over all sites
        if key_presses['Alt']:
            parents = self.tree_dict.values()
        else:
            parents = [initial_parent]
        for parent in parents:
            for idx in child_index:
                item = parent.child(idx)
                for col in columns:
                    # if bool(self.multiplicative.checkState()):
                    # set_val = min(new_val * int(item.text(col)), 9999)
                    # else:
                    # set_val = new_val
                    item.setText(col, str(new_val))
                    site_names.append(item.parent().text(0))
                    comps.append(self.error_tree.headerItem().text(col))
                    periods.append(period_from_label(item.text(1)))
        comps = set(comps)
        periods = set(periods)
        for site in set(site_names):
            self.dataset.data.sites[site].change_errmap(periods=periods, mult=use_val,
                                                        comps=comps,
                                                        multiplicative=False)

        self.error_tree.itemChanged.connect(self.post_edit_error)
        self.update_dpm(updated_sites=site_names, updated_comps=comps)

    def redraw(self, ax=None):
        """Placeholder (does nothing yet)."""
        pass

    def addmpl(self, fig):
        """Embed ``fig`` in a canvas + navigation toolbar in the main
        window's ``mplvl`` layout."""
        self.canvas = FigureCanvas(fig)
        self.mplvl.addWidget(self.canvas)
        self.toolbar = NavigationToolbar(canvas=self.canvas,
                                         parent=self.mplwindow, coordinates=True)
        self.toolbar.setFixedHeight(36)
        self.toolbar.setIconSize(QtCore.QSize(36, 36))
        self.canvas.draw()
        self.mplvl.addWidget(self.toolbar)

    def select_points(self):
        """"Select points" checkbox: connect / disconnect the
        :meth:`onpick` pick handler (mutually exclusive with
        :meth:`select_flagged_data`)."""
        if self.selectFlagged.checkState() and self.selectPoints.checkState():
            self.selectFlagged.setCheckState(False)
            self.canvas.mpl_disconnect(self.cid['DataSelect'])
        if not self.selectPoints.checkState():
            self.canvas.mpl_disconnect(self.cid['DataSelect'])
        else:
            self.cid['DataSelect'] = self.canvas.mpl_connect('pick_event', self.onpick)

    def select_flagged_data(self):
        """"Flag data" checkbox: connect / disconnect the
        :meth:`onpick_flagged` pick handler (mutually exclusive with
        :meth:`select_points`)."""
        if self.selectFlagged.checkState() and self.selectPoints.checkState():
            self.selectPoints.setCheckState(False)
            self.canvas.mpl_disconnect(self.cid['DataSelect'])
        if not self.selectFlagged.checkState():
            self.canvas.mpl_disconnect(self.cid['DataSelect'])
        else:
            self.cid['DataSelect'] = self.canvas.mpl_connect('pick_event', self.onpick_flagged)

    def onclick(self, event):
        """Developer scratch button-press handler. Not connected."""
        if event.button == 1:
            print('Left mouse')
        if event.button == 2:
            print('Middle Mouse')
        if event.button == 3:
            print('Right Mouse')
        ax_index = next(ii for ii, ax in enumerate(self.dpm.axes) if ax == event.inaxes)
        if self.dpm.axes[ax_index].lines[2].contains(event):
            print('Yep, thats a point')
        if self.selectPoints.checkState():
            print(event.xdata, event.ydata)

    def onpick(self, pick_event):
        """Pick handler for "select points" mode.

        On a raw-data point: left click adds that period to the inversion
        data (unless one is already within ``pick_tol``); middle click
        prints how many sites have it.  On an inversion-data point: right
        click removes that period.  Response points are ignored.  (The
        error tree is fully rebuilt afterwards rather than incrementally
        updated.)
        """
        event = pick_event.mouseevent
        ax_index = next(ii for ii, ax in enumerate(self.dpm.axes) if ax == event.inaxes)
        site_name = self.dpm.site_names[ax_index]
        ind = pick_event.ind[0]
        # period = 10 ** xdata
        isdata = False
        israw = False
        raw_site = self.dataset.raw_data.sites[site_name]
        data_site = self.dataset.data.sites[site_name]
        try:
            mec = pick_event.artist.properties()['markeredgewidth']
        except KeyError:
            if self.DEBUG:
                self.debugInfo.append('KeyError\n')
            return
        linestyle = pick_event.artist.properties()['linestyle']
        if linestyle == self.dpm.marker['response']:
            if self.DEBUG:
                print('No action for response click.')
            return
        if mec == 0:
            israw = True
        if mec > 0:
            isdata = True
        if event.button == 1:
            if isdata:
                if self.DEBUG:
                    print('No action defined for data point')
                return
            if israw:
                period = float(raw_site.periods[ind])
                if not self.dataset.add_period(period, tol=self.pick_tol):
                    if self.DEBUG:
                        print('There is already a period pretty close to that...')
                    return
                else:
                    print('Adding period {}, freq {}'.format(period, 1 / period))
                    self.update_dpm(updated_sites=self.dpm.site_names,
                                    updated_comps=self.dataset.data.components)
                    self.update_map_data()
                    self.set_nparam_labels()
        if event.button == 2:
            if israw:
                # print(ind)
                period = float(raw_site.periods[ind])
                freq = 1 / period
                perc = self.dataset.raw_data.master_periods[period] * 100
                print('Period {} (Frequency {}) is available at {}% of sites'.format(
                      utils.truncate(period), utils.truncate(freq), utils.truncate(perc)))

        if event.button == 3:
            if israw:
                if self.DEBUG:
                    print('No action defined for raw data point')
                return
            if len(data_site.periods) == 1:
                print('Data must have at least one period in it!')
                return
            if isdata:
                period = float(data_site.periods[ind])
                self.dataset.data.remove_periods(periods=period)
                print('Removing period {}, freq {}'.format(period, 1 / period))
                self.debugInfo.append('Removing period {}, freq {}\n'.format(period, 1 / period))
                self.update_dpm()
                self.update_map_data()
                self.set_nparam_labels()

    def onpick_flagged(self, pick_event):
        """Pick handler for "flag data" mode.

        On an inversion-data point: left click flags that period for all
        impedance (or tipper) components by setting their used error to
        ``REMOVE_FLAG``; right click restores the raw error.  Raw and
        response points are ignored.
        """
        event = pick_event.mouseevent
        ax_index = next(ii for ii, ax in enumerate(self.dpm.axes) if ax == event.inaxes)
        site_name = self.dpm.site_names[ax_index]
        ind = pick_event.ind[0]
        # period = 10 ** xdata
        isdata = False
        israw = False
        raw_site = self.dataset.raw_data.sites[site_name]
        data_site = self.dataset.data.sites[site_name]
        try:
            mec = pick_event.artist.properties()['markeredgewidth']
        except KeyError as e:
            if self.DEBUG:
                self.debugInfo.append(e.msg)
            return
        linestyle = pick_event.artist.properties()['linestyle']
        if linestyle == self.dpm.marker['response']:
            if self.DEBUG:
                self.debugInfo.append('No action for response click.')
            return
        if mec == 0:
            israw = True
        if mec > 0:
            isdata = True
        if israw:
            if self.DEBUG:
                self.debugInfo.append('No action defined for raw data')
            return
        period = float(data_site.periods[ind])
        # npd = data_site.periods[np.argmin(abs(data_site.periods - period))]
        p_idx = np.argmin(abs(data_site.periods - period))
        # npd = data_site.periods[np.argmin(abs(data_site.periods - period))]
        comps = self.dpm.components
        if comps[0][0].lower().startswith('t'):
            use_comps = self.dataset.data.TIPPER_COMPONENTS
        else:
            use_comps = self.dataset.data.IMPEDANCE_COMPONENTS
        if event.button == 1:        
            for comp in use_comps:
                self.dataset.data.sites[site_name].used_error[comp][p_idx] = self.dataset.data.REMOVE_FLAG
        
            self.update_dpm(updated_sites=self.dpm.site_names,
                                updated_comps=self.dataset.data.components)
            self.update_map_data()
            self.set_nparam_labels()
        if event.button == 2:
            if self.DEBUG:
                print('No action set for middle button press')
            return

        if event.button == 3:
            for comp in use_comps:
                self.dataset.data.sites[site_name].used_error[comp][p_idx] = self.dataset.data.sites[site_name].errors[comp][p_idx]
            self.update_dpm()
            self.update_map_data()
            self.set_nparam_labels()

    def disconnect_mpl_events(self):
        """Disconnect every stored matplotlib callback id in ``self.cid``."""
        for key in self.cid.keys():
            self.canvas.mpl_disconnect(self.cid[key])

    def connect_mpl_events(self):
        """Connect the pick handler that matches the current edit mode
        (:meth:`onpick` for "select points", :meth:`onpick_flagged` for
        "flag data")."""
        if self.selectPoints.checkState():
            self.cid['DataSelect'] = self.canvas.mpl_connect('pick_event', self.onpick)
        elif self.selectFlagged.checkState():
            self.cid['DataSelect'] = self.canvas.mpl_connect('pick_event', self.onpick_flagged)


def replacement_sites(site_names, plotted, n):
    """Pick up to ``n`` sites to plot in place of removed ones.

    Takes the first sites not already plotted, looking forward from the
    first plotted site and then back from it. If there aren't enough,
    fewer than ``n`` are returned.

    Parameters
    ----------
    site_names : list of str
        All the sites, in order.
    plotted : list of str
        The sites on screen (any no longer in ``site_names`` are ignored).
    n : int

    Returns
    -------
    list of str
    """
    indices = [site_names.index(name) for name in plotted if name in site_names]
    start = min(indices) if indices else 0
    order = list(range(start, len(site_names))) + list(range(start - 1, -1, -1))
    return [site_names[ii] for ii in order if site_names[ii] not in plotted][:n]


def error_multiplier(text):
    """Read an error-tree entry.

    A positive integer is the new error multiplier. A negative one divides
    the error by its size instead, and resets the multiplier to 1.

    Returns
    -------
    shown : int
        What the tree shows afterwards.
    mult : int
        What to pass to :meth:`~gateway_mt.data_structures.Site.change_errmap`.

    Raises
    ------
    ValueError
        If ``text`` isn't a non-zero integer.
    """
    mult = int(text)
    if mult == 0:
        raise ValueError('The multiplier cannot be zero')
    return (1 if mult < 0 else mult), mult


def period_label(period):
    """How the error tree shows a period: below 1 s, as minus the frequency."""
    return round(-1 / period, 1) if period < 1 else period


def period_from_label(label):
    """The period for an error-tree label (see :func:`period_label`)."""
    value = float(label)
    return -1 / value if value < 0 else value


def parse_commandline(args):
    """Turn command-line arguments into a ``{dataset_name: files}`` dict.

    Parameters
    ----------
    args : list of str
        Argument list (``sys.argv``); see the module docstring for the
        recognised flags.

    Returns
    -------
    dict or None
        ``{name: {'data': ..., 'list': ..., ...}}`` ready for
        :class:`DataMain`, or ``None`` if the user asked for help / a
        listing / cancelled, or no usable files were found.
    """
    start_file = None
    if '-d' in args:
        start_file = 'pystart'
    elif '-b' in args:
        files, response = FileInputParser.get_files_dialog()
    elif '-n' in args:
        idx = args.index('-n')
        try:
            start_file = args[idx + 1]
        except IndexError:
            print('You must name your pystart file when using the -n option!')
            return None
    elif '-h' in args:
        print('Options include: \n\t -d : Use default startup file "pystart"' +
              '\n\t -b : Browse for start file' +
              '\n\t -n : Specify the start file you wish to use' +
              '\n\t -l : List the dataset names present in the start file you have chosen' +
              '\n\t -c : Choose a specific dataset(s) listed within the start file you have chosen' +
              '\n\t\t For multiple datasets, separate names with a colon (:)')
        return None
    else:
        files, response = FileInputParser.get_files_dialog()
    if isinstance(start_file, str):
        files = FileInputParser.read_pystart(start_file)
    if not files:
        return None
    # If you made it this far, I assume you have a good starting file.
    if '-c' in args:
        idx = args.index('-c')
        if len(args) == idx + 1:
            print('You need to specify the model you want with the -c option.')
            return None
        dnames = args[idx + 1].split(':')
        dset = {dname: dataset for dname, dataset in files.items() if dname in dnames}
        if not dset:
            print('Dataset {} not found in {}'.format(args[idx + 1], start_file))
        else:
            files = dset
    elif '-l' in args:
        print('Datasets contained in {} are: {}'.format(start_file, list(files.keys())))
        print('Load all [y], Load one [Dataset name], or Exit [n]?')
        while True:
            user_input = input()
            if user_input.lower() == 'n':
                return None
            elif user_input.lower() == 'y':
                break
            elif user_input in files.keys():
                files = {dname: dataset for dname, dataset in files.items() if dname == user_input}
                break
            else:
                print('That was not one of the options...')
    return files


def main():
    """Console entry point: parse the command line, verify the files and
    show the :class:`DataMain` window, then run the Qt event loop."""
    app = QtWidgets.QApplication(sys.argv)  # Starts GUI event loop
    files = parse_commandline(sys.argv)
    if files is None:
        return
    # If no option is specified, or if you tried one and it failed
    verify = FileInputParser.verify_files(files)
    if verify:
        # files is a dict, so the first dataset loaded is not guaranteed to be
        # a particular one, but it is stable for a given start file.
        mainGUI = DataMain(files)
        mainGUI.setWindowIcon(QtGui.QIcon(data_plot_jpg))
        mainGUI.show()
        ret = app.exec_()
        sys.exit(ret)  # closes the event loop when the window is closed
    print('Exiting')


if __name__ == '__main__':
    main()
