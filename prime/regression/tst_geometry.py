"""Check strict frame geometry, axis conventions and vector residuals."""
import copy
import math

from cctbx.array_family import flex
from libtbx.test_utils import approx_equal
from libtbx.utils import Sorry


def synthetic_frame():
  """Return a small physically consistent slow/fast pickle fixture."""
  from cctbx import crystal, miller
  from cctbx.crystal_orientation import crystal_orientation
  from scitbx.matrix import col
  rays = flex.vec3_double([col(ray).normalize().elems for ray in
                          [(1, 0, -4), (0, 1, -4), (-1, -1, -4),
                           (2, -1, -4)]])
  symmetry = crystal.symmetry(unit_cell=(10, 10, 10, 90, 90, 90),
                              space_group_symbol='P 1')
  obs = miller.set(symmetry, flex.miller_index(
    [(1, 0, 0), (0, 1, 0), (-1, -1, 0), (2, -1, 0)])).array(
      data=flex.double([10, 20, 30, 40]), sigmas=flex.double(4, 1.))
  obs.set_observation_type_xray_intensity()
  predictions = flex.vec2_double([
    ((60 - 200*ray[1]/abs(ray[2]))/0.1,
     (50 + 200*ray[0]/abs(ray[2]))/0.1) for ray in rays])
  return dict(beam_s0=(0, 0, -1), s1_vec=[rays], observations=[obs],
    mapped_predictions=[predictions], xbeam=50., ybeam=60., distance=200.,
    pixel_size=0.1, wavelength=1., beam_polarization_normal=(1, 0, 0),
    current_orientation=[crystal_orientation(
      (0.1, 0, 0, 0, 0.1, 0, 0, 0, 0.1), True)])


def exercise():
  """Reject contradictory/missing metadata and preserve lab azimuth meaning."""
  from prime.postrefine.geometry import read_geometry
  frame = synthetic_frame()
  geometry = read_geometry(frame, pixel_size_mm=0.1)
  assert geometry.input_type == 'legacy'
  assert approx_equal(geometry.beam_fast_mm, 50.)
  assert approx_equal(geometry.beam_slow_mm, 60.)
  assert geometry.intercept_error_mm < 1e-10
  assert geometry.affine_rms_mm < 1e-10
  assert approx_equal(geometry.alpha, [0, math.pi/2, math.pi/4,
                                      math.atan(0.5)], eps=1e-12)
  for bad, message in [
      (dict(frame, xbeam=60., ybeam=50.), 'beam-centre intercept'),
      (dict(frame, mapped_predictions=[flex.vec2_double(
        [(fast, slow) for slow, fast in frame['mapped_predictions'][0]])]),
       'beam-centre intercept')]:
    try:
      read_geometry(bad, pixel_size_mm=0.1)
    except Sorry as error:
      assert message in str(error), str(error)
    else:
      raise AssertionError('Expected ' + message)
  missing = dict(frame)
  del missing['beam_s0'], missing['s1_vec']
  from prime.postrefine.mod_input import master_phil
  from prime.postrefine.postrefine import postref_handler
  params = master_phil.extract()
  params.target_space_group = frame['observations'][0].space_group_info()
  params.pixel_size_mm = 0.1
  for correction in (True, False):
    params.flag_LP_correction = correction
    try:
      postref_handler().organize_input(missing, params, 'average')
    except Sorry as error:
      assert 'beam_s0, s1_vec' in str(error), str(error)
      assert 'reprocess' in str(error).lower(), str(error)
    else:
      raise AssertionError('Missing-vector pickle was accepted')
  bad = copy.deepcopy(frame)
  bad['mapped_predictions'][0][0] = (9999, 9999)
  try:
    read_geometry(bad, pixel_size_mm=0.1)
  except Sorry as error:
    assert 'affine residual' in str(error), str(error)
  else:
    raise AssertionError('Inconsistent rays and predictions accepted')


def exercise_vector_residual():
  """Use explicit vectors even when a selected set is empty."""
  from prime.postrefine.mod_partiality import partiality_handler
  from scitbx.matrix import sqr
  frame = synthetic_frame()
  obs = frame['observations'][0]
  orientation = frame['current_orientation'][0]
  ph = partiality_handler()
  for selected in (flex.bool(4, True), flex.bool(4, False)):
    indices = obs.indices().select(selected)
    rays = frame['s1_vec'][0].select(selected)
    result = ph.calc_partiality_anisotropy_set(
      obs.unit_cell(), 0., 0., indices, 0., 0., 0.01, 0.003, 0.5,
      obs.two_theta(1.).data().select(selected), flex.double(len(indices), 0.),
      1., orientation, None, None, 200., 'Lorentzian', False, s1_obs=rays)
    model = sqr(orientation.reciprocal_matrix()).elems * indices.as_vec3_double()
    model = model + (0., 0., -1.)
    assert approx_equal(result[1], (rays-model).norms(), eps=1e-12)


def exercise_input_selection():
  """Preserve selected rays and nonzero alpha through both input routes."""
  import os
  import tempfile
  from dials.array_family import flex as dials_flex
  from dxtbx.model import BeamFactory, Crystal, DetectorFactory
  from dxtbx.model.experiment_list import Experiment, ExperimentList
  from prime.postrefine.mod_input import master_phil
  from prime.postrefine.postrefine import postref_handler
  from prime.postrefine.mod_partiality import partiality_handler

  frame = synthetic_frame()
  observations = frame['observations'][0]
  experiment = Experiment(beam=BeamFactory.simple(1.),
    detector=DetectorFactory.simple('PAD', 200., (50., 60.), '+x', '-y',
      (0.1, 0.1), (2000, 2000), (0, 1000000)),
    crystal=Crystal((10, 0, 0), (0, 10, 0), (0, 0, 10), 'P 1'))
  table = dials_flex.reflection_table()
  table['miller_index'] = observations.indices()
  table['s1'] = frame['s1_vec'][0]
  table['xyzcal.px'] = flex.vec3_double([
    (fast, slow, 0.) for slow, fast in frame['mapped_predictions'][0]])
  table['intensity.sum.value'] = observations.data()
  table['intensity.sum.variance'] = observations.sigmas()**2
  params = master_phil.extract()
  params.target_space_group = observations.space_group_info()
  params.pixel_size_mm = 0.1
  params.flag_LP_correction = False
  params.merge.d_min, params.merge.d_max = 4., 8.
  selected = flex.bool([False, False, True, True])
  with tempfile.TemporaryDirectory(prefix='synthetic-geometry-',
                                   dir=os.getcwd()) as directory:
    filename = os.path.join(directory, 'synthetic_integrated.refl')
    ExperimentList([experiment]).as_file(
      os.path.join(directory, 'synthetic_integrated.expt'))
    table.as_file(filename)
    handler = postref_handler()
    legacy, _ = handler.organize_input(frame, params, 'average')
    from unittest.mock import patch
    from prime.postrefine.polarization import experiments_for
    with patch('prime.postrefine.polarization.experiments_for',
               wraps=experiments_for) as reader:
      dials, _ = handler.organize_input(table, params, 'average', filename)
    assert reader.call_count == 1, reader.call_count
    residuals = []
    for prepared in (legacy, dials):
      obs, alpha, rays, distance, wavelength, orientation = prepared
      assert list(obs.indices()) == list(observations.indices().select(selected))
      assert list(rays) == list(frame['s1_vec'][0].select(selected))
      assert approx_equal(alpha, [math.pi/4, math.atan(0.5)], eps=1e-12)
      # Identical indexed model isolates route/selection behavior from model
      # serialization. The real-data as-stored gate is tested separately.
      model = legacy[0]
      residuals.append(partiality_handler().calc_partiality_anisotropy_set(
        model.unit_cell(), 0., 0., obs.indices(), 0., 0., 0.01, 0.003, 0.5,
        model.two_theta(legacy[4]).data(), alpha, legacy[4], legacy[5],
        None, None, distance, 'Lorentzian', False, s1_obs=rays)[1])
    assert list(legacy[1]) == list(dials[1])
    for before, after in zip(*residuals):
      assert abs(before-after) <= 1e-12*abs(before), (before, after)


def exercise_review_diagnostics():
  """Distinguish missing pixel size, approximate checks and exact panel rays."""
  import io
  import numpy as np
  from dials.array_family import flex as dials_flex
  from dxtbx.model import BeamFactory, DetectorFactory
  from dxtbx.model.experiment_list import Experiment
  from prime.postrefine.geometry import read_geometry
  from prime.postrefine.mod_input import master_phil
  from scitbx.matrix import col

  frame = synthetic_frame()
  missing = dict(frame)
  del missing['pixel_size']
  try:
    read_geometry(missing)
  except Sorry as error:
    assert 'pixel_size_mm' in str(error), str(error)
  else:
    raise AssertionError('Missing pixel size was accepted')
  params = master_phil.extract()
  settings = params.scireview.geometry
  assert settings.max_affine_rms_mm == settings.max_intercept_error_mm == 0.4
  assert settings.legacy_on_failure == 'stop'
  bad = dict(frame, xbeam=60., ybeam=50.)
  settings.legacy_on_failure = 'warn'
  log = io.StringIO()
  warned = read_geometry(bad, settings=settings, log=log)
  good = read_geometry(frame)
  assert 'Warning:' in log.getvalue() and 'intercept mismatch' in log.getvalue()
  assert list(warned.s1) == list(good.s1)
  assert list(warned.alpha) == list(good.alpha)
  for change in ({'beam_s0': None}, {'s1_vec': [flex.vec3_double([(0, 0, -1)])]},
                 {'s1_vec': [flex.vec3_double(4, (0, 0, 1))]},
                 {'s1_vec': [flex.vec3_double(4, (float('nan'), 0, -1))]}):
    try:
      read_geometry(dict(frame, **change), settings=settings)
    except Sorry:
      pass
    else:
      raise AssertionError('Warning policy bypassed invalid rays: '+str(change))
  settings.legacy_on_failure = 'stop'
  settings.max_intercept_error_mm = 20.
  read_geometry(bad, settings=settings)
  settings.max_affine_rms_mm = float('nan')
  try:
    read_geometry(frame, settings=settings)
  except Sorry as error:
    assert 'finite positive' in str(error), str(error)
  else:
    raise AssertionError('Invalid diagnostic threshold accepted')

  import iotbx.phil
  for name in ('max_affine_rms_mm', 'max_intercept_error_mm',
               'max_prediction_error_px'):
    for value in ('None', 'Auto'):
      parsed = master_phil.fetch(source=iotbx.phil.parse(
        'scireview.geometry.%s=%s' % (name, value))).extract()
      try:
        read_geometry(frame, settings=parsed.scireview.geometry)
      except Sorry as error:
        assert name in str(error) and 'finite positive' in str(error), str(error)
      else:
        raise AssertionError('Invalid PHIL limit accepted: '+name+'='+value)

  detector = DetectorFactory.simple('PAD', 200., (50., 60.), '+x', '-y',
    (0.1, 0.1), (2000, 2000), (0, 1000000))
  panel = detector[0]
  rot = col(panel.get_fast_axis()).axis_and_angle_as_r3_rotation_matrix(3., deg=True)
  panel.set_frame(tuple(rot*col(panel.get_fast_axis())),
                  tuple(rot*col(panel.get_slow_axis())), panel.get_origin())
  second = detector.add_panel()
  second.set_frame(panel.get_fast_axis(), panel.get_slow_axis(), (-80., 60., -210.))
  second.set_pixel_size((0.2, 0.15))
  second.set_image_size((2000, 2000))
  experiment = Experiment(beam=BeamFactory.simple(1.), detector=detector)
  table = dials_flex.reflection_table()
  table['miller_index'] = frame['observations'][0].indices()
  table['s1'] = frame['s1_vec'][0]
  table['panel'] = flex.size_t([0, 1, 0, 1])
  table['xyzcal.px'] = flex.vec3_double([
    (*detector[panel_id].get_ray_intersection_px(ray), 0.)
    for ray, panel_id in zip(table['s1'], table['panel'])])
  geometry = read_geometry(table, experiment=experiment)
  assert geometry.prediction_max_error_px < 1e-10
  assert np.array_equal(np.asarray(geometry.alpha), np.asarray(good.alpha))
  table['xyzcal.px'][0] = tuple(np.asarray(table['xyzcal.px'][0]) + (1., 0., 0.))
  try:
    read_geometry(table, experiment=experiment)
  except Sorry as error:
    assert 'panel prediction mismatch' in str(error), str(error)
  else:
    raise AssertionError('Wrong exact panel prediction accepted')
  table['panel'][0] = 2
  try:
    read_geometry(table, experiment=experiment)
  except Sorry as error:
    assert 'panel IDs' in str(error), str(error)
  else:
    raise AssertionError('Invalid panel ID accepted')


if __name__ == '__main__':
  exercise()
  exercise_vector_residual()
  exercise_input_selection()
  exercise_review_diagnostics()
  print('OK')
