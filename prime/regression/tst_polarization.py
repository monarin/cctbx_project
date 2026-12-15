"""Check vector polarization, explicit metadata and compatibility guards."""
import io
import math

from cctbx.array_family import flex
from libtbx.test_utils import approx_equal
from libtbx.utils import Sorry
from prime.postrefine.mod_input import master_phil


def exercise():
  """Verify closed-form factors and failures without experimental data."""
  from prime.postrefine.polarization import factors, resolve

  params = master_phil.extract()
  assert params.scireview.polarization.model == 'vector'
  assert params.polarization_horizontal_fraction == 1.0
  settings = params.scireview.polarization
  settings.model = 'vector'
  settings.fraction = 1.0
  rays = flex.vec3_double([(0.5, 0, -math.sqrt(0.75)),
                          (0, 0.5, -math.sqrt(0.75))])
  frame = {'beam_s0': (0, 0, -1), 's1_vec': [rays],
           'beam_polarization_normal': (1, 0, 0)}
  assert approx_equal(factors(resolve(frame, params)), (1, 0.75), eps=1e-12)
  settings.normal = (0, 1, 0)
  log = io.StringIO()
  assert approx_equal(factors(resolve(frame, params, log=log)),
                      (0.75, 1), eps=1e-12)
  assert 'PHIL override' in log.getvalue()
  settings.normal = None
  settings.fraction = 0.5
  assert approx_equal(factors(resolve(frame, params)),
                      (0.875, 0.875), eps=1e-12)
  settings.fraction = 0.999
  values = factors(resolve(frame, params))
  assert 0.875 < values[0] < 1
  assert 0.75 < values[1] < 0.875

  def rejects(data, text):
    try:
      resolve(data, params)
    except Sorry as error:
      assert text in str(error), str(error)
    else:
      raise AssertionError('Expected error: ' + text)

  settings.fraction = None
  log = io.StringIO()
  metadata = resolve(frame, params, log=log)
  assert metadata['fraction'] == 0.999
  assert metadata['fraction_source'] == 'default'
  assert list(factors(metadata)) == list(values)
  assert 'fraction=0.999 (default)' in log.getvalue()
  settings.fraction = 0.999
  rejects({}, 'beam_s0, s1_vec, beam_polarization_normal')
  settings.normal = (0, 1, 0)
  rejects({}, 'ray vectors')
  settings.normal = None
  settings.check_consistency = True
  rejects(frame, 'contradicts')
  params.polarization_horizontal_fraction = 0
  resolve(frame, params)
  settings.model = 'legacy'
  log = io.StringIO()
  resolve({}, params, log=log)
  assert 'cannot verify' in log.getvalue()
  settings.model = 'vector'
  settings.check_consistency = False
  settings.normal = (0, 0, 1)
  rejects(frame, 'perpendicular')
  settings.normal = (float('nan'), 0, 0)
  rejects(frame, 'finite')
  settings.normal = None
  settings.fraction = 1.1
  rejects(frame, 'between 0 and 1')
  settings.fraction = 0.999
  bad = dict(frame, s1_vec=[flex.vec3_double([(0, 0, 0)])])
  try:
    factors(resolve(bad, params))
  except Sorry as error:
    assert 's1' in str(error)
  else:
    raise AssertionError('Expected invalid ray rejection')


def exercise_input_paths():
  """Check default vector I/sigma, legacy opt-in and dataset provenance."""
  import os
  import tempfile
  from cctbx import crystal, miller
  from cctbx.crystal_orientation import crystal_orientation
  from dials.array_family import flex as dials_flex
  from dxtbx.model import BeamFactory, Crystal, DetectorFactory
  from dxtbx.model.experiment_list import Experiment, ExperimentList
  from libtbx import easy_pickle
  from prime.postrefine.polarization import dataset_provenance
  from prime.postrefine.postrefine import postref_handler

  symmetry = crystal.symmetry(unit_cell=(10, 10, 10, 90, 90, 90),
                              space_group_symbol='P 1')
  indices = flex.miller_index([(1, 0, 0), (0, 1, 0), (-1, 0, 0)])
  observations = miller.set(symmetry, indices, anomalous_flag=False).array(
    data=flex.double([100, 200, 100]), sigmas=flex.double([10, 20, 10]))
  observations.set_observation_type_xray_intensity()
  rays = flex.vec3_double([(0.5, 0, -math.sqrt(0.75)),
                          (0, 0.5, -math.sqrt(0.75)),
                          (-0.5, 0, -math.sqrt(0.75))])
  frame = dict(observations=[observations], beam_s0=(0, 0, -1),
    s1_vec=[rays], beam_polarization_normal=(1, 0, 0), wavelength=1.,
    distance=200., xbeam=50., ybeam=50., pixel_size=0.1,
    mapped_predictions=[flex.vec2_double([
      ((50-200*ray[1]/abs(ray[2]))/0.1,
       (50+200*ray[0]/abs(ray[2]))/0.1) for ray in rays])],
    current_orientation=[crystal_orientation(
      (0.1, 0, 0, 0, 0.1, 0, 0, 0, 0.1), True)],
    timestamp='2021-01-01T00:00:00')
  params = master_phil.extract()
  params.target_space_group = symmetry.space_group_info()
  params.target_unit_cell = symmetry.unit_cell()
  params.pixel_size_mm = 0.1
  handler = postref_handler()
  default_result, _ = handler.organize_input(frame, params, 'average')
  assert approx_equal(default_result[0].data(),
                      (100/0.99975, 200/0.75025, 100/0.99975))
  assert approx_equal(default_result[0].sigmas(),
                      (10/0.99975, 20/0.75025, 10/0.99975))
  params.polarization_horizontal_fraction = 0.
  changed_hf, _ = handler.organize_input(frame, params, 'average')
  assert list(changed_hf[0].data()) == list(default_result[0].data())
  assert list(changed_hf[0].sigmas()) == list(default_result[0].sigmas())
  params.polarization_horizontal_fraction = 1.
  params.scireview.polarization.model = 'legacy'
  original, _ = handler.organize_input(frame, params, 'average')
  missing = dict(frame)
  for key in ('beam_s0', 's1_vec', 'beam_polarization_normal'):
    del missing[key]
  try:
    handler.organize_input(missing, params, 'average')
  except Sorry as error:
    assert 'beam_s0, s1_vec' in str(error), str(error)
  else:
    raise AssertionError('Expected mandatory geometry vectors')
  params.scireview.polarization.model = 'vector'
  params.scireview.polarization.fraction = 1.
  corrected, _ = handler.organize_input(frame, params, 'average')
  assert approx_equal(corrected[0].data(), (100, 200/0.75, 100))
  assert approx_equal(corrected[0].sigmas(), (10, 20/0.75, 10))

  beam = BeamFactory.simple(1.)
  beam.set_polarization_normal((1, 0, 0))
  beam.set_polarization_fraction(1.)
  detector = DetectorFactory.simple('PAD', 200., (50., 50.), '+x', '-y',
    (0.1, 0.1), (1000, 1000), (0, 1000000))
  experiment = Experiment(beam=beam, detector=detector,
    crystal=Crystal((10, 0, 0), (0, 10, 0), (0, 0, 10), 'P 1'))
  table = dials_flex.reflection_table()
  table['miller_index'] = indices
  table['s1'] = rays
  table['id'] = flex.int(3, 0)
  table['xyzcal.px'] = flex.vec3_double([
    (fast, slow, 0.) for slow, fast in frame['mapped_predictions'][0]])
  table['intensity.sum.value'] = observations.data()
  table['intensity.sum.variance'] = observations.sigmas()**2
  with tempfile.TemporaryDirectory(prefix='synthetic-polarization-',
                                   dir=os.getcwd()) as directory:
    filename = os.path.join(directory, 'synthetic_integrated.refl')
    ExperimentList([experiment]).as_file(
      os.path.join(directory, 'synthetic_integrated.expt'))
    table.as_file(filename)
    from prime.postrefine.mod_input import read_pickles
    # A model accompanying a reflection table is not another frame.
    assert read_pickles([directory]) == [filename]
    assert read_pickles([filename]) == [filename]
    assert read_pickles([os.path.join(directory, '*.refl')]) == [filename]
    from prime.postrefine.mod_input import process_input
    with tempfile.TemporaryDirectory(prefix='synthetic-command-',
                                     dir=os.getcwd()) as command_directory:
      for index, data_path in enumerate((directory, filename,
                                        os.path.join(directory, '*.refl'))):
        run_path = os.path.join(command_directory, 'run-%d' % index)
        parsed, command_log = process_input([
          'data="%s"' % data_path, 'run_no="%s"' % run_path,
          'n_residues=1', 'pixel_size_mm=0.1'])
        assert parsed.scireview.polarization.model == 'vector'
        assert read_pickles(parsed.data) == [filename]
        assert 'fraction=1.0 (.expt)' in command_log
    params = master_phil.extract()
    params.target_space_group = symmetry.space_group_info()
    params.target_unit_cell = symmetry.unit_cell()
    params.pixel_size_mm = 0.1
    dials_result, _ = handler.organize_input(table, params, 'average', filename)
    assert approx_equal(dials_result[0].data(), corrected[0].data())
    assert approx_equal(dials_result[0].sigmas(), corrected[0].sigmas())
    log = io.StringIO()
    dataset_provenance(read_pickles([directory]), params, log)
    assert 'fraction=1.0 (.expt)' in log.getvalue()
    assert 'contradicts' not in log.getvalue()
    params.scireview.polarization.model = 'legacy'
    legacy, _ = handler.organize_input(table, params, 'average', filename)
    assert approx_equal(legacy[0].data(), original[0].data())
    log = io.StringIO()
    dataset_provenance([filename, filename], params, log)
    assert log.getvalue().count('legacy polarization uses lab-frame ray azimuth') == 1
    params.scireview.polarization.model = 'vector'
    filename = os.path.join(directory, 'synthetic-frame.pickle')
    easy_pickle.dump(filename, frame)
    log = io.StringIO()
    dataset_provenance([filename, filename], params, log)
    assert log.getvalue().count('Polarization vector:') == 1
    assert 'fraction=0.999 (default)' in log.getvalue()
    assert '(pickle)' in log.getvalue()
    params.scireview.polarization.normal = (0, 1, 0)
    params.scireview.polarization.fraction = 0.999
    log = io.StringIO()
    dataset_provenance([filename, filename], params, log)
    assert log.getvalue().count('Polarization vector:') == 1
    assert 'PHIL override' in log.getvalue()
    assert 'fraction=0.999 (PHIL)' in log.getvalue()
    assert '2021-01-01 to 2021-01-01' in log.getvalue()
    assert 'Warning: dxtbx default normal' in log.getvalue()

    missing_s1 = table.select(flex.bool(3, True))
    del missing_s1['s1']
    filename = os.path.join(directory, 'synthetic-missing-s1.refl')
    ExperimentList([experiment]).as_file(
      os.path.join(directory, 'synthetic-missing-s1.expt'))
    missing_s1.as_file(filename)
    for direct in (True, False):
      try:
        if direct:
          handler.organize_input(missing_s1, params, 'average', filename)
        else:
          dataset_provenance([filename], params, io.StringIO())
      except Sorry as error:
        assert 's1' in str(error) and 'missing' in str(error), str(error)
        assert 'Restore the s1 column' in str(error), str(error)
      else:
        raise AssertionError('Expected missing DIALS s1 diagnostic')


def exercise_consistency_fraction():
  """Check dominant-plane consistency at zero, half and full polarization."""
  from dxtbx.model import BeamFactory
  from prime.postrefine.polarization import factors, resolve

  params = master_phil.extract()
  params.scireview.polarization.model = 'vector'
  params.scireview.polarization.check_consistency = True
  rays = flex.vec3_double([(0.5, 0, -math.sqrt(0.75)),
                          (0, 0.5, -math.sqrt(0.75))])
  frame = dict(beam_s0=(0, 0, -1), s1_vec=[rays],
               beam_polarization_normal=(0, 1, 0))
  for fraction, consistent_hf in [(0., 0.), (0.5, 0.), (0.5, 1.), (1., 1.)]:
    params.scireview.polarization.fraction = fraction
    params.polarization_horizontal_fraction = consistent_hf
    metadata = resolve(frame, params)
    expected = (1-0.25*fraction, 0.75+0.25*fraction)
    assert approx_equal(factors(metadata), expected, eps=1e-12)
    if fraction != 0.5:
      params.polarization_horizontal_fraction = 1-consistent_hf
      try:
        resolve(frame, params)
      except Sorry as error:
        assert 'contradicts' in str(error), str(error)
      else:
        raise AssertionError('Expected fraction-aware consistency rejection')
  beam = BeamFactory.simple(1.)
  beam.set_polarization_normal((0, 1, 0))
  beam.set_polarization_fraction(0.)
  params.scireview.polarization.fraction = None
  params.polarization_horizontal_fraction = 0.
  assert approx_equal(factors(resolve({'s1': rays}, params, beam=beam)),
                      (1., 0.75), eps=1e-12)
  params.scireview.polarization.fraction = 1.
  params.polarization_horizontal_fraction = 1.
  assert approx_equal(factors(resolve({'s1': rays}, params, beam=beam)),
                      (0.75, 1.), eps=1e-12)


def exercise_legacy_warning():
  """Warn on the legacy DIALS default mismatch without changing factors."""
  from dxtbx.model import BeamFactory
  from prime.postrefine.polarization import resolve
  beam = BeamFactory.simple(1.)
  beam.set_polarization_normal((1, 0, 0))
  beam.set_polarization_fraction(0.999)
  params = master_phil.extract()
  params.scireview.polarization.model = 'legacy'
  log = io.StringIO()
  assert resolve({}, params, beam=beam, log=log) is None
  assert 'Warning:' in log.getvalue() and 'contradicts' in log.getvalue()
  assert 'model=vector' in log.getvalue()
  params.flag_LP_correction = False
  log = io.StringIO()
  resolve({}, params, beam=beam, log=log)
  assert not log.getvalue()
  params.flag_LP_correction = True
  params.polarization_horizontal_fraction = 0.
  log = io.StringIO()
  resolve({}, params, beam=beam, log=log)
  assert not log.getvalue()
  params.polarization_horizontal_fraction = 1.
  params.scireview.polarization.check_consistency = True
  try:
    resolve({}, params, beam=beam)
  except Sorry as error:
    assert 'contradicts' in str(error)
  else:
    raise AssertionError('Strict consistency did not stop')


if __name__ == '__main__':
  exercise()
  exercise_input_paths()
  exercise_consistency_fraction()
  exercise_legacy_warning()
  print('OK')
