"""Regress fixed-parameter partiality-corrected I/sigma on five real frames.

Frozen geometry, selection, polarization and model parameters isolate partiality
from input preparation and refinement. Numerical errors, not CC alone, gate the
test: even a uniform scale error can have perfect correlation.
"""
import hashlib
import json
from pathlib import Path


def _evaluate(data, params):
  import numpy as np
  from cctbx import uctbx
  from cctbx.array_family import flex
  from cctbx.crystal_orientation import crystal_orientation
  from prime.postrefine.mod_partiality import partiality_handler

  handler = partiality_handler()
  orientation = crystal_orientation(tuple(params['reciprocal_matrix']), True)
  partiality, _, rs, rh = handler.calc_partiality_anisotropy_set(
    uctbx.unit_cell(params['unit_cell']), params['rotx'], params['roty'],
    flex.miller_index([tuple(int(x) for x in h) for h in data['hkl']]),
    params['ry'], params['rz'], params['r0'], params['re'], params['nu'],
    flex.double(data['two_theta']), flex.double(data['alpha']),
    params['wavelength'], orientation, flex.double(data['dx']),
    flex.double(data['dy']), params['detector_distance_mm'],
    params['model'], params['beam_divergence'])
  result = dict(row_id=data['row_id'], hkl=data['hkl'],
    partiality=np.asarray(partiality), rs=np.asarray(rs), rh=np.asarray(rh),
    keep=np.asarray(partiality) >= params['partiality_min'])
  for source, target in [('I_input', 'I_full'), ('sigma_input', 'sigma_full')]:
    result[target] = np.asarray(handler.calc_full_refl(
      flex.double(data[source]), flex.double(data['stol_sq']),
      params['G'], params['B'], partiality, rs,
      flag_volume_correction=params['flag_volume_correction']))
  return result


def _check(reference, candidate, tag):
  import numpy as np

  # row_id/hkl check fixture consistency; keep is computed by the candidate.
  for field in ('row_id', 'hkl', 'keep'):
    np.testing.assert_array_equal(reference[field], candidate[field],
                                  err_msg=tag+' '+field)
  p = candidate['partiality']
  assert ((p > 0) & (p <= 1)).all(), tag+' partiality outside (0, 1]'
  for field in ('partiality', 'rs', 'rh', 'I_full', 'sigma_full'):
    expected, actual = reference[field], candidate[field]
    assert actual.shape == expected.shape, tag+' '+field+' shape'
    assert np.isfinite(actual).all(), tag+' '+field+' is nonfinite'
    if field in ('I_full', 'sigma_full'):
      expected = expected[reference['keep']]
      actual = actual[reference['keep']]
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12,
                               err_msg=tag+' '+field)


def _metrics(reference, candidate):
  import numpy as np

  difference = candidate-reference
  return dict(CC=float(np.corrcoef(reference, candidate)[0, 1]),
    slope=float(np.dot(reference, candidate)/np.dot(reference, reference)),
    relative_RMS=float(np.linalg.norm(difference)/np.linalg.norm(reference)),
    max_absolute=float(np.max(np.abs(difference))),
    exact=bool(np.array_equal(reference, candidate)))


def _exercise_negative_controls(reference):
  import numpy as np

  for field in ('I_full', 'keep'):
    changed = {key: value.copy() for key, value in reference.items()}
    if field == 'I_full':
      changed[field] *= 1.001
      keep = reference['keep']
      cc = np.corrcoef(reference[field][keep], changed[field][keep])[0, 1]
      assert cc > 1-1e-12, cc
    else:
      changed[field][0] = not changed[field][0]
    try:
      _check(reference, changed, 'synthetic '+field)
    except AssertionError:
      pass
    else:
      raise AssertionError('Failed to detect synthetic '+field+' change')


def exercise():
  """Check real-frame corrections against frozen arrays without refinement.

  Returns
  -------
  None
      Raises AssertionError on data corruption or a numerical regression.
  """
  import tarfile
  import numpy as np
  import prime

  print('prime.__file__ =', prime.__file__)
  directory = Path(__file__).resolve().parent/'data'/'partiality_run47'
  manifest = json.loads((directory/'manifest.json').read_text())
  archive_path = directory/manifest['original_archive']['file']
  assert hashlib.sha256(archive_path.read_bytes()).hexdigest() == (
    manifest['original_archive']['sha256']), 'Original archive hash mismatch'
  # Preserve original pickle bytes without importing DIALS or unpickling data.
  with tarfile.open(archive_path, 'r:gz') as archive:
    assert sorted(archive.getnames()) == sorted(
      frame['original_pickle']['file'] for frame in manifest['frames'])
    for frame in manifest['frames']:
      source = frame['original_pickle']
      content = archive.extractfile(source['file']).read()
      assert hashlib.sha256(content).hexdigest() == source['sha256'], (
        source['file']+' hash mismatch')
  pooled_reference, pooled_candidate = [], []
  count = 0
  for frame in manifest['frames']:
    path = directory/frame['fixture']
    assert hashlib.sha256(path.read_bytes()).hexdigest() == (
      frame['fixture_sha256']), frame['tag']+' fixture hash mismatch'
    with np.load(path, allow_pickle=False) as stored:
      data = {key: stored[key].copy() for key in stored.files}
    reference = {key[len('expected_'):]: value
      for key, value in data.items() if key.startswith('expected_')}
    candidate = _evaluate(data, frame['params'])
    _check(reference, candidate, frame['tag'])
    keep = reference['keep']
    assert int(keep.sum()) == frame['retained_rows'], frame['tag']
    count += int(keep.sum())
    print(frame['tag'], json.dumps({field: _metrics(
      reference[field][keep], candidate[field][keep])
      for field in ('I_full', 'sigma_full')}, sort_keys=True))
    pooled_reference.append(reference['I_full'][keep])
    pooled_candidate.append(candidate['I_full'][keep])
    _exercise_negative_controls(reference)
  assert count == manifest['retained_rows'], count
  print('pooled I', json.dumps(_metrics(np.concatenate(pooled_reference),
    np.concatenate(pooled_candidate)), sort_keys=True))
  print('reflections:', count, '; synthetic scale/mask controls: PASS')


if __name__ == '__main__':
  exercise()
  print('OK')
