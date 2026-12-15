"""Read explicit laboratory rays and slow/fast detector diagnostics."""
from dataclasses import dataclass
import math


@dataclass
class FrameGeometry:
  """Laboratory vectors, detector diagnostics and checked affine-fit errors.

  Vector fields are in inverse angstroms, positions in pixels or millimetres
  as named, and angles in radians. Pixel sizes are ordered (fast, slow).

  Attributes
  ----------
  input_type : str
    Explicit legacy or dials input route.
  s0 : tuple
    Incoming laboratory beam vector.
  s1 : flex.vec3_double
    Per-reflection diffracted laboratory beam vectors.
  alpha, azimuth : flex.double
    Folded and signed transverse lab-horizontal angles, respectively.
  affine_rms_mm, intercept_error_mm : float
    Legacy radial affine-fit RMS and centre offset; None for DIALS.
  prediction_max_error_px : float or None
    DIALS maximum radial exact-panel prediction error; None for legacy input.
  """
  input_type: str
  s0: tuple
  s1: object
  pred_slow_px: object
  pred_fast_px: object
  beam_slow_mm: float
  beam_fast_mm: float
  pixel_size_mm: tuple
  distance_mm: float
  alpha: object
  azimuth: object
  affine_rms_mm: float
  affine_rms_axis_mm: tuple
  intercept_error_mm: float
  fitted_beam_fast_slow_mm: tuple
  prediction_max_error_px: object = None


def read_geometry(frame, pixel_size_mm=None, experiment=None, input_name=None,
                  settings=None, log=None):
  """Read and validate one frame before any reflection selection.

  ConstructFrame stores mapped_predictions as (slow, fast) pixels, whereas
  xbeam/ybeam are (fast, slow) mm: serialtbx/util/construct_frame.py lines 140
  and 69 respectively. beam_s0 and s1_vec[0] are lab vectors in inverse
  angstroms. DIALS xyzcal.px is (fast, slow, scan); s1 and beam.get_s0() are
  lab vectors. These are stored predicted rays, not observed centroids.

  DIALS predictions are checked against exact intersections with their assigned
  detector panels. Legacy pickles lack those panel models: fit an approximate
  affine map and compare its intercept with the stored centre. Tilt and mixed
  panel-local coordinates can invalidate that approximation even for valid rays.
  Legacy limits default to 0.4 mm radial RMS/intercept and stop on failure;
  scireview.geometry allows explicit limits or warning mode. Required ray
  validation always stops on failure, never substitutes pixel-based rays.

  Parameters
  ----------
  frame : dict or DIALS reflection_table
    An unselected integration frame.
  pixel_size_mm : float, optional
    Legacy square-pixel size; otherwise use the stored pixel_size.
  experiment : dxtbx Experiment, optional
    DIALS model, or load the matching model using input_name.
  input_name : str, optional
    Input filename, also included in error messages.
  settings : PHIL extract, optional
    scireview.geometry diagnostic limits and legacy failure policy.
  log : writable stream, optional
    Destination for legacy diagnostic warnings; otherwise use Python warnings.

  Returns
  -------
  FrameGeometry
    Validated rays, folded horizontal alpha and explicit diagnostics.

  Raises
  ------
  libtbx.utils.Sorry
    Missing vectors, invalid geometry or a failed affine/intercept check.
  """
  import numpy as np
  from cctbx.array_family import flex
  from libtbx.utils import Sorry
  label = input_name or '<frame>'
  max_rms = 0.4 if settings is None else settings.max_affine_rms_mm
  max_intercept = 0.4 if settings is None else settings.max_intercept_error_mm
  max_prediction = 0.1 if settings is None else settings.max_prediction_error_px
  legacy_policy = 'stop' if settings is None else settings.legacy_on_failure
  for name, value in (('max_affine_rms_mm', max_rms),
                      ('max_intercept_error_mm', max_intercept),
                      ('max_prediction_error_px', max_prediction)):
    try:
      valid = math.isfinite(value) and value > 0
    except (TypeError, ValueError):
      valid = False
    if not valid:
      raise Sorry('scireview.geometry.%s requires a finite positive value '
                  '(got %s).' % (name, value))
  if legacy_policy not in ('stop', 'warn'):
    raise Sorry('scireview.geometry.legacy_on_failure must be stop or warn.')
  input_type = 'dials' if 'miller_index' in frame else 'legacy'
  if input_type == 'dials':
    if 's1' not in frame:
      raise Sorry('%s: geometry missing DIALS s1. Restore the s1 column '
                  'from matching integration output.' % label)
    if experiment is None:
      from prime.postrefine.polarization import experiments_for
      if input_name is None:
        raise Sorry('DIALS geometry requires an experiment or input filename.')
      experiment = experiments_for(input_name)[0]
    if len(experiment.detector) == 0:
      raise Sorry('%s: geometry requires a detector model.' % label)
    if len(experiment.detector) > 1 and 'panel' not in frame:
      raise Sorry('%s: multi-panel geometry requires reflection panel IDs.' % label)
    panel_ids = frame['panel'] if 'panel' in frame else flex.size_t(len(frame), 0)
    if any(panel_id >= len(experiment.detector) or panel_id < 0
           for panel_id in panel_ids):
      raise Sorry('%s: reflection panel IDs do not match the detector.' % label)
    if 'xyzcal.px' not in frame:
      raise Sorry('%s: geometry missing xyzcal.px predictions.' % label)
    panel = experiment.detector[0]
    s0 = experiment.beam.get_s0()
    s1 = frame['s1']
    pred_fast_px, pred_slow_px, _ = frame['xyzcal.px'].parts()
    beam_fast_mm, beam_slow_mm = panel.get_beam_centre(s0)
    pixel_sizes = panel.get_pixel_size()
    distance_mm = panel.get_distance()
    count = len(frame['miller_index'])
  else:
    missing = [key for key in ('beam_s0', 's1_vec')
               if key not in frame or frame[key] is None]
    if missing:
      raise Sorry('%s: geometry missing keys: %s. Reprocess with current '
                  'DIALS or wait for a separate converter tool; no fallback.' %
                  (label, ', '.join(missing)))
    required = ('mapped_predictions', 'xbeam', 'ybeam', 'distance', 'observations')
    missing = [key for key in required if key not in frame]
    if missing:
      raise Sorry('%s: geometry missing keys: %s.' % (label, ', '.join(missing)))
    s0 = frame['beam_s0']
    try:
      s1 = frame['s1_vec'][0]
      pred_slow_px, pred_fast_px = frame['mapped_predictions'][0].parts()
      count = frame['observations'][0].size()
    except (IndexError, TypeError, AttributeError) as error:
      raise Sorry('%s: invalid s1_vec or mapped_predictions: %s' % (label, error))
    beam_fast_mm, beam_slow_mm = frame['xbeam'], frame['ybeam']
    size = pixel_size_mm if pixel_size_mm is not None else frame.get('pixel_size')
    if size is None:
      raise Sorry('%s: Pixel size in millimeter is required. Set pixel_size_mm '
                  'or supply pixel_size in the integration pickle.' % label)
    pixel_sizes = (size, size)
    distance_mm = frame['distance']
  try:
    direction = np.asarray(s0, dtype=float)
    rays = s1.as_numpy_array()
    sizes = np.asarray(pixel_sizes, dtype=float)
    centre = np.asarray((beam_fast_mm, beam_slow_mm), dtype=float)
    positions = np.column_stack((pred_fast_px.as_numpy_array(),
                                 pred_slow_px.as_numpy_array())) * sizes
    distance_mm = float(distance_mm)
  except (ValueError, TypeError, AttributeError) as error:
    raise Sorry('%s: invalid numeric geometry: %s' % (label, error))
  if (direction.shape != (3,) or rays.shape != (count, 3)
      or positions.shape != (count, 2) or sizes.shape != (2,)
      or not all(np.isfinite(values).all() for values in
                 (direction, rays, sizes, centre, positions))
      or not math.isfinite(distance_mm) or distance_mm <= 0
      or np.any(sizes <= 0) or np.linalg.norm(direction) == 0):
    raise Sorry('%s: geometry requires finite rays, matching counts and '
                'positive pixel size/distance.' % label)
  direction = direction / np.linalg.norm(direction)
  horizontal = np.array((1., 0., 0.)) - direction[0] * direction
  if np.linalg.norm(horizontal) < 1e-12:
    raise Sorry('%s: lab-horizontal azimuth undefined for a horizontal beam.' % label)
  horizontal /= np.linalg.norm(horizontal)
  vertical = np.cross(horizontal, direction)
  along_beam = rays @ direction
  if np.any(along_beam <= 0):
    raise Sorry('%s: geometry requires forward, nonzero s1 rays.' % label)
  lab_x = rays @ horizontal
  lab_y = rays @ vertical
  rms = rms_axis = intercept_error = fitted_centre = None
  prediction_error = None
  if input_type == 'dials':
    prediction_error = 0.
    for ray, panel_id, fast, slow in zip(s1, panel_ids, pred_fast_px, pred_slow_px):
      try:
        exact_fast, exact_slow = experiment.detector[panel_id].get_ray_intersection_px(ray)
      except RuntimeError as error:
        raise Sorry('%s: cannot intersect s1 with panel %d: %s' %
                    (label, panel_id, error))
      error = math.hypot(exact_fast-fast, exact_slow-slow)
      if not math.isfinite(error):
        raise Sorry('%s: nonfinite panel ray intersection.' % label)
      prediction_error = max(prediction_error, error)
    if prediction_error > max_prediction:
      raise Sorry('%s: geometry panel prediction mismatch %.6g pixels exceeds '
                  '%.6g pixels; check s1, xyzcal.px and panel IDs.' %
                  (label, prediction_error, max_prediction))
  else:
    plane = distance_mm * np.column_stack((lab_x, lab_y)) / along_beam[:, None]
    design = np.column_stack((plane, np.ones(count)))
    fit, _, rank, _ = np.linalg.lstsq(design, positions, rcond=None)
    failures = []
    if rank != 3:
      failures.append('affine geometry check needs at least three noncollinear rays')
    else:
      residual = positions - design @ fit
      rms_axis = tuple(np.sqrt(np.mean(residual**2, axis=0)))
      rms = float(np.sqrt(np.mean(np.sum(residual**2, axis=1))))
      intercept_error = float(np.linalg.norm(fit[2] - centre))
      fitted_centre = tuple(fit[2])
      if rms > max_rms:
        failures.append('geometry affine residual %.6f mm exceeds %.6g mm' %
                        (rms, max_rms))
      if intercept_error > max_intercept:
        failures.append('geometry beam-centre intercept mismatch %.6f mm exceeds '
                        '%.6g mm; expected predictions (slow, fast) and centre '
                        '(fast, slow)' % (intercept_error, max_intercept))
    for failure in failures:
      message = ('%s: %s. The legacy affine approximation can fail for detector '
        'tilt or mixed panel-local coordinates, as well as swapped centre or '
        'reversed predictions. Check the source geometry; configure '
        'scireview.geometry limits or legacy_on_failure=warn explicitly.' %
        (label, failure))
      if legacy_policy == 'stop':
        raise Sorry(message)
      if log is not None:
        print('Warning: '+message, file=log)
      else:
        import warnings
        warnings.warn(message, UserWarning, stacklevel=2)
  return FrameGeometry(input_type, tuple(s0), s1, pred_slow_px, pred_fast_px,
    beam_slow_mm, beam_fast_mm, tuple(sizes), distance_mm,
    flex.double([math.atan2(abs(up), abs(right)) for right, up in zip(lab_x, lab_y)]),
    flex.double([math.atan2(up, right) for right, up in zip(lab_x, lab_y)]),
    rms, rms_axis, intercept_error, fitted_centre, prediction_error)
