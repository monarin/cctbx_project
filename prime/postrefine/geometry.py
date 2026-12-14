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
    Radial affine-fit RMS and distance from fitted to stored beam centre.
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


def read_geometry(frame, pixel_size_mm=None, experiment=None, input_name=None):
  """Read and validate one frame before any reflection selection.

  ConstructFrame stores mapped_predictions as (slow, fast) pixels, whereas
  xbeam/ybeam are (fast, slow) mm: serialtbx/util/construct_frame.py lines 140
  and 69 respectively. beam_s0 and s1_vec[0] are lab vectors in inverse
  angstroms. DIALS xyzcal.px is (fast, slow, scan); s1 and beam.get_s0() are
  lab vectors. Stored predictions are used only for the affine diagnostic.

  Fit fast/slow millimetres to rays projected on the plane perpendicular to
  the beam at distance_mm. The intercept must agree with the stored centre.
  Axis permutations can leave the fit residual small while moving its
  intercept. Both radial RMS and intercept distance must be <= 0.4 mm; these
  limits were checked on seven run-47 development inputs, not arbitrary tilts.
  Failure stops the input, never substitutes a pixel-based ray estimate.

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
    if len(experiment.detector) != 1:
      raise Sorry('%s: geometry self-check requires a single detector panel.' % label)
    if 'panel' in frame and any(panel != 0 for panel in frame['panel']):
      raise Sorry('%s: reflection panel IDs do not match the single panel.' % label)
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
    pixel_sizes = (size, size)
    distance_mm = frame['distance']
  try:
    direction = np.asarray(s0, dtype=float)
    rays = np.asarray(s1, dtype=float)
    sizes = np.asarray(pixel_sizes, dtype=float)
    centre = np.asarray((beam_fast_mm, beam_slow_mm), dtype=float)
    positions = np.column_stack((pred_fast_px, pred_slow_px)) * sizes
    distance_mm = float(distance_mm)
  except (ValueError, TypeError) as error:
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
  plane = distance_mm * np.column_stack((lab_x, lab_y)) / along_beam[:, None]
  design = np.column_stack((plane, np.ones(count)))
  fit, _, rank, _ = np.linalg.lstsq(design, positions, rcond=None)
  if rank != 3:
    raise Sorry('%s: affine geometry check needs at least three '
                'noncollinear rays.' % label)
  residual = positions - design @ fit
  rms_axis = np.sqrt(np.mean(residual**2, axis=0))
  rms = float(np.sqrt(np.mean(np.sum(residual**2, axis=1))))
  intercept_error = float(np.linalg.norm(fit[2] - centre))
  if rms > 0.4:
    raise Sorry('%s: geometry affine residual %.6f mm exceeds 0.4 mm; '
                'check s1/prediction correspondence and detector tilt.' % (label, rms))
  if intercept_error > 0.4:
    raise Sorry('%s: geometry beam-centre intercept mismatch %.6f mm exceeds '
                '0.4 mm; expected predictions (slow, fast) and centre '
                '(fast, slow). Check swapped beam centre or reversed '
                'predictions.' % (label, intercept_error))
  return FrameGeometry(input_type, tuple(s0), s1, pred_slow_px, pred_fast_px,
    beam_slow_mm, beam_fast_mm, tuple(sizes), distance_mm,
    flex.double([math.atan2(abs(up), abs(right)) for right, up in zip(lab_x, lab_y)]),
    flex.double([math.atan2(up, right) for right, up in zip(lab_x, lab_y)]),
    rms, tuple(rms_axis), intercept_error, tuple(fit[2]))
