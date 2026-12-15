"""Polarization metadata and the opt-in DIALS stills correction for PRIME."""
import math
import os


def _unit_vector(value, name):
  from scitbx.matrix import col
  from libtbx.utils import Sorry
  if len(value) != 3 or not all(math.isfinite(x) for x in value):
    raise Sorry('%s must be a finite 3-vector.' % name)
  vector = col(value)
  if vector.length() == 0:
    raise Sorry('%s must be nonzero.' % name)
  return vector.normalize()


def experiments_for(filename):
  """Read the matching experiment models without opening raw images.

  Parameters
  ----------
  filename : str
    Reflection filename, with a matching .expt or legacy experiments JSON.

  Returns
  -------
  ExperimentList
    The single experiment supported by PRIME's per-frame input path.
  """
  from dxtbx.model.experiment_list import ExperimentListFactory
  from libtbx.utils import Sorry
  stem = os.path.splitext(filename)[0]
  paths = [stem + '.expt', os.path.join(os.path.dirname(filename),
    os.path.basename(filename).split('_')[0] + '_refined_experiments.json')]
  for path in paths:
    if os.path.isfile(path):
      experiments = ExperimentListFactory.from_json_file(path, check_format=False)
      if len(experiments) != 1:
        raise Sorry('PRIME polarization requires one experiment per input file.')
      return experiments
  raise Sorry('Matching experiment file not found: ' + ' or '.join(paths))


def resolve(frame, params, beam=None, log=None):
  """Validate and resolve the polarization settings for one frame.

  Parameters
  ----------
  frame : mapping
    Legacy integration pickle or DIALS reflection table.
  params : PHIL extract
    PRIME parameters including scireview.polarization.
  beam : dxtbx beam, optional
    Experiment beam for a DIALS table.
  log : writable stream, optional
    Destination for provenance and consistency messages.

  Returns
  -------
  dict or None
    Vector correction inputs and provenance, or None for legacy/LP-off input.

  Raises
  ------
  Sorry
    Required metadata are missing, invalid or inconsistent.
  """
  from libtbx.utils import Sorry
  settings = params.scireview.polarization
  stored = (beam.get_polarization_normal() if beam is not None
            else frame.get('beam_polarization_normal'))
  s0 = beam.get_s0() if beam is not None else frame.get('beam_s0')
  source = '.expt' if beam is not None else 'pickle'
  warn_legacy = (beam is not None and settings.model == 'legacy'
                 and params.flag_LP_correction and not settings.check_consistency
                 and log is not None)
  if settings.check_consistency or warn_legacy:
    if stored is None:
      if log is not None:
        print('Polarization consistency: cannot verify; no stored normal.',
              file=log)
    else:
      normal = _unit_vector(stored, 'stored polarization normal')
      direction = _unit_vector(s0 if s0 is not None else (0, 0, -1), 's0')
      field = direction.cross(normal)
      fraction = settings.fraction
      if fraction is None and beam is not None:
        fraction = beam.get_polarization_fraction()
      # Old pickles omit the fraction: check their nominal polarization plane.
      if fraction is None:
        fraction = 1.0
      if not math.isfinite(fraction) or not 0 <= fraction <= 1:
        raise Sorry('scireview.polarization.fraction must be between 0 and 1.')
      horizontal = fraction*field[0]**2 + (1-fraction)*normal[0]**2
      vertical = fraction*field[1]**2 + (1-fraction)*normal[1]**2
      hf = params.polarization_horizontal_fraction
      if fraction != 0.5 and ((horizontal > vertical and hf < 0.5) or
                             (vertical > horizontal and hf > 0.5)):
        message = ('polarization_horizontal_fraction=%s contradicts the '
          'stored beam_polarization_normal=%s (fraction=%s).' %
          (hf, tuple(stored), fraction))
        if settings.check_consistency:
          raise Sorry(message + ' Set a consistent horizontal fraction or '
                      'disable scireview.polarization.check_consistency.')
        print('Warning: legacy DIALS '+message+' The configured horizontal '
              'fraction is unchanged. Set a consistent value or use '
              'scireview.polarization.model=vector to use beam metadata. '
              'Keep flag_LP_correction=False if lp was already applied.', file=log)

  if settings.model != 'vector' or not params.flag_LP_correction:
    return None
  s1 = frame['s1'] if beam is not None and 's1' in frame else None
  if beam is None and 's1_vec' in frame:
    s1 = frame['s1_vec'][0]
  missing = []
  if s0 is None:
    missing.append('beam_s0')
  if s1 is None:
    missing.append('s1' if beam is not None else 's1_vec')
  if stored is None and settings.normal is None:
    missing.append('beam_polarization_normal')
  if missing and beam is not None:
    raise Sorry('Vector polarization missing DIALS s1. Restore the s1 column '
                'from the matching integration output and .expt model. '
                'Both vector and legacy DIALS input require these rays; '
                'normal/fraction overrides cannot replace them.')
  if missing:
    raise Sorry('Vector polarization missing keys: %s. Use '
      'scireview.polarization.model=legacy with an explicit '
      'polarization_horizontal_fraction; or give scireview.polarization.normal '
      'and scireview.polarization.fraction. The latter requires the ray vectors '
      'beam_s0 and s1_vec; restore them if absent. No silent fallback.' %
      ', '.join(missing))
  normal = stored if settings.normal is None else settings.normal
  normal_source = source if settings.normal is None else 'PHIL override'
  fraction = settings.fraction
  fraction_source = 'PHIL'
  if fraction is None:
    if beam is None:
      raise Sorry('Legacy pickles store no polarization fraction; give an '
                  'explicit scireview.polarization.fraction.')
    fraction = beam.get_polarization_fraction()
    fraction_source = '.expt'
  if not math.isfinite(fraction) or not 0 <= fraction <= 1:
    raise Sorry('scireview.polarization.fraction must be between 0 and 1.')
  direction = _unit_vector(s0, 'beam_s0')
  normal = _unit_vector(normal, 'polarization normal')
  if abs(direction.dot(normal)) > 1e-7:
    raise Sorry('Polarization normal must be perpendicular to beam_s0.')
  result = dict(s0=s0, s1=s1, normal=tuple(normal), fraction=fraction,
                normal_source=normal_source, fraction_source=fraction_source)
  if log is not None:
    print('Polarization vector: normal=%s (%s); fraction=%s (%s).'
          % (result['normal'], normal_source, fraction, fraction_source), file=log)
  return result


def factors(metadata):
  """Return polarization factors using DIALS's stills LP implementation.

  Parameters
  ----------
  metadata : dict
    Validated inputs returned by resolve.

  Returns
  -------
  flex.double
    P factors by which intensity and sigma must be divided.
  """
  from cctbx.array_family import flex
  from dials.algorithms.integration import lp_correction
  from libtbx.utils import Sorry
  values = flex.double()
  for ray in metadata['s1']:
    _unit_vector(ray, 's1')
    lp = lp_correction(metadata['s0'], metadata['normal'],
                       metadata['fraction'], ray)
    if not math.isfinite(lp) or lp <= 0:
      raise Sorry('Polarization factor must be finite and positive.')
    values.append(1 / lp)
  return values


def dataset_provenance(filenames, params, log):
  """Validate inputs before correction and log dataset polarization once.

  Parameters
  ----------
  filenames : iterable of str
    Integrated per-frame input files.
  params : PHIL extract
    PRIME parameters.
  log : writable stream
    Destination for unique metadata and the known event date range.
  """
  import datetime
  import io
  import re
  from prime.postrefine.mod_input import read_frame
  settings = params.scireview.polarization
  messages = []
  dates = []
  unknown_dates = 0
  default_normal = False
  for filename in filenames:
    frame = read_frame(filename, params)
    if frame is None:
      continue
    beam = None
    if 'miller_index' in frame:
      beam = experiments_for(filename)[0].beam
      if settings.model == 'legacy':
        message = 'DIALS input: legacy polarization uses lab-frame ray azimuth when LP is on.'
        if message not in messages:
          messages.append(message)
    output = io.StringIO()
    metadata = resolve(frame, params, beam=beam, log=output)
    if metadata is not None:
      # Validate all rays before any worker can start applying corrections.
      factors(metadata)
      default_normal |= metadata['normal'] == (0, 1, 0)
    for message in output.getvalue().splitlines():
      if message not in messages:
        messages.append(message)
    if metadata is not None or settings.check_consistency:
      timestamp = frame.get('timestamp') if beam is None else None
      match = re.search(r'(20\d\d)[-_/]?(\d\d)[-_/]?(\d\d)', str(timestamp))
      if match:
        try:
          dates.append(datetime.date(*[int(x) for x in match.groups()]))
        except ValueError:
          unknown_dates += 1
      else:
        unknown_dates += 1
  for message in messages:
    print(message, file=log)
  if settings.model == 'vector' or settings.check_consistency:
    date_range = '%s to %s' % (min(dates), max(dates)) if dates else 'unknown'
    print('Polarization event date range: %s; unknown dates: %d.' %
          (date_range, unknown_dates), file=log)
    if default_normal and dates and max(dates) >= datetime.date(2020, 7, 1):
      print('Warning: dxtbx default normal (0,1,0) on July 2020 or later '
            'data; verify non-XTC reader beam metadata or set '
            'scireview.polarization.normal explicitly.', file=log)
