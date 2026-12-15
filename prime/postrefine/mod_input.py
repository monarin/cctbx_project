from __future__ import division, print_function, absolute_import

"""read PRIME input"""
#Define exceptions
class ReadInputError(Exception): pass
class InvalidData(ReadInputError): pass
class InvalidCrystalSystem(ReadInputError): pass
class InvalidPixelSize(ReadInputError): pass
class InvalidRunNo(ReadInputError): pass
class InvalidNumberOfResidues(ReadInputError): pass

import iotbx.phil
from libtbx.utils import Usage, Sorry
import sys, os, shutil, glob, tarfile
from six.moves import cPickle as pickle

master_phil = iotbx.phil.parse("""
data = None
  .type = path
  .multiple = True
  .help = "Directory, glob or list of integrated frames, or a .refl file. \
    Repeat to specify additional inputs; .refl files need matching models."
  .style = input_list
run_no = None
  .type = path
  .help = Run no. is used as folder name that stores output files.
  .optional = False
  .alias = Output folder
  .style = path:folder
title = None
  .type = str
  .help = Title of the run.
  .multiple = False
  .alias = Description
icering
  .help = "Allowing exclusion of icering."
  .alias = Exclude ice rings
  .style = grid:auto has_scope_switch
{
  flag_on = False
    .type = bool
    .help = Turn this flag on to allow exclusion of icering.
    .style = scope_switch
  d_upper = 3.9
    .type = float
    .help = Minimum resolution.
  d_lower = 3.85
    .type = float
    .help = Maximum resolution.
}
scale
  .help = "Parameters used to generate mean-intensity scaled reference set."
  .alias = Initial Scaling Parameters
{
  d_min = 0.1
    .type = float
    .help = Minimum resolution.
    .alias = High resolution limit
  d_max = 99
    .type = float
    .help = Maximum resolution.
    .alias = Low resolution limit
  sigma_min = 1.5
    .type = float
    .help = Minimum I/sigI cutoff.
    .alias = Minimum I/sigI
}
postref
  .help = Post-refinement parameters
  .alias = Post-refinement Parameters
{
  residual_threshold = 5
    .type = float
    .help = Percent increase in residual allowed during microcycle.
    .alias = Residual threshold
  residual_threshold_xy = 5
    .type = float
    .help = Percent increase in sum of squared ray residuals allowed during sequential microcycles. Ray residuals are in inverse Angstrom and the sum is in inverse Angstrom squared. Inactive for allparams refinement.
    .alias = Residual XY threshold
  scale
    .help = Scale factors
    .style = grid:auto
    .alias = Scale factors
  {
    d_min = 0.1
      .type = float
      .help = Minimum resolution.
      .alias = High resolution limit
    d_max = 99
      .type = float
      .help = Maximum resolution.
      .alias = Low resolution limit
    sigma_min = 1.5
      .type = float
      .help = Minimum I/sigI cutoff.
      .alias = Minimum I/sigI
    partiality_min = 0.1
      .type = float
      .help = Minimum partiality cutoff.
      .alias = Minimum partiality
  }
  crystal_orientation
    .help = Crystal orientations
    .alias = Crystal Orientation
    .style = grid:auto has_scope_switch
    .expert_level = 1
  {
    flag_on = True
      .type = bool
      .help = Set to False to turn post-refinement in this section off.
      .alias = Refine crystal orientation
      .style = scope_switch
    d_min = 0.1
      .type = float
      .help = Minimum resolution.
      .alias = High resolution limit
    d_max = 99
      .type = float
      .help = Maximum resolution.
      .alias = Low resolution limit
    sigma_min = 1.5
      .type = float
      .help = Minimum I/sigI cutoff.
      .alias = Minimum I/sigI
    partiality_min = 0.1
      .type = float
      .help = Minimum partiality cutoff.
      .alias = Minimum partiality
  }
  reflecting_range
    .help = Reflecting range
    .alias = Reflecting Range
    .style = grid:auto has_scope_switch
    .expert_level = 1
  {
    flag_on = True
      .type = bool
      .help = Set to False to turn post-refinement in this section off.
      .alias = Refine reflecting range
      .style = scope_switch
    d_min = 0.1
      .type = float
      .help = Minimum resolution.
      .alias = High resolution limit
    d_max = 99
      .type = float
      .help = Maximum resolution.
      .alias = Low resolution limit
    sigma_min = 1.5
      .type = float
      .help = Minimum I/sigI cutoff.
      .alias = Minimum I/sigI
    partiality_min = 0.1
      .type = float
      .help = Minimum partiality cutoff.
      .alias = Minimum partiality
  }
  unit_cell
    .help = Unit-cell dimensions
    .alias = Unit Cell Dimensions
    .style = grid:auto has_scope_switch
    .expert_level = 1
  {
    flag_on = True
      .type = bool
      .help = Set to False to turn post-refinement in this section off.
      .style = scope_switch
    d_min = 0.1
      .type = float
      .help = Minimum resolution.
      .alias = High resolution limit
    d_max = 99
      .type = float
      .help = Maximum resolution.
      .alias = Low resolution limit
    sigma_min = 1.5
      .type = float
      .help = Minimum I/sigI cutoff.
      .alias = Minimum I/sigI
    partiality_min = 0.1
      .type = float
      .help = Minimum partiality cutoff.
      .alias = Minimum partiality
    uc_tolerance = 5
      .type = float
      .help = Unit-cell tolerance in percent.
      .alias = Unit cell tolerance (%)
  }
  allparams
    .help = All parameters
    .alias = Refine All Parameters
    .style = grid:auto has_scope_switch
    .expert_level = 1
  {
    flag_on = True
      .type = bool
      .help = Set to True to refine all parameters together.
      .style = scope_switch
    d_min = 0.1
      .type = float
      .help = Minimum resolution.
      .alias = High resolution limit
    d_max = 99
      .type = float
      .help = Maximum resolution.
      .alias = Low resolution limit
    sigma_min = 1.5
      .type = float
      .help = Minimum I/sigI cutoff.
      .alias = Minimum I/sigI
    partiality_min = 0.1
      .type = float
      .help = Minimum partiality cutoff.
      .alias = Minimum partiality
    uc_tolerance = 5
      .type = float
      .help = Unit-cell tolerance in percent.
      .alias = Unit cell tolerance (%)
  }
}
merge
  .help = "Parameters used in merging"
  .alias = Merging Parameters
{
  d_min = 0.1
    .type = float
    .help = Minimum resolution.
    .alias = High resolution limit
  d_max = 99
    .type = float
    .help = Maximum resolution.
    .alias = Low resolution limit
  sigma_min = -3.0
    .type = float
    .help = Minimum I/sigI cutoff.
    .help = Minimum I/sigI
  partiality_min = 0.1
    .type = float
    .help = Minimum partiality cutoff.
    .alias = Minimum partiality
  uc_tolerance = 5
    .type = float
    .help = Unit-cell tolerance in percent.
    .alias = Unit cell tolerance (%)
  match_resolution = True
    .type = bool
    .help = GUI only: when True, merging resolution limits will be applied to \
            all post-refinement operations
    .alias = Use general resolution limits
}
target_unit_cell = None
  .type = unit_cell
  .help = Target unit-cell parameters are used to discard outlier cells.
  .optional = False
  .alias = Target Unit Cell
flag_override_unit_cell = False
  .type = bool
  .help = Set to True to overide unit cell in observations with the target cell.
target_space_group = None
  .type = space_group
  .help = Target space group.
  .optional = False
  .alias = Target Space Group
target_anomalous_flag = False
  .type = bool
  .help = Target anomalous flag (False = Not anomalous data)
  .optional = False
  .alias = Anomalous
flag_weak_anomalous = False
  .type = bool
  .help = Set to True to indicate that you have weak anomalous signal.
target_crystal_system = None Triclinic Monoclinic Orthorhombic Tetragonal Trigonal Hexagonal Cubic
  .type = choice
  .help = Target crystal system
  .optional = True
  .alias = Crystal System
n_residues = None
  .type = int
  .help = No. of amino acid residues.
  .alias = No. residues
indexing_ambiguity
  .help = "Parameters used in resolving indexing ambiguity"
{
  mode = Auto
    .type = str
    .help = Set to Forced to solve pseudo-twinning.
  index_basis_in = None
    .type = path
    .help = Pickle file with basis solution or an mtz file of an isomorphous structure.
  assigned_basis = None
    .multiple = True
    .type = str
    .help = Specify list of basis formats for pseudo-twinning.
  d_min = 3.0
    .type = float
    .help = In case index_basis_in given is an mtz file, you can pecify minimum resolution used to calculate correlation with the given mtz file.
  d_max = 10.0
    .type = float
    .help = In case index_basis_in given is an mtz file, you can pecify maximum resolution used to calculate correlation with the given mtz file.
  sigma_min = 1.5
    .type = float
    .help = Minimum I/sigI cutoff.
  n_sample_frames = 300
  .type = int
  .help = No. of frames used in scoring r_matrix. Images (n_selected_frames) with the highest score will be used in the Brehm & Diederichs algorithm.
  n_selected_frames = 100
  .type = int
  .help = No. of frames used in Auto solution mode. The rest of the frame data will be determined against this merged dataset.
}
hklisoin = None
  .type = path
  .help = Mtz file for the calculation of CCiso
hklrefin = None
  .type = path
  .help = Mtz file used as a reference in post-refinement.
  .expert_level = 1
flag_plot = False
  .type = bool
  .help = Normal plots.
  .expert_level = 1
flag_plot_expert = False
  .type = bool
  .help = Expert plots.
  .expert_level = 2
n_postref_cycle = 3
  .type = int
  .help = No. of cycles for post-refinement.
n_postref_sub_cycle = 1
  .type = int
  .help = No. of cycles for the least-squares minimization in post-refinement.
  .expert_level = 1
n_rejection_cycle = 1
  .type = int
  .help = No. of cycles for the outlier rejection.
  .expert_level = 1
sigma_rejection = 5
  .type = float
  .help = Sigma level for outlier rejection.
  .expert_level = 1
n_bins = 20
  .type = int
  .help = No. of bins used to report statistics.
pixel_size_mm = None
  .type = float
  .help = Pixel size in mm. (MAR = 0.079346)
  .optional = False
  .alias = Pixel Size
frame_accept_min_cc = 0.25
  .type = float
  .help = CC cut-off for the rejection of frames before merging.
flag_apply_b_by_frame = True
  .type = bool
  .help = Set to False to dismiss B-factor checking.
  .expert_level = 2
flag_monte_carlo = False
  .type = bool
  .help = Set to True to turn on Monte-Carlo merge w/o partiality correction. Use n_postref_cycle=0 to output the merged mtz file without post-refinement and partiality correction.
  .expert_level = 2
b_refine_d_min = 99
  .type = float
  .help = Minimum resolution.
  .expert_level = 2
partiality_model = Lorentzian
  .type = str
  .help = Your choice of partiality model: Lorentzian (default), Voigt (in beta test), Lognormal (in beta test).
  .expert_level = 2
flag_LP_correction = True
  .type = bool
  .help = Do polarization correction.
  .expert_level = 2
flag_volume_correction = True
  .type = bool
  .help = Do volume correction.
  .expert_level = 2
flag_beam_divergence = False
  .type = bool
  .help = Default is not to refine beam divergence. Set to True to allow gammaX and gammaY refinement.
  .expert_level = 2
n_processors = 32
  .type = int
  .help = No. of processing units
  .optional = True
  .alias = No. processors
gamma_e = 0.003
  .type = float
  .help = Initial spread of the energy spectrum (1/Angstrom).
  .expert_level = 2
voigt_nu = 0.5
  .type = float
  .help = If select Voigt for partiality model, the voigt_nu parameter determines the Lorentzian and Gaussian component of the function (0.0 [Lorentzian]<= voigt_nu <= 1.0 [Gaussian]). The default value is 0.5 and will be refined in the run.
  .expert_level = 2
polarization_horizontal_fraction = 1.0
  .type = float
  .help = Deprecated legacy correction parameter. Use scireview.polarization.model=vector (default) for beam metadata. Fraction along lab horizontal, projected perpendicular to the beam. Also used by the optional check_consistency guard. See prime/docs/polarization_geometry.md.
  .expert_level = 2
scireview {
  geometry {
    max_affine_rms_mm = 0.4
      .type = float(value_min=0)
      .help = Legacy approximate affine radial RMS limit in mm. Tilt or mixed panel-local coordinates can exceed it despite valid rays.
    max_intercept_error_mm = 0.4
      .type = float(value_min=0)
      .help = Legacy fitted-intercept distance limit in mm. Check slow/fast order and detector geometry before overriding.
    legacy_on_failure = *stop warn
      .type = choice
      .help = Action for legacy affine/intercept diagnostics only. Required ray validation always stops on failure.
    max_prediction_error_px = 0.1
      .type = float(value_min=0)
      .help = Maximum DIALS radial prediction error in pixels against exact intersections with the assigned detector panels.
  }
  polarization {
    model = legacy *vector
      .type = choice
      .help = Polarization correction model. See prime/docs/polarization_geometry.md.
    fraction = None
      .type = float
      .help = DIALS polarization fraction (0.5 unpolarized). None uses the .expt beam fraction or 0.999 for pickles without a stored fraction (logged as default). See prime/docs/polarization_geometry.md.
    normal = None
      .type = floats(size=3)
      .help = Override the polarization plane normal in the lab frame. See prime/docs/polarization_geometry.md.
    check_consistency = False
      .type = bool
      .help = Stop if the stored normal contradicts the horizontal fraction. See prime/docs/polarization_geometry.md.
  }
}
flag_output_verbose = False
  .type = bool
  .help = Output full detail of the refinement results.
  .expert_level = 1
flag_replace_sigI = False
  .type = bool
  .help = Replace to experimental errors I with sqrt(I).
  .expert_level = 2
percent_cone_fraction = 5.0
  .type = float
  .help = Perent used to select reflections inside a cone centering on each crystal axis.
  .expert_level = 2
isoform_name = None
  .type = str
  .help = Use this isoform.
  .expert_level = 1
flag_hush = False
  .type = bool
  .help = Set to true to hush all the disc and elaboarated stats. operations.
  .expert_level = 1
timeout_seconds = 300
  .type = int
  .help = Time limits used when queing system is activated.
  .expert_level = 1
  .alias = Queue timeout (sec)
queue
  .help = "Parameters used for submitting jobs to queuing system."
  .alias = Multiprocessing options
{
  mode = None
    .type = str
    .help = Queing system type. Only bsub is available now.
  qname = psanaq
    .type = str
    .help = For system with queue name, specify your queue name here. For LCLS users, primary queue is the default value while high priority queue at NEH and FEH are psnehhiprioq and psfehhiprioq.
    .alias = Queue
  n_nodes = 12
    .type = int
    .help = No. of nodes used.
    .alias = No. of nodes
}
isoform_cluster
  .help = "Parameters used in clustering isoform"
  .alias = Isoform Clustering
{
  n_clusters = 2
    .type = int
    .help = No. of expected isoforms.
    .alias = No of isoforms
  isorefin = None
    .multiple = True
    .type = path
    .help = Specify list of mtz files for identifying isoform clusters. Note that n_clusters will be replaced with no. of items in this list.
    .alias = Reference data (MTZ)
  d_min = 3.0
    .type = float
    .help = High resolution limit used in the calculation of r_metric.
    .alias = High resolution limit
  d_max = 10.0
    .type = float
    .help = Low resolution limit used in the calculation of r_metric.
    .alias = Low resolution limit
  sigma_min = 1.5
    .type = float
    .help = Minimum I/sigI cutoff.
    .alias = Minimum I/sigI
  n_sample_frames = 300
    .type = int
    .help = No. of frames used in scoring r_matrix. Images (n_selected_frames) with the highest score will be used in the Brehm & Diederichs algorithm.
    .alias = No. of sample frames
  n_selected_frames = 100
    .type = int
    .help = No. of frames used in Auto solution mode. The rest of the frame data will be determined against this merged dataset.
    .alias = No. of selected frames
}
rejections = None
  .type = str
  .help = Dict of integration filenames and their rejected miller indices.
""")

txt_help = """**************************************************************************************************

Prime: post-refinement and merging.

For more detail and citation, see Enabling X-ray free electron laser crystallography
for challenging biological systems from a limited number of crystals
"DOI: https://doi.org/10.7554/eLife.05421".

Usage: prime.postrefine parameter.phil

With this command, you can specify all parameters required by prime in your parameter.phil file.
To obtain the template of these parameters, you can perform a dry run (simply run prime.postrefine).
You can then change the values of the parameters.

For feedback, please contact monarin@stanford.edu.

**************************************************************************************************

List of available parameters:
"""

def process_input(argv=None, flag_mkdir=True):
  user_phil = []
  if argv == None:
    master_phil.show()
    raise Usage("Use the above list of parameters to generate your input file (.phil). For more information, run prime.postrefine -h.")
  else:
    for arg in argv:
      if os.path.isfile(arg):
        user_phil.append(iotbx.phil.parse(open(arg).read()))
      elif (os.path.isdir(arg)) :
        user_phil.append(iotbx.phil.parse("""data=\"%s\" """ % arg))
      else :
        if arg == '--help' or arg == '-h':
          print (txt_help)
          master_phil.show(attributes_level=1)
          raise Usage("Run prime.run to generate a list of initial parameters.")
        else:
          try:
            user_phil.append(iotbx.phil.parse(arg))
          except RuntimeError as e :
            raise Sorry("Unrecognized argument '%s' (error: %s)" % (arg, str(e)))
  #setup phil parameters
  working_phil = master_phil.fetch(sources=user_phil)
  params = working_phil.extract()
  if not params.data:
    raise InvalidData("Error: Data is required. Please specify path to your data folder (data=/path/to/integration/results).")

  #check target_crystal_system
  crystal_system_dict = {'Triclinic': 0, 'Monoclinic': 0, 'Orthorhombic': 0, 'Tetragonal': 0, 'Trigonal': 0, 'Hexagonal': 0, 'Cubic':0}
  if params.target_crystal_system is not None:
    if params.target_crystal_system not in crystal_system_dict:
      raise InvalidCrystalSystem("Error: Invalid input target_crystal_system. Please choose following options: Triclinic, Monoclinic, Orthorhombic, Tetragonal, Trigonal, Hexagonal, or Cubic.")

  #check n_residues
  if not params.n_residues:
    raise InvalidNumberOfResidues("Error: Number of residues is required. Please specify number of residues of your structure in asymmetric unit (n_residues = xxx).")

  # Check geometry before workers or output-directory creation, even with LP off.
  import io
  from prime.postrefine.geometry import read_geometry
  geometry_log = io.StringIO()
  if flag_mkdir:
    for filename in read_pickles(params.data):
      frame = read_frame(filename, params)
      if frame is None:
        continue
      geometry = read_geometry(frame, params.pixel_size_mm, input_name=filename,
                               settings=params.scireview.geometry, log=geometry_log)
      if params.pixel_size_mm is None:
        params.pixel_size_mm = geometry.pixel_size_mm[0]
      if geometry.input_type == 'dials':
        print('Geometry %s: exact panel prediction max %.6g pixels.' %
              (filename, geometry.prediction_max_error_px), file=geometry_log)
      else:
        print('Geometry %s: radial RMS %s mm; centre offset %s mm; '
              '|beam_fast-beam_slow| %.6f mm.' %
              (filename, geometry.affine_rms_mm, geometry.intercept_error_mm,
               abs(geometry.beam_fast_mm-geometry.beam_slow_mm)), file=geometry_log)


  #check pixel_size
  if not params.pixel_size_mm:
    #look in the new integration pickle format (2016-08-05)
    try:
      frame_files = read_pickles(params.data)
      frame_0 = frame_files[0]
      int_pickle = read_frame(frame_0, params)
      params.pixel_size_mm = int_pickle['pixel_size']
      print ('Info: Found pixel size in the integration pickles (override pixel_size_mm=%10.8f)'%(params.pixel_size_mm))
    except Exception:
      raise InvalidPixelSize("Error: Pixel size in millimeter is required. Use cctbx.image_viewer to view one of your images and note down the value (e.g. for marccd, set pixel_size_mm=0.079346).")

  #check sigma rejection
  if params.sigma_rejection < 5:
      print("Warning: sigma below 5 will result in discarding too many reflections")

  # Validate polarization before any indexing or refinement applies it.
  from prime.postrefine.polarization import dataset_provenance
  polarization_log = io.StringIO()
  if flag_mkdir:
    dataset_provenance(read_pickles(params.data), params, polarization_log)

  #generate run_no folder
  if not params.run_no:
    #use default name
    default_run = 'Prime_Run_'
    all_runs = glob.glob(default_run+'*')
    new_run_no = 1
    if all_runs: new_run_no = max([int(run_no.split('_')[-1]) for run_no in all_runs])+1
    params.run_no = default_run+str(new_run_no)
  elif os.path.exists(params.run_no):
    print ("Warning: run number %s already exists."%(params.run_no))
    run_overwrite = raw_input('Overwrite?: N/Y (Enter for default)')
    if run_overwrite == 'Y':
      shutil.rmtree(params.run_no)
    else:
      raise InvalidRunNo("Error: Run number exists. Please specifiy different run no.")

  #make result folders
  if flag_mkdir:
    os.makedirs(params.run_no)
    os.makedirs(params.run_no+'/index_ambiguity')
    os.makedirs(params.run_no+'/isoform_cluster')
    os.makedirs(params.run_no+'/stats')

  #capture input read out by phil
  from six.moves import cStringIO as StringIO
  class Capturing(list):
    def __enter__(self):
      self._stdout = sys.stdout
      sys.stdout = self._stringio = StringIO()
      return self
    def __exit__(self, *args):
      self.extend(self._stringio.getvalue().splitlines())
      sys.stdout = self._stdout

  with Capturing() as output:
    working_phil.show()

  txt_out = 'prime.postrefine input:\n'
  for one_output in output:
    txt_out += one_output + '\n'

  txt_out += geometry_log.getvalue() + polarization_log.getvalue()
  return params, txt_out

def read_pickles(data):
  frame_files = []
  tar_files = []
  for p in data:
    is_tar = False
    if p.find('tar') >= 0: is_tar = True
    if os.path.isdir(p) == False:
      if os.path.isfile(p):
        if p.endswith('.refl'):
          file_list = [p]
        else:
          #read all file paths in the given input file
          with open(p,'r') as f: file_list = f.read().splitlines()
      else:
        # p is a glob
        file_list = glob.glob(p)
    else:
      file_list = glob.glob(os.path.join(p,'*'))
    frame_files.extend(file_list)
  # DIALS model companions describe frames; they are not integration inputs.
  model_files = set()
  for filename in frame_files:
    if filename.endswith('.refl'):
      model_files.add(os.path.splitext(filename)[0] + '.expt')
      model_files.add(os.path.join(os.path.dirname(filename),
        os.path.basename(filename).split('_')[0] + '_refined_experiments.json'))
  frame_files = [filename for filename in frame_files
                 if filename not in model_files]
  if len(frame_files) == 0:
    raise InvalidData("Error: no integration results found in the specified data parameter.")
  if not is_tar: return frame_files
  #take care of tar files
  for tar_filename in frame_files:
    tarf = tarfile.open(name=tar_filename, mode='r')
    for myindex in range(len(tarf.getmembers())):
      tar_files.append(tar_filename+':ind'+str(myindex))
  return tar_files

def read_frame(frame_file, iparams=None):
  '''
  A frame_file can be .pickle or .tar:ind#no.
  Read accordingly and return integration pickle
  '''
  observations_pickle = None
  if iparams is not None and frame_file.endswith('.refl'):
    from dials.array_family import flex
    return flex.reflection_table.from_file(frame_file)
  try:
    if frame_file.endswith('.pickle'):
      observations_pickle = pickle.load(open(frame_file,"rb"))
    else:
      tar_filename, tar_index = frame_file.split(':ind')
      tarf = tarfile.open(name=tar_filename, mode='r')
      tar_member = tarf.extractfile(member=tarf.getmembers()[int(tar_index)])
      observations_pickle = pickle.load(tar_member)
  except Exception:
    print ("Warning: unable to read %s"%(frame_file))
    pass
  if iparams is not None and observations_pickle is not None and 'miller_index' in observations_pickle:
    return observations_pickle
  if any([len(obs.data()) == 0 for obs in observations_pickle['observations']]):
    print ("Empty file %s"%(frame_file))
    return
  return observations_pickle
