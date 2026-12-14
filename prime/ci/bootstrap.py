"""Fetch dependencies or build PRIME using the repository's bootstrap machinery.

Run from the directory containing modules/cctbx_project and conda_base.
The conda environment must already exist for the build action.
"""
import argparse
from pathlib import Path
import sys
import shutil

checkout = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(checkout))
from libtbx.auto_build.bootstrap import CCTBXBuilder


class PrimeBuilder(CCTBXBuilder):
  """Configure PRIME and let libtbx resolve its module dependencies."""

  # Preserve the caller's exact PR checkout; bootstrap must not update it.
  CODEBASES = [name for name in CCTBXBuilder.CODEBASES
               if name != 'cctbx_project']
  CODEBASES_EXTRA = ['dials']
  HOT_EXTRA = ['msgpack']
  LIBTBX = ['prime']
  LIBTBX_EXTRA = ['--cxxstd=c++14']


if __name__ == '__main__':
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument('action', choices=['sources', 'build'])
  parser.add_argument('--nproc', type=int, default=4)
  args = parser.parse_args()
  root = checkout.parent.parent
  if Path.cwd().resolve() != root:
    parser.error('Run from %s' % root)
  conda = root / 'conda_base'
  if args.action == 'build' and not (conda / 'bin' / 'python').is_file():
    parser.error('Create conda_base using the cctbx Python 3.11 lockfile first')
  # Bootstrap's extraction subprocesses import this helper from the root.
  shutil.copyfile(checkout / 'libtbx' / 'auto_build' / 'bootstrap.py',
                  root / 'bootstrap.py')
  PrimeBuilder(category='cctbx', platform='dev',
    hot=args.action == 'sources', update=args.action == 'sources',
    base=False, build=args.action == 'build', tests=False, doc=False,
    nproc=args.nproc, python='311', no_boost_src=True,
    use_conda=str(conda) if args.action == 'build' else '',
    config_flags=[]).run()
