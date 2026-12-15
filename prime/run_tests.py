import os
from libtbx import test_utils
import libtbx.load_env

tst_list = [
  "$D/regression/tst_build.py",
  "$D/regression/tst_partiality_frozen.py",
  "$D/regression/tst_polarization.py",
  "$D/regression/tst_geometry.py",
]

if __name__ == '__main__':
  test_utils.run_tests(libtbx.env.under_build('prime'),
                       os.path.dirname(os.path.abspath(__file__)), tst_list)
