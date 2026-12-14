from libtbx import test_utils
import libtbx.load_env

tst_list = ["$D/regression/tst_polarization.py"]

if __name__ == '__main__':
  test_utils.run_tests(libtbx.env.under_build('prime'),
                       libtbx.env.dist_path('prime'), tst_list)
