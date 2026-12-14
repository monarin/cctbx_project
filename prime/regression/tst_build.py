"""Check PRIME extension loading and command-line startup in this build."""
from pathlib import Path


def exercise():
  """Raise AssertionError if imports or command-line startup are incorrect."""
  import libtbx.load_env
  from libtbx import easy_run
  import prime
  import prime.index_ambiguity
  from prime.postrefine import mod_partiality

  source = Path(__file__).resolve().parents[1]
  build = Path(abs(libtbx.env.build_path)).resolve()
  assert Path(prime.__file__).resolve() == source / '__init__.py'
  assert Path(libtbx.env.dist_path('prime')).resolve() == source
  assert Path(mod_partiality.__file__).resolve() == (
    source / 'postrefine' / 'mod_partiality.py')
  for extension in (prime.ext, prime.index_ambiguity.ext):
    assert Path(extension.__file__).resolve().parent == build / 'lib', (
      extension.__file__)
  assert hasattr(prime.ext, 'averaging_engine')
  assert hasattr(prime.index_ambiguity.ext, 'calc_BD_alg_2')

  result = easy_run.fully_buffered(
    [str(build / 'bin' / 'prime.postrefine'), '--help'])
  output = '\n'.join(result.stdout_lines + result.stderr_lines)
  # The existing command raises Usage (exit 1) after printing help.
  assert result.return_code == 1, output
  assert 'Usage: prime.postrefine parameter.phil' in output, output
  assert 'Run prime.run to generate a list of initial parameters.' in output
  assert 'Traceback (most recent call last)' not in output, output
  print('PRIME source:', source)
  print('PRIME build:', build)
  print('OK')


if __name__ == '__main__':
  exercise()
