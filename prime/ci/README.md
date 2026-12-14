# PRIME development CI

The `PRIME` GitHub Actions workflow runs on pull requests targeting
`codex/prime-development`, pushes to that branch, and manual dispatch. It uses
Ubuntu 24.04 and Python 3.11. There are no path filters: changes to dependencies
inside cctbx_project also need to pass PRIME tests.

- **PRIME source checks** compiles PRIME's Python files and checks for clutter.
- **PRIME build and tests** builds PRIME and its dependencies, then runs only
  the tests registered in `prime/run_tests.py`. Missing or empty test lists and
  failed tests fail the job. There are no retries or expected-failure additions.

## Build scope

`bootstrap.py` requests `prime` from libtbx, which resolves the existing module
configuration. PRIME requires XFEL, DIALS/dxtbx, and cctbx/scitbx. Optional modules
selected by that configuration may also build. This is not a standalone PRIME
binary or a promise of a minimal dependency graph. Dependency test suites do not
run. The existing cctbx Python 3.11 conda lockfile supplies build packages.
`runtime-linux-64.txt` adds pinned `tabulate` and `tqdm` packages required by
DIALS's integration imports. Both explicit files are installed together without
re-solving the build environment, and both participate in the cache keys.
An import check catches missing runtime packages before compilation. The
bootstrap source downloader supplies the other sources. DIALS/dxtbx use the
bootstrap's selected release branch, and all Git source revisions are recorded
in the uploaded evidence. External sources are not fully pinned to commits.

The source downloader excludes cctbx_project so it cannot replace the PR code
with upstream master. Every run configures and compiles again, even after a
cache hit. Build caches are separated by runner image, environment lockfile,
build configuration, and external source revisions. Conda package downloads are
cached separately. The workflow uploads build logs and individual test output,
including on failure.

## Run locally

Use an isolated workspace with this checkout at `modules/cctbx_project` and
run these commands from the workspace root. Creating the environment installs
packages into that workspace only.

```sh
conda create -y --prefix "$PWD/conda_base" \
  --file modules/cctbx_project/libtbx/auto_build/conda_envs/cctbx_py311_linux-64.txt \
  --file modules/cctbx_project/prime/ci/runtime-linux-64.txt
python3 modules/cctbx_project/prime/ci/bootstrap.py sources
CCTBX_SKIP_CHEMDATA_CACHE_REBUILD=1 \
  python3 modules/cctbx_project/prime/ci/bootstrap.py build
mkdir test-results
cd test-results
../build/bin/libtbx.run_tests_parallel \
  module=prime nproc=4 run_in_unique_dirs=True max_retries=0
```

Use a new empty test-results directory for each execution. Do not source
setpaths scripts or reuse another checkout's dispatchers. `tst_build.py` checks
PRIME's source paths, compiled extension paths, and command-line help startup.
The frozen partiality regression checks 5,710 reflections and its negative
controls; it does not cover all PRIME features or establish scientific validity.
Register future PRIME tests in `prime/run_tests.py`.

## Rollout

This change depends on PR #1's regression test. Before accepting this workflow,
verify a clean hosted build, a cached rerun, and a deliberately failing PRIME
test returning a failing job. Keep the existing protections during preparation.

At cutover, give `codex/prime-development` its own required-check rule containing
exactly `PRIME source checks` and `PRIME build and tests`, bound to GitHub Actions.
The existing ruleset covers both master and development, so simply replacing its
check list would also change master. Preserve PR requirements, conversation
resolution, up-to-date branches, and force-push/deletion protection. The new
workflow must be available on the PR being merged before retiring the old
required checks. Update other open feature branches after this PR merges.

The broad quick/syntax workflows remain available for master and manual runs.
A green PRIME job makes no claim that cctbx's own test suites passed. Changes to
shared modules may warrant a separate manual broad run. Independent agent review
and explicit human acceptance remain required before merging.
