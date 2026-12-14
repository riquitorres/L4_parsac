#!/usr/bin/env bash
# Build the model executables from this repository (same code as Lake Erie phase IV: code/ersem, code/drama-mixo).
#
#   bash build.sh            # = bash build.sh gotm
#   bash build.sh gotm       # GOTM (gotm-model/code @ e13cbac5 + the MTU SSC read-in patch) with FABM (GOTM's
#                            # extern/fabm) and the ersem, drama_mixo and iow institutes -> bin/gotm
#   bash build.sh pyfabm     # pyfabm (Python FABM, used by tools/virtual_lab) from the SAME FABM source and the SAME
#                            # ersem + drama_mixo code, installed into the active Python environment
#   bash build.sh all        # both
#
# GOTM options:   FC=ifx bash build.sh
#                 CMAKE_EXTRA="-DNetCDF_CONFIG_EXECUTABLE=$(which nf-config)" bash build.sh
#                 NPROC=16 bash build.sh
# pyfabm options: PYTHON=/path/to/python bash build.sh pyfabm     (default: python3 on PATH, e.g. an activated env)
#                 ENV=pyfabm_drama bash build.sh pyfabm            (install into this conda env instead)
#                 BUILD_TYPE=Debug bash build.sh pyfabm            (debug build)
#                 PYFABM_CMAKE_EXTRA="..."                         (more cmake options, e.g. the compiler)
# Re-run after any change to the Fortran in code/ersem or code/drama-mixo.
# On Scylla load the compiler, cmake and netcdf-fortran modules first (see slurm/env_scylla.sh).
set -euo pipefail
ROOT=$(cd "$(dirname "$0")" && pwd)
cd "$ROOT"
TARGET=${1:-gotm}
case "$TARGET" in gotm|pyfabm|all) ;; *) echo "usage: bash build.sh [gotm|pyfabm|all]" >&2; exit 2;; esac

ERSEM_SRC="$ROOT/code/ersem/src"
DRAMA_MIXO_SRC="$ROOT/code/drama-mixo"
FABM_SRC="$ROOT/code/gotm/extern/fabm"

git submodule update --init --recursive

build_gotm() {
  # GOTM SSC read-in (Chuyan, MTU): ssc: block in gotm.yaml -> FABM mass_concentration_of_suspended_matter
  if git -C code/gotm apply --check "$ROOT/code/gotm-ssc/gotm-ssc.patch" 2>/dev/null; then
    git -C code/gotm apply "$ROOT/code/gotm-ssc/gotm-ssc.patch"; echo "applied gotm-ssc.patch"
  elif git -C code/gotm apply --reverse --check "$ROOT/code/gotm-ssc/gotm-ssc.patch" 2>/dev/null; then
    echo "gotm-ssc.patch already applied"
  else
    echo "gotm-ssc.patch does not apply to code/gotm (submodule not at e13cbac5?)" >&2; exit 1
  fi
  BUILD=${BUILD:-$ROOT/build}
  cmake -S code/gotm -B "$BUILD" -DCMAKE_BUILD_TYPE=Release -DGOTM_USE_FABM=ON \
    -DFABM_INSTITUTES="ersem;drama_mixo;iow" \
    -DFABM_ERSEM_BASE="$ERSEM_SRC" \
    -DFABM_DRAMA_MIXO_BASE="$DRAMA_MIXO_SRC" ${CMAKE_EXTRA:-}
  cmake --build "$BUILD" -j "${NPROC:-4}"
  # copy then rename: a plain cp rewrites bin/gotm in place, and runs starting meanwhile (a calibration job)
  # crash (segfault/bus error); after mv running jobs keep the old file and new runs get the new one
  mkdir -p bin && cp "$BUILD/gotm" bin/gotm.new && mv -f bin/gotm.new bin/gotm
  bin/gotm --version 2>/dev/null | head -3 || true
  echo "built $ROOT/bin/gotm"
}

build_pyfabm() {
  if [ -n "${ENV:-}" ]; then PY="$(conda run -n "$ENV" which python)"; else PY="${PYTHON:-python3}"; fi
  echo "pyfabm: FABM  $FABM_SRC ($(git -C "$FABM_SRC" log --oneline -1 2>/dev/null || echo '?'))"
  echo "        ersem $ERSEM_SRC, drama_mixo $DRAMA_MIXO_SRC"
  echo "        python $("$PY" -c 'import sys; print(sys.executable)')"
  # FABM's default institutes (as in the standalone pyfabm build) plus ersem and drama_mixo from this repository.
  local opts="-DFABM_EXTRA_INSTITUTES=ersem;drama_mixo -DFABM_ERSEM_BASE=$ERSEM_SRC -DFABM_DRAMA_MIXO_BASE=$DRAMA_MIXO_SRC ${PYFABM_CMAKE_EXTRA:-}"
  local debug=""; [ "${BUILD_TYPE:-Release}" = "Debug" ] && debug="debug=1"
  # pyfabm's build_ext reads its cmake options from setup.cfg in the FABM source; write it for this build only
  # and remove it afterwards so the extern/fabm submodule is left clean.
  local cfg="$FABM_SRC/setup.cfg"
  if [ -e "$cfg" ]; then echo "$cfg exists; remove it first" >&2; exit 1; fi
  trap 'rm -f "$cfg"' RETURN
  printf '[build_ext]\nbuild_temp=%s\nforce=1\ncmake_opts=%s\n%s\n' "$ROOT/build_pyfabm" "$opts" "$debug" > "$cfg"
  "$PY" -m pip install --no-build-isolation --force-reinstall --no-deps "$FABM_SRC"
  (cd /tmp && "$PY" - <<'PYEOF'
import pyfabm, yaml, tempfile, os
print('pyfabm', pyfabm.__file__)
cfg = {'instances': {'P4': {'model': 'drama_mixo/mixoplankton'}}}
f = os.path.join(tempfile.mkdtemp(), 'check.yaml'); yaml.safe_dump(cfg, open(f, 'w'))
try:
    pyfabm.Model(f); print('drama_mixo: available')
except Exception as e:
    msg = str(e) or getattr(pyfabm, 'getError', lambda: '')()
    print('drama_mixo: available' if 'not a valid model name' not in msg else 'drama_mixo: MISSING (' + msg + ')')
PYEOF
  )
}

case "$TARGET" in
  gotm) build_gotm ;;
  pyfabm) build_pyfabm ;;
  all) build_gotm; build_pyfabm ;;
esac
