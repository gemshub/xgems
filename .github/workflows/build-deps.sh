#!/usr/bin/env bash
# Build the C++ dependencies of xgems as static libraries into $XGEMS_DEPS_PREFIX,
# so the Python wheel is self-contained (nothing to install besides the wheel).
# Called from pypi.yml / cibuildwheel (before-all) on Linux, macOS and Windows (Git Bash).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PREFIX="${XGEMS_DEPS_PREFIX:?set XGEMS_DEPS_PREFIX}"
WORK="${XGEMS_DEPS_WORK:-$(mktemp -d)}"
JOBS="${JOBS:-4}"

# Pinned versions (edit here), except ThermoFun and GEMS3K below. A variable set in the environment wins.
EIGEN_TAG=3.4.0
EIGEN_URL="${EIGEN_URL:-https://gitlab.com/libeigen/eigen.git}"
JSON_TAG=v3.11.3
# spdlog >= 1.15 is needed on macOS (the fmt bundled with older versions fails on recent
# Apple clang); Linux overrides it to v1.11.0 because the newer fmt headers trigger a GCC 14
# internal compiler error in ThermoFun's autodiff code on aarch64 (see pyproject.toml).
SPDLOG_TAG="${SPDLOG_TAG:-v1.15.3}"
CHEMICALFUN_REF="${CHEMICALFUN_REF:-v0.1.13}"
# The modified Optima of gemshub (branch optima_develop), the one GEMS3K 5.4 needs.
OPTIMA_REF="${OPTIMA_REF:-088bdaf97b0892283d868f2d30936895adfb7ce2}"

# GEMS3K and ThermoFun are built from their latest release (the highest tag of the form vX.Y.Z).
# Set THERMOFUN_REF or GEMS3K_REF to a tag, a branch or a commit to use that instead.
latest_release() {  # latest_release <git-url>
  local tag
  tag="$(git ls-remote --tags --refs "$1" | sed 's|.*refs/tags/||' | grep -E '^v[0-9]+(\.[0-9]+)*$' | sort -V | tail -n 1)"
  [[ -n "$tag" ]] || { echo "build-deps.sh: no release tag found in $1" >&2; exit 1; }
  echo "$tag"
}
THERMOFUN_REF="${THERMOFUN_REF:-$(latest_release https://github.com/thermohub/thermofun.git)}"
GEMS3K_REF="${GEMS3K_REF:-$(latest_release https://github.com/gemshub/GEMS3K.git)}"
echo "build-deps.sh: ThermoFun $THERMOFUN_REF, GEMS3K $GEMS3K_REF, Optima $OPTIMA_REF"

mkdir -p "$PREFIX" "$WORK"
cd "$WORK"

# On Windows use the Visual Studio generator for x64 (same as scikit-build-core).
GEN_ARGS=()
EXTRA_CXXFLAGS=""
# ChemicalFun/ThermoFun: static everywhere except Windows. ThermoFun carries its own
# copy of GEMS3K's error helpers (TError, Error), which MSVC rejects as duplicate
# symbols when both are static; as DLLs (like conda) they don't clash. delvewheel
# bundles the DLLs into the wheel.
FUN_SHARED=OFF
if [[ "${OS:-}" == "Windows_NT" ]]; then
  GEN_ARGS=(-A x64)
  FUN_SHARED=ON
  EXTRA_CXXFLAGS="-utf-8"   # (dash form: Git Bash would rewrite /utf-8 as a path) required by the fmt bundled with spdlog >= 1.15
fi

common=(
  -DCMAKE_BUILD_TYPE=Release
  -DCMAKE_INSTALL_PREFIX="$PREFIX"
  -DCMAKE_PREFIX_PATH="$PREFIX"
  -DCMAKE_INSTALL_LIBDIR=lib
  -DCMAKE_POSITION_INDEPENDENT_CODE=ON
)
# Header-only deps are found through include paths (CMake adds CXXFLAGS to its defaults).
export CXXFLAGS="$EXTRA_CXXFLAGS -I$PREFIX/include -I$PREFIX/include/eigen3 ${CXXFLAGS:-}"
[[ -n "${MACOSX_DEPLOYMENT_TARGET:-}" ]] && common+=(-DCMAKE_OSX_DEPLOYMENT_TARGET="$MACOSX_DEPLOYMENT_TARGET")
[[ -n "${CMAKE_OSX_ARCHITECTURES:-}" ]] && common+=(-DCMAKE_OSX_ARCHITECTURES="$CMAKE_OSX_ARCHITECTURES")

build() {  # build <src-dir> [extra cmake args...]
  local src="$1"; shift
  cmake -S "$src" -B "$src/_build" ${GEN_ARGS[@]+"${GEN_ARGS[@]}"} "${common[@]}" "$@"
  cmake --build "$src/_build" --config Release --parallel "$JOBS"
  cmake --install "$src/_build" --config Release
}

fetch() {  # fetch <url> <ref> <dir>; ref is a branch, a tag or a full commit id
  # A reused work folder keeps a source only if it was fetched for the same ref; otherwise source and build are removed.
  [[ -d "$3" && "$(cat "$3/.xgems-ref" 2>/dev/null)" == "$1 $2" ]] && return
  rm -rf "$3"
  git init -q "$3"
  git -C "$3" fetch -q --depth 1 "$1" "$2"
  git -C "$3" -c advice.detachedHead=false checkout -q FETCH_HEAD
  echo "$1 $2" > "$3/.xgems-ref"
  echo "$3: $2 = $(git -C "$3" rev-parse HEAD)"
}

# ChemicalFun/ThermoFun/Optima/GEMS3K install $<TARGET_PDB_FILE:...> under MSVC, which CMake
# rejects for static libraries ("allowed only for targets with linker created artifacts").
# Drop those install() blocks; we never need the .pdb files.
strip_pdb_install() {  # strip_pdb_install <src-dir>
  find "$1" -name CMakeLists.txt -print0 | xargs -0 perl -0pi -e \
    's/install\s*\(\s*FILES\s+\$<TARGET_PDB_FILE:[^>]+>[^)]*\)//g'
}

# Two build fixes for ThermoFun 2.1.1 (in ThermoFun PR #114, not yet released). Both can run more than once.
#  - windows.h defines near as an empty macro, so MSVC cannot compile a variable named near.
#  - GCC 14 on aarch64 crashes when it compiles autodiff's abs() in the symbolic evaluator.
patch_thermofun() {  # patch_thermofun <src-dir>
  perl -pi -e 's/\bnear\b/similar/g' "$1/ThermoFun/Batch/RecordRules.cpp" "$1/ThermoFun/IO/V2/V2ReadMethods.cpp" \
    "$1/ThermoFun/Model/Vocabulary.cpp"
  perl -0pi -e 's/case Node::Op::Abs: return abs\(evaluate<S>\(\*node\.children\[0\], values\)\);/case Node::Op::Abs: { const S x = evaluate<S>(*node.children[0], values); return x < 0.0 ? S(-x) : x; }/' \
    "$1/ThermoFun/Methods/Symbolic/SymbolicExpression.h"
}

# --- header-only libraries ---------------------------------------------------
fetch "$EIGEN_URL" "$EIGEN_TAG" eigen
build eigen -DBUILD_TESTING=OFF -DEIGEN_BUILD_DOC=OFF -DEIGEN_BUILD_PKGCONFIG=OFF

fetch https://github.com/nlohmann/json.git "$JSON_TAG" json
build json -DJSON_BuildTests=OFF -DJSON_MultipleHeaders=ON

fetch https://github.com/gabime/spdlog.git "$SPDLOG_TAG" spdlog
build spdlog -DSPDLOG_BUILD_EXAMPLE=OFF -DSPDLOG_BUILD_TESTS=OFF

# --- compiled libraries (static, no python bindings) -------------------------
fetch https://github.com/thermohub/chemicalfun.git "$CHEMICALFUN_REF" chemicalfun
strip_pdb_install chemicalfun
build chemicalfun -DBUILD_SHARED_LIBS=$FUN_SHARED -DCHEMICALFUN_BUILD_PYTHON=OFF \
  -DCHEMICALFUN_BUILD_TESTS=OFF -DCHEMICALFUN_BUILD_EXAMPLES=OFF

fetch https://github.com/thermohub/thermofun.git "$THERMOFUN_REF" thermofun
strip_pdb_install thermofun
patch_thermofun thermofun
build thermofun -DBUILD_SHARED_LIBS=$FUN_SHARED -DTFUN_BUILD_PYTHON=OFF -DTFUN_BUILD_TESTS=OFF

# Optima is static on every OS: only GEMS3K uses it.
fetch https://github.com/gemshub/optima.git "$OPTIMA_REF" optima
strip_pdb_install optima
build optima -DBUILD_SHARED_LIBS=OFF -DOPTIMA_BUILD_PYTHON=OFF -DOPTIMA_BUILD_DEMOS=OFF \
  -DOPTIMA_BUILD_DOCS=OFF -DOPTIMA_BUILD_BENCH=OFF

fetch https://github.com/gemshub/GEMS3K.git "$GEMS3K_REF" GEMS3K
strip_pdb_install GEMS3K
build GEMS3K -DCMAKE_PROJECT_INCLUDE="$HERE/preload-deps.cmake" -DBUILD_SHARED_LIBS=OFF -DBUILD_STATIC_LIBS=ON -DUSE_THERMOFUN=ON \
  -DUSE_OPTIMA_SOLVER=ON -DBUILD_TOOLS=OFF -DBUILD_TESTING=OFF -DBUILD_SOLMOD=OFF -DBUILD_SOLMOD_PYTHON=OFF

echo "Dependencies installed into $PREFIX"
