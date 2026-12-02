#!/bin/sh
# Compile and install xGEMS from this checkout into the active Python environment.
# Read the Docs runs this before Sphinx, because the Python docstrings are read from the compiled module.
set -e
CONDA_PREFIX=$(python -c "import sys; print(sys.prefix)")
export CONDA_PREFIX
cmake -G Ninja -S . -B .build-rtd -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_COMPILER="$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-g++" \
      -DPython3_EXECUTABLE="$CONDA_PREFIX/bin/python" \
      -DXGEMS_BUILD_TESTS=OFF -DXGEMS_BUILD_DEMOS=OFF -DXGEMS_BUILD_SHARED_LIBS=OFF
cmake --build .build-rtd --parallel 2
cmake --install .build-rtd
cd /
python -c "import xgems"
# Sphinx takes the type stub of the module if it finds one, but the stub has no docstrings
rm -f "$(python -c "import os, xgems; print(os.path.dirname(xgems.__file__))" | tail -1)/PyxGEMS.pyi"
