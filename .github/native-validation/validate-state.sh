#!/usr/bin/env bash
# Build one candidate in a native environment as the repository's own workflow builds it: configure with the tests,
# build Marlim3 and test_inlet_boundary_initialization, and run that CTest. pytest runs in a workflow step of its own.
#   usage: validate-state.sh <configure preset> <jobs>
# Everything goes to validation/.
set -uo pipefail
preset=$1
jobs=$2
out=validation
mkdir -p "$out"

{
  echo "uname: $(uname -srm)"
  echo "cmake: $(cmake --version | head -1)"
  echo "g++: $(g++ --version | head -1)"
  echo "gfortran: $(gfortran --version | head -1)"
} | tee "$out/toolchain.txt"

if ! cmake --preset "$preset" -DMARLIM_BUILD_TESTS=ON > "$out/configure.log" 2>&1; then
  echo "configure FAILED" | tee -a "$out/summary.txt"
  tail -40 "$out/configure.log"
  exit 1
fi

t0=$(date +%s)
cmake --build build --target Marlim3 test_inlet_boundary_initialization -j "$jobs" > "$out/build.log" 2>&1
rc=$?
t1=$(date +%s)
echo "build Marlim3 and test_inlet_boundary_initialization: exit $rc, $((t1 - t0)) s" | tee -a "$out/summary.txt"
if [ $rc -ne 0 ]; then
  tail -60 "$out/build.log"
  exit 1
fi

ctest --test-dir build --output-on-failure -R "^inlet_boundary_initialization$" > "$out/ctest.log" 2>&1
rc=$?
echo "ctest inlet_boundary_initialization: exit $rc; $(grep -E 'tests passed' "$out/ctest.log")" | tee -a "$out/summary.txt"
exit $rc
