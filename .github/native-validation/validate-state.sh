#!/usr/bin/env bash
# Build one candidate in a native environment: configure with the tests, build Marlim3 and the C++ tests that build
# on petrobras/marlim3:main 6092463, and run them with CTest. test_friction_factor does not build on that commit and is
# left out; the TUFFP binding test skips itself without the external library. pytest runs in a workflow step of its own.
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

# the other C++ tests; a build failure here is recorded, and CTest then runs only the inlet boundary test
cmake --build build --target test_multi_esp_power test_tuffp_runtime_binding -j "$jobs" > "$out/build-tests.log" 2>&1
rt=$?
t2=$(date +%s)
echo "build test_multi_esp_power and test_tuffp_runtime_binding: exit $rt, $((t2 - t1)) s$([ $rt -ne 0 ] && echo ' FAILED')" | tee -a "$out/summary.txt"
[ $rt -ne 0 ] && tail -60 "$out/build-tests.log"
selection=(-E '^friction_factor$')
[ $rt -ne 0 ] && selection=(-R '^inlet_boundary_initialization$')

ctest --test-dir build --output-on-failure "${selection[@]}" > "$out/ctest.log" 2>&1
rc=$?
echo "ctest: exit $rc; $(grep -E 'tests passed' "$out/ctest.log")" | tee -a "$out/summary.txt"
grep -E '^ *[0-9]+/[0-9]+ Test +#' "$out/ctest.log" | sed 's/^ */  /' | tee -a "$out/summary.txt"
esp=$(grep -cE 'Test +#[0-9]+: multi_esp_power_[a-z_]+ \.+ +Passed' "$out/ctest.log")
echo "multi-stage ESP C++ tests passed: $esp of 4" | tee -a "$out/summary.txt"
[ "$esp" -ne 4 ] && rc=1
echo "test_friction_factor: excluded, it does not build on petrobras/marlim3:main 6092463" | tee -a "$out/summary.txt"
if grep -qE 'tuffp_runtime_binding \.+\*\*\*Skipped' "$out/ctest.log"; then
  echo "tuffp_runtime_binding: skipped, the external TUFFP library is not available" | tee -a "$out/summary.txt"
fi
exit $rc
