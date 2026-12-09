#!/usr/bin/env bash
# Build and test one variant in a native environment.
#   usage: validate.sh "<fix branches>" <configure preset> <jobs>
# Builds Marlim3 (wall time recorded). When multi-esp-power-per-call is among the branches it also builds
# test_multi_esp_power (the extra compile time of the CTests), runs `ctest -R multi_esp_power` twice in a row on the
# same build tree, then starts two runs of each scenario together on a new run root. Everything goes to validation/.
set -uo pipefail
branches=$1
preset=$2
jobs=$3
out=validation
mkdir -p "$out"
scenarios="repeated_marches_without_motor_heat repeated_marches_with_motor_heat copy_constructor_keeps_power assignment_keeps_power"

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
grep -E "CMAKE_CXX_COMPILER_ID|CMAKE_CXX_COMPILER_VERSION|CMAKE_Fortran_COMPILER_ID|CMAKE_Fortran_COMPILER_VERSION" \
  build/CMakeFiles/*/CMakeCXXCompiler.cmake build/CMakeFiles/*/CMakeFortranCompiler.cmake 2>/dev/null \
  | sed 's/^.*set(//; s/)$//' | sort -u | tee -a "$out/toolchain.txt"

t0=$(date +%s)
cmake --build build --target Marlim3 -j "$jobs" > "$out/build-Marlim3.log" 2>&1
rc=$?
t1=$(date +%s)
echo "build Marlim3: exit $rc, $((t1 - t0)) s" | tee -a "$out/summary.txt"
if [ $rc -ne 0 ]; then tail -60 "$out/build-Marlim3.log"; exit 1; fi

case " $branches " in
  *" multi-esp-power-per-call "*) ;;
  *) exit 0 ;;
esac

t0=$(date +%s)
cmake --build build --target test_multi_esp_power -j "$jobs" > "$out/build-test_multi_esp_power.log" 2>&1
rc=$?
t1=$(date +%s)
echo "build test_multi_esp_power after Marlim3: exit $rc, $((t1 - t0)) s (extra compile time of the CTests)" | tee -a "$out/summary.txt"
if [ $rc -ne 0 ]; then
  grep -E "Undefined symbols|symbol\(s\) not found|undefined reference" "$out/build-test_multi_esp_power.log" | head -3 | sed 's/^/  /' | tee -a "$out/summary.txt"
  echo "  undefined __gfortran symbols: $(grep -c '"__gfortran_' "$out/build-test_multi_esp_power.log")" | tee -a "$out/summary.txt"
  tail -60 "$out/build-test_multi_esp_power.log"
  exit 1
fi
status=0
for n in 1 2; do
  ctest --test-dir build -R multi_esp_power --output-on-failure > "$out/ctest-$n.log" 2>&1
  rc=$?
  [ $rc -eq 0 ] || status=1
  echo "ctest -R multi_esp_power, run $n: exit $rc; $(grep -E 'tests passed' "$out/ctest-$n.log")" | tee -a "$out/summary.txt"
  grep -E 'Test +#' "$out/ctest-$n.log" | sed 's/^/  /' | tee -a "$out/summary.txt"
done
counts=""
for s in $scenarios; do counts="$counts $(ls -d build/test_runs/multi_esp_power/$s/run-*/ 2>/dev/null | wc -l | tr -d ' ')"; done
echo "run directories per scenario after the two runs:$counts" | tee -a "$out/summary.txt"
exe=build/test_multi_esp_power
[ -f "$exe.exe" ] && exe="$exe.exe"
root="$PWD/$out/concurrent"
mkdir -p "$root"
for s in $scenarios; do
  "$exe" "$PWD/demos/MultiESP" "$root" "$s" > "$out/concurrent-$s-a.log" 2>&1 &
  a=$!
  "$exe" "$PWD/demos/MultiESP" "$root" "$s" > "$out/concurrent-$s-b.log" 2>&1 &
  b=$!
  wait $a; ea=$?
  wait $b; eb=$?
  [ $ea -eq 0 ] && [ $eb -eq 0 ] || status=1
  echo "two runs of $s started together: exits $ea $eb; $(grep -hE '^(PASS|FAIL|SETUP ERROR)' "$out/concurrent-$s-a.log" "$out/concurrent-$s-b.log" | tr '\n' ' ')directories $(ls -d "$root/$s"/run-*/ 2>/dev/null | wc -l | tr -d ' ')" | tee -a "$out/summary.txt"
done
exit $status
