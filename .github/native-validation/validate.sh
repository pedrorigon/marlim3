#!/usr/bin/env bash
# Build and test one variant in a native environment.
#   usage: validate.sh "<suites>" <configure preset> <jobs>
# Builds Marlim3 (wall time recorded), then for each suite:
#   power   builds test_multi_esp_power (the extra compile time of its CTests), runs `ctest -R multi_esp_power` twice in a
#           row on the same build tree, then starts two runs of each scenario together on a new run root;
#   solver  builds test_sparse_gmres and test_steady_state_regressions and runs their CTests twice in a row.
# The shaft power pytest runs in a workflow step of its own. Everything goes to validation/.
set -uo pipefail
suites=$1
preset=$2
jobs=$3
out=validation
mkdir -p "$out"
status=0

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

build_test() { # <target> <label>
  local t0 t1 rc
  t0=$(date +%s)
  cmake --build build --target "$1" -j "$jobs" > "$out/build-$1.log" 2>&1
  rc=$?
  t1=$(date +%s)
  echo "build $1 after Marlim3: exit $rc, $((t1 - t0)) s ($2)" | tee -a "$out/summary.txt"
  if [ $rc -ne 0 ]; then
    grep -E "Undefined symbols|symbol\(s\) not found|undefined reference" "$out/build-$1.log" | head -3 | sed 's/^/  /' | tee -a "$out/summary.txt"
    echo "  undefined __gfortran symbols: $(grep -c '"__gfortran_' "$out/build-$1.log")" | tee -a "$out/summary.txt"
    echo "  undefined resolveArquivoEntrada references: $(grep -c 'resolveArquivoEntrada' "$out/build-$1.log")" | tee -a "$out/summary.txt"
    tail -40 "$out/build-$1.log"
  fi
  return $rc
}

run_ctest() { # <regex> <label>
  local n rc
  for n in 1 2; do
    ctest --test-dir build -R "$1" --output-on-failure > "$out/ctest-$2-$n.log" 2>&1
    rc=$?
    [ $rc -eq 0 ] || status=1
    echo "ctest -R '$1', run $n: exit $rc; $(grep -E 'tests passed' "$out/ctest-$2-$n.log")" | tee -a "$out/summary.txt"
    grep -E 'Test +#' "$out/ctest-$2-$n.log" | sed 's/^/  /' | tee -a "$out/summary.txt"
  done
}

for suite in $suites; do
  case $suite in
    power)
      if ! build_test test_multi_esp_power "extra compile time of the multi-stage ESP CTests"; then status=1; continue; fi
      run_ctest multi_esp_power power
      scenarios="repeated_marches_without_motor_heat repeated_marches_with_motor_heat copy_constructor_keeps_power assignment_keeps_power"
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
      done ;;
    solver)
      ok=1
      build_test test_sparse_gmres "GMRES/FGMRES test" || ok=0
      build_test test_steady_state_regressions "steady-state regression test" || ok=0
      if [ $ok -eq 1 ]; then run_ctest "sparse_gmres|steady_state" solver; else status=1; fi ;;
  esac
done
exit $status
