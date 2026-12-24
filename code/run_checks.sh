#!/usr/bin/env bash
# Repeats the computations behind the two theorems.
# Usage: run_checks.sh first|second OUTPUT_DIR
set -euo pipefail
mode=${1:?first or second}
mkdir -p "${2:?output directory}"
OUT=$(cd "$2" && pwd)
ROOT=$(cd "$(dirname "$0")/.." && pwd)
FLAGS=(-std=c99 -msse2 -mfpmath=sse -mno-avx -mno-fma -ffp-contract=off -frounding-math -fno-fast-math -fno-builtin -Wall)
case "$mode" in
  first)
    for O in O0 O2 O3; do
      gcc "${FLAGS[@]}" "-$O" -o "$OUT/cert_$O" "$ROOT/code/gp_deg2_evans_cert.c"
      "$OUT/cert_$O" > "$OUT/certifier_$O.txt"
    done
    cmp "$OUT/certifier_O0.txt" "$OUT/certifier_O2.txt"
    cmp "$OUT/certifier_O2.txt" "$OUT/certifier_O3.txt"
    cmp "$OUT/certifier_O2.txt" "$ROOT/logs/certifier_output.txt"
    # One checksum for the outputs at -O0, -O2 and -O3, and no fused multiply-add
    # (fma) instruction in any of the three programs.
    {
      sum=$(sha256sum < "$OUT/certifier_O0.txt" | cut -d' ' -f1)
      for O in O2 O3; do
        other=$(sha256sum < "$OUT/certifier_$O.txt" | cut -d' ' -f1)
        [ "$sum" = "$other" ] || { echo "output at -O0 differs from -$O" >&2; exit 1; }
      done
      echo "output: -O0 == -O2 == -O3, SHA-256 $sum"
      for O in O0 O2 O3; do
        objdump -d "$OUT/cert_$O" > "$OUT/asm_$O.txt"
        grep -q mulsd "$OUT/asm_$O.txt" || { echo "no code disassembled at -$O" >&2; exit 1; }
        n=$(grep -cE 'vfn?m(add|sub)' "$OUT/asm_$O.txt" || true)
        echo "-$O: FMA=$n"
        [ "$n" -eq 0 ] || { echo "fused instruction at -$O" >&2; exit 1; }
      done
    } > "$OUT/build_record.txt"
    [ "${3:-}" = record ] || cmp "$OUT/build_record.txt" "$ROOT/code/build_record.txt"
    bash "$ROOT/code/red_tests.sh" "$OUT/red" > "$OUT/red_tests.txt"
    cmp "$OUT/red_tests.txt" "$ROOT/logs/red_tests.txt"
    cp "$OUT/certifier_O2.txt" "$OUT/first.txt"
    ;;
  second)
    python3 -B "$ROOT/code/gp_deg2_indep_iv.py" 2> /dev/null | sed -E 's/, [0-9.]+ s$//' > "$OUT/second.txt"
    cmp "$OUT/second.txt" "$ROOT/logs/indep_iv_certified.txt"
    ;;
  *) echo "usage: run_checks.sh first|second OUTPUT_DIR" >&2; exit 2 ;;
esac
echo "$mode: the output agrees with the log"
