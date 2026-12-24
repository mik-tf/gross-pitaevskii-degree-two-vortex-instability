#!/usr/bin/env bash
# Each mutation of the certifier must make it stop with FAIL. Usage: red_tests.sh BUILD_DIR
set -u
B=${1:?build dir}; mkdir -p "$B"; S="$(cd "$(dirname "$0")" && pwd)/gp_deg2_evans_cert.c"; export B S
one() {
  IFS='|' read -r name ex <<<"$1"
  sed "$ex" "$S" > "$B/red_$name.c"
  if cmp -s "$S" "$B/red_$name.c"; then echo "$name: MUTATION DID NOT APPLY"; return; fi
  gcc -std=c99 -msse2 -mfpmath=sse -mno-avx -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -O1 "$B/red_$name.c" -o "$B/red_$name" || { echo "$name: BUILD ERROR"; return; }
  out=$(timeout 60 "$B/red_$name")
  if grep -q '^CERTIFIED' <<<"$out"; then echo "$name: WRONGLY CERTIFIED"; else echo "$name: rejected ($(grep '^FAIL' <<<"$out"))"; fi
}
export -f one
printf '%s\n' \
 'shifted_centre|s/wr = 0.43897,/wr = 0.44500,/' \
 'published_value_disc|s/wr = 0.43897, wi = 0.00243, rho = 0.0015/wr = 0.438969, wi = 0.002429, rho = 0.0004/' \
 'stable_side_disc|s/wi = 0.00243, rho = 0.0015/wi = 0.0060, rho = 0.0015/' \
 'no_coupling|s/{ { 2, 1 }, { 1, 2 } }/{ { 2, 0 }, { 0, 2 } }/' \
 'wrong_centrifugal|s/{ { 15.75, 0 }/{ { 14.75, 0 }/' \
 'plucker_sign|s/sg\[6\] = { 1, -1, 1, 1, -1, 1 }/sg[6] = { 1, -1, 1, 1, 1, 1 }/' \
 'nearest_rounding|s/| 0x4000u;/| 0x0000u;/' \
 'downward_rounding|s/| 0x4000u;/| 0x2000u;/' \
 'bad_bracket|s/lo = 0.125, hi = 0.1875/lo = 0.16, hi = 0.1875/' \
 'thin_tail|s/DEL = ms \* 1.0625;/DEL = ms * 1e-3;/;s/DEL = dmax(DEL, 1.0625/DEL = dmax(DEL, 0.5/' \
 'zero_order_sign|s/(-3.0 \* bl) \* bl + 1.0/(-3.0 * bl) * bl + 3.0/' \
 | xargs -d '\n' -P 2 -I{} bash -c 'one "$1"' _ {} | LC_ALL=C sort
