#!/usr/bin/env bash
# Reproduce the Stage-A pilot for Erdos Problem #128 from a clean clone.
# Usage: bash pilot/run_pilot.sh [--with-n13]
# Needs: bash, curl, gcc, make, python3 (with numpy for the weighted search).
# Total time: about 1 minute (plus about 35 s on 4 cores with --with-n13).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
WORK="${WORK:-$HERE/.build}"
mkdir -p "$WORK"
NAUTY_URL="https://pallini.di.uniroma1.it/nauty2_8_9.tar.gz"
NAUTY_SHA="c97ab42bf48796a86a598bce3e9269047ca2b32c14fc23e07208a244fe52c4ee"

if [ ! -x "$WORK/nauty2_8_9/geng" ]; then
  curl -sSL -o "$WORK/nauty.tgz" "$NAUTY_URL"
  echo "$NAUTY_SHA  $WORK/nauty.tgz" | sha256sum -c -
  tar xzf "$WORK/nauty.tgz" -C "$WORK"
  (cd "$WORK/nauty2_8_9" && ./configure --quiet >/dev/null && make -j4 geng >/dev/null)
fi
GENG="$WORK/nauty2_8_9/geng"
gcc -O2 -o "$WORK/halves" "$HERE/halves_exhaustive.c"

echo "== 1. geng -t counts (must equal OEIS A006785: 1 2 3 7 14 38 107 410 1897 12172 105071)"
for n in 1 2 3 4 5 6 7 8 9 10 11; do "$GENG" -tu "$n" 2>&1 | tail -1; done

echo "== 2. C checker: must REJECT K_10 (exit 1), must ACCEPT C5 blow-up (exit 0)"
python3 -c "
import sys; sys.path.insert(0, '$HERE')
from verify_small_independent import encode_g6
print(encode_g6(10, {(a,b) for a in range(10) for b in range(a+1,10)}))" > "$WORK/k10.g6"
python3 -c "
import sys; sys.path.insert(0, '$HERE')
from verify_small_independent import encode_g6
c=[v//2 for v in range(10)]
print(encode_g6(10, {(a,b) for a in range(10) for b in range(a+1,10) if (c[b]-c[a])%5 in (1,4)}))" > "$WORK/c5b.g6"
if "$WORK/halves" < "$WORK/k10.g6"; then echo "FAIL: K10 accepted"; exit 1; else echo "ok: K10 rejected"; fi
"$WORK/halves" < "$WORK/c5b.g6" && echo "ok: C5 blow-up accepted"

echo "== 3. exhaustive check, all triangle-free graphs, n = 2..12"
for n in 2 3 4 5 6 7 8 9 10 11 12; do "$GENG" -tq "$n" | "$WORK/halves"; done
if [ "${1:-}" = "--with-n13" ]; then
  for r in 0 1 2 3; do ("$GENG" -tq 13 "$r/4" | "$WORK/halves" > "$WORK/n13_$r.txt") & done; wait
  cat "$WORK"/n13_*.txt
fi

echo "== 4. independent Python re-check (own decoder, own enumeration), n = 2..10"
python3 "$HERE/verify_small_independent.py" --selftest
for n in 2 3 4 5 6 7 8 9 10; do "$GENG" -tq "$n" | python3 "$HERE/verify_small_independent.py"; done

echo "== 5. weighted blow-ups: exact values, pipage cross-check, numerical search"
python3 "$HERE/weighted_beta.py" --seed 128 --restarts 4 --iters 800
