#!/usr/bin/env bash
# Generate the benchmark's random parity games with ggg's generator.
#
# Usage: benchmark/generate_games.sh <ggg_parity_generate> [output directory]
#
# Ten games for each vertex count n, named n<NN>_<K>.dot (K = 0..9), all with priorities at most 5 and out-degree at
# most 2. The games used for the published results are committed in benchmark/games: the generator's random
# distributions depend on the C++ standard library, so regenerating them elsewhere may give other games.
set -euo pipefail

if [ $# -lt 1 ]; then
  echo "Usage: $0 <ggg_parity_generate> [output directory]" >&2
  exit 2
fi
generate=$1
out=${2:-$(dirname "$0")/games}
sizes="2 3 4 5 6 8 10 12 16 20 24 32"
count=10
seed=2026

mkdir -p "$out"
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
for n in $sizes; do
  "$generate" -o "$scratch/$n" --seed "$seed" --count "$count" --vertices "$n" --max-priority 5 --max-out-degree 2 \
    > /dev/null
  for ((k = 0; k < count; k++)); do
    mv "$scratch/$n/parity_game_$k.dot" "$out/$(printf 'n%02d_%d.dot' "$n" "$k")"
  done
done
echo "$(ls "$out"/n*.dot | wc -l) games in $out"
