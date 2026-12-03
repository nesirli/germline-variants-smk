#!/usr/bin/env bash
# Download one large file over HTTP(S) in parallel byte ranges, resuming finished chunks.
# Usage: fetch_parallel.sh URL OUTPUT [STREAMS]
set -euo pipefail

url=$1
out=$2
streams=${3:-16}
chunks=$out.chunks

url=$(curl -sSfIL -o /dev/null -w '%{url_effective}' "$url")  # follow redirects once
size=$(curl -sSfIL "$url" | tr -d '\r' | awk 'tolower($1) == "content-length:" { n = $2 } END { print n }')
[ -n "$size" ] && [ "$size" -gt 0 ] || { echo "could not get the size of $url" >&2; exit 1; }
step=$(((size + streams - 1) / streams))
mkdir -p "$chunks"
echo "$url: $size bytes in $streams chunks"

filesize() { stat -c %s "$1" 2>/dev/null || stat -f %z "$1"; }

fetch_chunk() {
    local i=$1 from=$(($1 * step)) to=$((($1 + 1) * step - 1))
    [ "$to" -lt "$size" ] || to=$((size - 1))
    [ -e "$chunks/$i.done" ] && return 0
    curl -sSf --retry 10 --retry-all-errors --retry-delay 30 -r "$from-$to" -o "$chunks/$i" "$url" &&
        [ "$(filesize "$chunks/$i")" -eq $((to - from + 1)) ] &&
        touch "$chunks/$i.done"
}
export -f filesize fetch_chunk
export url size step chunks

seq 0 $((streams - 1)) | xargs -P "$streams" -I{} bash -c 'fetch_chunk {}'

for i in $(seq 0 $((streams - 1))); do cat "$chunks/$i"; done >"$out.part"
[ "$(filesize "$out.part")" -eq "$size" ] || { echo "size mismatch, expected $size bytes" >&2; exit 1; }
mv "$out.part" "$out"
rm -rf "$chunks"
