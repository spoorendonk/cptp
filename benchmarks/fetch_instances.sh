#!/usr/bin/env bash
# fetch_instances.sh — Download SPPRCLIB and Roberti Set 3, with their
# reference optima, from rcspp-dataset at the pinned ref below into
# benchmarks/instances/:
#
#   spprclib/   .sppcc files, optimal.csv, optimal-ng{8,16,24}.csv
#   roberti/    .vrp files, optimal.csv
#
# A copy whose recorded ref is the pinned one is kept; any other is replaced.
# Configuring the tests runs it (CMakeLists.txt), as they read these files.
# Requires: curl, tar.
set -euo pipefail

# A commit until the dataset's first tag (spoorendonk/rcspp-dataset#1).
REF=7919ccf19e53d5227c5f0086582af03db7199561
URL="https://github.com/spoorendonk/rcspp-dataset/archive/$REF.tar.gz"

DATA_DIR="$(cd "$(dirname "$0")" && pwd)/instances"
STAMP="$DATA_DIR/.rcspp-dataset-ref"

has_files() { compgen -G "$1" >/dev/null; }

present() {
    [[ -f "$STAMP" && "$(cat "$STAMP")" == "$REF" ]] &&
        has_files "$DATA_DIR/spprclib/*.sppcc" && [[ -f "$DATA_DIR/spprclib/optimal.csv" ]] &&
        has_files "$DATA_DIR/roberti/*.vrp" && [[ -f "$DATA_DIR/roberti/optimal.csv" ]]
}

if present; then
    echo "rcspp-dataset ${REF:0:7}: spprclib and roberti already present"
    exit 0
fi

echo "rcspp-dataset ${REF:0:7}: downloading spprclib and roberti..."
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
curl -fsSL --retry 3 "$URL" -o "$TMP/dataset.tar.gz"
SRC="rcspp-dataset-$REF"
tar xzf "$TMP/dataset.tar.gz" -C "$TMP" "$SRC/spprclib" "$SRC/roberti"
# A copy of another ref goes first, so nothing it had and this one has not
# stays behind; the stamp is written last, once both sets are in place.
rm -f "$STAMP"
rm -rf "$DATA_DIR/spprclib" "$DATA_DIR/roberti"
mkdir -p "$DATA_DIR"
cp -R "$TMP/$SRC/spprclib" "$TMP/$SRC/roberti" "$DATA_DIR/"
echo "$REF" >"$STAMP"
echo "rcspp-dataset ${REF:0:7}: done, in $DATA_DIR"
