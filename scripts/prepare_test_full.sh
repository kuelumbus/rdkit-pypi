#!/usr/bin/env bash
# Download the RDKit tag from setup.py and copy Python UnitTests into test_full/
# so pytest can run them against an installed wheel without package shadowing.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
TAG="${RDKIT_TEST_TAG:-$(sed -n 's/^rdkit_tag = "\(.*\)"/\1/p' "$ROOT/setup.py")}"
SRC="$ROOT/.rdkit-src"
OUT="$ROOT/test_full"

if [[ -z "$TAG" ]]; then
  echo "Could not determine RDKit tag" >&2
  exit 1
fi

rm -rf "$SRC" "$OUT"
mkdir -p "$SRC"
curl -fsSL "https://github.com/rdkit/rdkit/archive/refs/tags/${TAG}.tar.gz" \
  | tar -xz -C "$SRC" --strip-components=1

mkdir -p "$OUT"
cp "$SRC/rdkit/pytest.ini" "$SRC/rdkit/conftest.py" "$OUT/"

# BitEnsemble DB tests need this import (upstream UnitTest omits it)
echo 'from rdkit.DataStructs import BitEnsembleDb  # noqa: F401' >> "$OUT/conftest.py"

cd "$SRC/rdkit"
find . -name 'UnitTest*.py' -print0 | while IFS= read -r -d '' f; do
  mkdir -p "$OUT/$(dirname "$f")"
  cp "$f" "$OUT/$f"
done
find . -type d \( -name test_data -o -name testData \) -print0 | while IFS= read -r -d '' d; do
  mkdir -p "$OUT/$(dirname "$d")"
  rm -rf "$OUT/$d"
  cp -a "$d" "$OUT/$d"
done

echo "Prepared $OUT from $TAG ($(find "$OUT" -name 'UnitTest*.py' | wc -l) UnitTest files)"
echo "Run: RDBASE=$SRC python -I -m pytest $OUT"
