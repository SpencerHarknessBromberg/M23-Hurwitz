#!/bin/bash
# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
set -euo pipefail
cd "$(dirname "$0")"
sha256sum --quiet -c SHA256SUMS
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp census.py arithmetic.py reconstruct.py "$d/"
(cd "$d"; python3 arithmetic.py > arithmetic.log; python3 reconstruct.py > controls.log)
for f in arithmetic.json arithmetic.log controls.log; do cmp "$f" "$d/$f"; done
cat arithmetic.log controls.log
