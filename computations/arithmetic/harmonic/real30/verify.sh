#!/bin/bash
# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c --quiet SHA256SUMS
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp *.py "$d/"
(cd "$d"; python3 certify.py >run.log; python3 frames.py >>run.log)
for f in *.csv *.json run.log;do cmp "$f" "$d/$f";done
cat run.log
