#!/bin/bash
# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
set -euo pipefail
cd "$(dirname "$0")"
sha256sum --quiet -c SHA256SUMS
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
cp *.py "$d/"
(cd "$d"; python3 verify.py > check.log)
cmp "$d/certificate.json" certificate.json
cmp "$d/check.log" check.log
cat check.log
