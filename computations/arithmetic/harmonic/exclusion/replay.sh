#!/bin/bash
# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
set -euo pipefail
cd "$(dirname "$0")"
if [ -f SHA256SUMS ];then sha256sum --quiet -c SHA256SUMS;fi
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
for v in two minus;do
 mkdir "$d/$v"
 cp -r "$v"/{deep,real.json,*.py} "$d/$v/"
 (cd "$d/$v"; python3 -u certify.py | tee full.log)
 cmp "$v/full.log" "$d/$v/full.log"
 diff -qr "$v/certs" "$d/$v/certs"
done
if command -v lean >/dev/null;then lean -j2 -DElab.async=false Fibre.lean;else echo 'Lean skipped. See lean.log for separate WASM run.';fi
python3 integer_check.py
python3 independent_logs.py
echo PASS
