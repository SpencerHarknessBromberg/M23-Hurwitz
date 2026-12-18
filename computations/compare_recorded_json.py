# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from __future__ import annotations
import argparse, json
from pathlib import Path

VOLATILE_KEYS = {
    "environment", "performance", "runtime_seconds", "elapsed_seconds",
    "wall_seconds", "wall_time_seconds", "peak_memory_bytes",
    "peak_memory_kb", "peak_rss_kb", "timestamp", "generated_at",
}

def normalize(x):
    if isinstance(x, dict):
        return {k: normalize(v) for k, v in sorted(x.items()) if k not in VOLATILE_KEYS}
    if isinstance(x, list):
        return [normalize(v) for v in x]
    return x

def unique(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate key {key!r}")
        result[key] = value
    return result

def canonical(path):
    obj = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
    return json.dumps(normalize(obj), sort_keys=True, allow_nan=False)

def main() -> int:
    ap=argparse.ArgumentParser()
    ap.add_argument("fresh", type=Path)
    ap.add_argument("recorded", type=Path)
    args=ap.parse_args()
    a=canonical(args.fresh)
    b=canonical(args.recorded)
    if a != b:
        print("RECORDED_JSON_MISMATCH", args.recorded)
        return 1
    print("RECORDED_JSON_MATCH", args.recorded)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
