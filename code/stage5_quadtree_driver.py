#!/usr/bin/env python3
"""Deterministic Stage 5 quadtree sweep driver (stdlib only).

Drives the compiled zero-libm C99 binary stage5_final_closure_cert over one or
more of the 13 Stage 5 strips (matching P5_STRIPS and stage5_leaf_coords.c
verbatim). Each root cell sNN_mMM_hHH is certified directly first; if a leaf
fails or exceeds --leaf-timeout seconds, it is split into four exact binary-
midpoint 2x2 quadtree children (digits 0..3: bit 0 = upper mu_1 half, bit 1 =
upper h half) up to --max-qd.

Writes a deterministic TSV archive with exact IEEE-754 double hex endpoints,
certified reach/target hex words, cell counts, and slab counts that can be
checked independently by code/stage5_partition_verify.py.
"""
import argparse
import concurrent.futures
import re
import struct
import subprocess
import sys
from pathlib import Path

P5_STRIPS = {
    1:  (0.000, 0.075, 0.150, 1.200, 8, 32),
    2:  (0.000, 0.075, 1.200, 4.070, 6, 32),
    3:  (0.075, 0.150, 0.150, 1.200, 8, 32),
    4:  (0.075, 0.150, 1.200, 4.000, 6, 32),
    5:  (0.150, 0.250, 0.164, 1.200, 8, 32),
    6:  (0.150, 0.250, 1.200, 3.950, 6, 32),
    7:  (0.250, 0.350, 0.164, 1.200, 8, 32),
    8:  (0.250, 0.350, 1.200, 3.650, 6, 32),
    9:  (0.350, 0.425, 0.224, 3.200, 6, 32),
    10: (0.425, 0.500, 0.307, 3.200, 6, 32),
    11: (0.500, 0.550, 0.589, 3.000, 4, 24),
    12: (0.550, 0.650, 0.699, 3.000, 6, 24),
    13: (0.650, 0.750, 1.449, 2.600, 6, 16),
}

BOX_RE = re.compile(
    r"BOX \[[^\]]+\]x\[[^\]]+\] ok=(\d+) cells=(\d+) slabs=(\d+) "
    r"max_depth=(\d+) max_kt=([\d.]+) hard_kr=([\d.]+)\(hex=([0-9a-f]{16})\) "
    r"hard_kt=([\d.]+)\(hex=([0-9a-f]{16})\) nfail=(\d+)"
)


def f2hex(x: float) -> str:
    return struct.pack(">d", x).hex()


def leaf_coords(sid: int, im: int, ih: int, qdigits: str):
    ma, mb, ha, hb, nm, nh = P5_STRIPS[sid]
    a = ma + ((mb - ma) * float(im)) / float(nm)
    b = mb if im == nm - 1 else (ma + ((mb - ma) * float(im + 1)) / float(nm))
    h0 = ha + ((hb - ha) * float(ih)) / float(nh)
    h1 = hb if ih == nh - 1 else (ha + ((hb - ha) * float(ih + 1)) / float(nh))
    for ch in qdigits:
        d = int(ch)
        mm = 0.5 * (a + b)
        hm = 0.5 * (h0 + h1)
        if d & 1:
            a = mm
        else:
            b = mm
        if d & 2:
            h0 = hm
        else:
            h1 = hm
    return a, b, h0, h1


def leaf_id(sid: int, im: int, ih: int, qdigits: str) -> str:
    base = f"s{sid:02d}_m{im:02d}_h{ih:02d}"
    return f"{base}_q{qdigits}" if qdigits else base


def run_leaf(binary: str, sid: int, im: int, ih: int, qdigits: str,
             max_qd: int, timeout_s: float):
    a, b, h0, h1 = leaf_coords(sid, im, ih, qdigits)
    qid = leaf_id(sid, im, ih, qdigits)
    cmd = [binary, "--box", f"{a:.17g}", f"{b:.17g}", f"{h0:.17g}", f"{h1:.17g}"]
    try:
        cp = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_s)
        m = BOX_RE.search(cp.stdout)
        if cp.returncode == 0 and m and int(m.group(1)) == 1 and int(m.group(10)) == 0:
            return [{
                "leaf_id": qid,
                "sid": sid,
                "im": im,
                "ih": ih,
                "qd": len(qdigits),
                "ma_hex": f2hex(a),
                "mb_hex": f2hex(b),
                "ha_hex": f2hex(h0),
                "hb_hex": f2hex(h1),
                "ok": 1,
                "cells": int(m.group(2)),
                "slabs": int(m.group(3)),
                "max_depth": int(m.group(4)),
                "max_kt": m.group(5),
                "hard_kr": m.group(6),
                "hard_kr_hex": m.group(7),
                "hard_kt": m.group(8),
                "hard_kt_hex": m.group(9),
            }]
    except subprocess.TimeoutExpired:
        pass

    if len(qdigits) >= max_qd:
        raise RuntimeError(f"Leaf {qid} failed to close within max_qd={max_qd}")

    results = []
    for d in "0123":
        results.extend(run_leaf(binary, sid, im, ih, qdigits + d, max_qd, timeout_s))
    return results


def main() -> int:
    ap = argparse.ArgumentParser(description="Deterministic Stage 5 quadtree sweep driver")
    ap.add_argument("--binary", required=True, help="Path to compiled stage5_final_closure_cert")
    ap.add_argument("--strips", default="13", help="Comma-separated strip IDs in 1..13 (e.g. 13 or 1,2,...,13)")
    ap.add_argument("--jobs", type=int, default=4, help="Parallel root-cell worker threads")
    ap.add_argument("--max-qd", type=int, default=6, help="Maximum 2x2 quadtree depth")
    ap.add_argument("--leaf-timeout", type=float, default=120.0, help="Seconds before splitting a leaf")
    ap.add_argument("--out", required=True, help="Output TSV file path")
    args = ap.parse_args()

    sids = [int(x.strip()) for x in args.strips.split(",") if x.strip()]
    for sid in sids:
        if sid not in P5_STRIPS:
            sys.stderr.write(f"Invalid strip id: {sid}\n")
            return 2

    tasks = []
    for sid in sids:
        _, _, _, _, nm, nh = P5_STRIPS[sid]
        for im in range(nm):
            for ih in range(nh):
                tasks.append((sid, im, ih))

    all_rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = [ex.submit(run_leaf, args.binary, sid, im, ih, "", args.max_qd, args.leaf_timeout)
                for (sid, im, ih) in tasks]
        for fut in futs:
            all_rows.extend(fut.result())

    all_rows.sort(key=lambda r: (r["sid"], r["im"], r["ih"], r["leaf_id"]))
    cols = [
        "leaf_id", "sid", "im", "ih", "qd",
        "ma_hex", "mb_hex", "ha_hex", "hb_hex",
        "ok", "cells", "slabs", "max_depth", "max_kt",
        "hard_kr", "hard_kr_hex", "hard_kt", "hard_kt_hex",
    ]
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for r in all_rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")

    tot_cells = sum(r["cells"] for r in all_rows)
    tot_slabs = sum(r["slabs"] for r in all_rows)
    print(f"STAGE5_DRIVER_OK strips={sids} leaves={len(all_rows)} cells={tot_cells} slabs={tot_slabs} out={out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
