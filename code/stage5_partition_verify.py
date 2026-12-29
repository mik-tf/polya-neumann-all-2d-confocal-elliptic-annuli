#!/usr/bin/env python3
"""Exact quadtree partition and leaf-archive verifier for Stage 5 (stdlib only).

Reads a Stage 5 leaf archive TSV produced by code/stage5_quadtree_driver.py and
verifies for every strip present in the archive:
  1. Every leaf_id parses cleanly as sNN_mMM_hHH[_qDDD] with digits in 0..3.
  2. Every leaf's IEEE-754 double hex endpoints (ma_hex, mb_hex, ha_hex, hb_hex)
     match the exact binary-midpoint quadtree coordinates derived from P5_STRIPS
     (identical to code/stage5_leaf_coords.c).
  3. Every leaf has ok=1 and strict hard_kr > hard_kt when decoded from IEEE-754
     double hex words, matching the printed decimal values.
  4. For every root cell (im, ih) of every covered strip (0 <= im < nm, 0 <= ih < nh),
     the quadtree leaves form a prefix-free, gap-free, overlap-free exact partition
     of the unit square [0, 1]^2 (dyadic measure sum == Fraction(1, 1)).
"""
import argparse
import re
import struct
import sys
from fractions import Fraction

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

ID_RE = re.compile(r"^s(\d{2})_m(\d{2})_h(\d{2})(?:_q([0-3]+))?$")


def f2hex(x: float) -> str:
    return struct.pack(">d", x).hex()


def hex2f(h: str) -> float:
    return struct.unpack(">d", bytes.fromhex(h))[0]


def expected_coords(sid: int, im: int, ih: int, qdigits: str):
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


def die(msg: str) -> None:
    sys.stderr.write(f"PARTITION_VERIFY_FAIL: {msg}\n")
    sys.exit(1)


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify Stage 5 leaf archive and exact quadtree partition")
    ap.add_argument("tsv", help="Path to Stage 5 leaf archive TSV")
    ap.add_argument("--expect-strips", default="", help="Optional comma-separated strip IDs required")
    args = ap.parse_args()

    with open(args.tsv, "r", encoding="utf-8") as f:
        lines = [ln.rstrip("\n") for ln in f if ln.strip()]
    if len(lines) < 2:
        die("Archive is empty")
    hdr = lines[0].split("\t")
    idx = {k: i for i, k in enumerate(hdr)}
    req = [
        "leaf_id", "sid", "im", "ih", "qd",
        "ma_hex", "mb_hex", "ha_hex", "hb_hex",
        "ok", "cells", "slabs", "max_depth", "max_kt",
        "hard_kr", "hard_kr_hex", "hard_kt", "hard_kt_hex",
        "min_cell_kr", "min_cell_kr_hex",
        "min_slack_kr", "min_slack_kr_hex", "min_slack_kt", "min_slack_kt_hex",
    ]
    for k in req:
        if k not in idx:
            die(f"Missing column {k}")

    by_root = {}
    strips_seen = set()
    min_slack = None
    min_slack_id = None
    tot_cells = 0
    tot_slabs = 0
    tot_leaves = 0

    for lineno, ln in enumerate(lines[1:], start=2):
        parts = ln.split("\t")
        if len(parts) != len(hdr):
            die(f"Line {lineno}: wrong column count")
        qid = parts[idx["leaf_id"]]
        m = ID_RE.match(qid)
        if not m:
            die(f"Line {lineno}: invalid leaf_id {qid}")
        sid, im, ih = int(m.group(1)), int(m.group(2)), int(m.group(3))
        qdigits = m.group(4) or ""
        if sid not in P5_STRIPS:
            die(f"Line {lineno}: unknown strip {sid}")
        _, _, _, _, nm, nh = P5_STRIPS[sid]
        if not (0 <= im < nm and 0 <= ih < nh):
            die(f"Line {lineno}: root cell out of range ({im},{ih}) for strip {sid}")
        if (int(parts[idx["sid"]]), int(parts[idx["im"]]), int(parts[idx["ih"]]), int(parts[idx["qd"]])) != (sid, im, ih, len(qdigits)):
            die(f"Line {lineno}: metadata mismatch for {qid}")

        a, b, h0, h1 = expected_coords(sid, im, ih, qdigits)
        if (parts[idx["ma_hex"]], parts[idx["mb_hex"]], parts[idx["ha_hex"]], parts[idx["hb_hex"]]) != (
            f2hex(a), f2hex(b), f2hex(h0), f2hex(h1)
        ):
            die(f"Line {lineno}: IEEE-754 endpoint hex mismatch for {qid}")

        if int(parts[idx["ok"]]) != 1:
            die(f"Line {lineno}: leaf {qid} has ok != 1")

        kr = hex2f(parts[idx["hard_kr_hex"]])
        kt = hex2f(parts[idx["hard_kt_hex"]])
        if f"{kr:.9f}" != parts[idx["hard_kr"]] or f"{kt:.9f}" != parts[idx["hard_kt"]]:
            die(f"Line {lineno}: kr/kt decimal/hex mismatch for {qid}")
        if not (kr > kt):
            die(f"Line {lineno}: strict reach > target failed for {qid} ({kr} <= {kt})")

        mkr = hex2f(parts[idx["min_cell_kr_hex"]])
        skr = hex2f(parts[idx["min_slack_kr_hex"]])
        skt = hex2f(parts[idx["min_slack_kt_hex"]])
        if f"{mkr:.9f}" != parts[idx["min_cell_kr"]] or f"{skr:.9f}" != parts[idx["min_slack_kr"]] or f"{skt:.9f}" != parts[idx["min_slack_kt"]]:
            die(f"Line {lineno}: min_cell/min_slack decimal/hex mismatch for {qid}")
        if not (mkr > 0.0 and skr > skt):
            die(f"Line {lineno}: per-cell strict reach > target failed for {qid} (min_cell_kr={mkr}, min_slack_kr={skr} <= min_slack_kt={skt})")

        slack = skr - skt
        if min_slack is None or slack < min_slack:
            min_slack = slack
            min_slack_id = qid

        by_root.setdefault((sid, im, ih), []).append(qdigits)
        strips_seen.add(sid)
        tot_cells += int(parts[idx["cells"]])
        tot_slabs += int(parts[idx["slabs"]])
        tot_leaves += 1

    if args.expect_strips:
        expected_sids = {int(x.strip()) for x in args.expect_strips.split(",") if x.strip()}
        if strips_seen != expected_sids:
            die(f"Expected strips {sorted(expected_sids)}, found {sorted(strips_seen)}")

    for sid in sorted(strips_seen):
        _, _, _, _, nm, nh = P5_STRIPS[sid]
        for im in range(nm):
            for ih in range(nh):
                qlist = by_root.get((sid, im, ih))
                if not qlist:
                    die(f"Missing root cell s{sid:02d}_m{im:02d}_h{ih:02d}")
                if len(qlist) != len(set(qlist)):
                    die(f"Duplicate leaf in s{sid:02d}_m{im:02d}_h{ih:02d}")
                # Prefix-free check (guarantees zero overlap)
                qsorted = sorted(qlist)
                for a_q, b_q in zip(qsorted, qsorted[1:]):
                    if b_q.startswith(a_q):
                        die(f"Overlapping leaves in s{sid:02d}_m{im:02d}_h{ih:02d}: {a_q} vs {b_q}")
                # Exact dyadic area sum == 1 (guarantees zero gap)
                area_sum = sum(Fraction(1, 4 ** len(q)) for q in qlist)
                if area_sum != Fraction(1, 1):
                    die(f"Incomplete partition in s{sid:02d}_m{im:02d}_h{ih:02d}: sum={area_sum}")

    print(
        f"PARTITION_VERIFY_PASS strips={sorted(strips_seen)} leaves={tot_leaves} "
        f"cells={tot_cells} slabs={tot_slabs} min_slack={min_slack:.9e} at {min_slack_id}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
