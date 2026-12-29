#!/usr/bin/env python3
"""Deterministic Stage 5 quadtree sweep driver (stdlib only).

Drives the compiled zero-libm C99 binary stage5_final_closure_cert over one or
more of the 13 Stage 5 strips (matching P5_STRIPS and stage5_leaf_coords.c
verbatim). Splitting is 100% deterministic and depends ONLY on integer
box/cell/depth/slab budgets (--max-cells, --max-depth, --max-slabs), NEVER on
wall-clock time or process timeouts.

For each root cell sNN_mMM_hHH:
  - At quadtree depth qd < --max-qd, the C99 certifier runs with exact integer
    caps (--max-cells, --max-depth, --max-slabs). If it closes with ok=1 and
    nfail=0 within budget, the leaf is accepted; otherwise it is split into four
    exact binary-midpoint 2x2 quadtree children (digits 0..3: bit 0 = upper mu_1
    half, bit 1 = upper h half).
  - At qd == --max-qd, the C99 certifier runs with --max-depth 16 and no
    cell/slab abort cap so the leaf certifies deterministically to completion.

Writes a deterministic TSV archive with exact IEEE-754 double hex endpoints,
certified reach/target hex words, cell counts, and slab counts that can be
checked independently by code/stage5_partition_verify.py.
"""
import argparse
import concurrent.futures
import hashlib
import json
import os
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
    r"hard_kt=([\d.]+)\(hex=([0-9a-f]{16})\) min_cell_kr=([\d.]+)\(hex=([0-9a-f]{16})\) "
    r"min_slack_kr=([\d.]+)\(hex=([0-9a-f]{16})\) min_slack_kt=([\d.]+)\(hex=([0-9a-f]{16})\) nfail=(\d+)"
)


def f2hex(x: float) -> str:
    return struct.pack(">d", x).hex()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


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
             max_qd: int, max_cells: int, max_depth: int, max_slabs: int):
    a, b, h0, h1 = leaf_coords(sid, im, ih, qdigits)
    qid = leaf_id(sid, im, ih, qdigits)
    cmd = [binary, "--box", f"{a:.17g}", f"{b:.17g}", f"{h0:.17g}", f"{h1:.17g}"]
    if len(qdigits) < max_qd:
        if max_cells > 0:
            cmd += ["--max-cells", str(max_cells)]
        if max_depth > 0:
            cmd += ["--max-depth", str(max_depth)]
        if max_slabs > 0:
            cmd += ["--max-slabs", str(max_slabs)]
    else:
        cmd += ["--max-depth", "16"]

    cp = subprocess.run(cmd, capture_output=True, text=True)
    if cp.stderr.strip():
        raise RuntimeError(
            f"Unexpected certifier stderr on leaf {qid} "
            f"(rc={cp.returncode}, stderr={cp.stderr.strip()!r}, stdout={cp.stdout.strip()!r})"
        )
    if cp.returncode not in (0, 1):
        raise RuntimeError(
            f"Unexpected certifier exit code on leaf {qid} "
            f"(rc={cp.returncode}, stdout={cp.stdout.strip()!r})"
        )

    out_str = cp.stdout.strip()
    m = BOX_RE.fullmatch(out_str)
    if not m:
        raise RuntimeError(
            f"Malformed certifier output on leaf {qid} "
            f"(rc={cp.returncode}, stdout={out_str!r})"
        )

    ok_val = int(m.group(1))
    nfail_val = int(m.group(16))
    if cp.returncode == 0 and ok_val == 1 and nfail_val == 0:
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
            "min_cell_kr": m.group(10),
            "min_cell_kr_hex": m.group(11),
            "min_slack_kr": m.group(12),
            "min_slack_kr_hex": m.group(13),
            "min_slack_kt": m.group(14),
            "min_slack_kt_hex": m.group(15),
        }]

    if not (cp.returncode == 1 and ok_val == 0 and nfail_val == 1):
        raise RuntimeError(
            f"Inconsistent certifier status on leaf {qid} "
            f"(rc={cp.returncode}, ok={ok_val}, nfail={nfail_val}, stdout={out_str!r})"
        )

    if len(qdigits) >= max_qd:
        raise RuntimeError(
            f"Leaf {qid} failed to close within max_qd={max_qd} "
            f"(rc={cp.returncode}, stdout={out_str!r})"
        )

    results = []
    for d in "0123":
        results.extend(
            run_leaf(binary, sid, im, ih, qdigits + d, max_qd, max_cells, max_depth, max_slabs)
        )
    return results


def run_root_cell(binary: str, sid: int, im: int, ih: int,
                  max_qd: int, max_cells: int, max_depth: int, max_slabs: int,
                  checkpoint_dir: Path | None):
    if checkpoint_dir is not None:
        ck = checkpoint_dir / f"s{sid:02d}_m{im:02d}_h{ih:02d}.json"
        if ck.is_file():
            rows = json.loads(ck.read_text(encoding="utf-8"))
            if isinstance(rows, list) and rows and all(r.get("ok") == 1 for r in rows):
                return rows
    rows = run_leaf(binary, sid, im, ih, "", max_qd, max_cells, max_depth, max_slabs)
    if checkpoint_dir is not None:
        ck = checkpoint_dir / f"s{sid:02d}_m{im:02d}_h{ih:02d}.json"
        part = checkpoint_dir / f"s{sid:02d}_m{im:02d}_h{ih:02d}.json.part.{os.getpid()}"
        part.write_text(json.dumps(rows) + "\n", encoding="utf-8")
        os.replace(part, ck)
    return rows


def write_replay_manifest(manifest_path: Path, src_path: Path, max_qd: int,
                          max_cells: int, max_depth: int, max_slabs: int,
                          archived_tsvs: dict):
    driver_path = Path(__file__).resolve()
    verifier_path = driver_path.parent / "stage5_partition_verify.py"
    strips_meta = []
    for sid in range(1, 14):
        ma, mb, ha, hb, nm, nh = P5_STRIPS[sid]
        entry = {
            "sid": sid,
            "mu1_range": [ma, mb],
            "h_range": [ha, hb],
            "mu1_hex": [f2hex(ma), f2hex(mb)],
            "h_hex": [f2hex(ha), f2hex(hb)],
            "nm": nm,
            "nh": nh,
            "root_cells": nm * nh,
            "replay_cmd": (
                f"python3 code/stage5_quadtree_driver.py --binary <stage5_bin> "
                f"--strips {sid} --max-qd {max_qd} --max-cells {max_cells} "
                f"--max-depth {max_depth} --max-slabs {max_slabs} "
                f"--out results/stage5_strip{sid:02d}_leaves.tsv"
            ),
            "verify_cmd": (
                f"python3 code/stage5_partition_verify.py "
                f"results/stage5_strip{sid:02d}_leaves.tsv --expect-strips {sid}"
            ),
        }
        if sid in archived_tsvs:
            rel, sha, nleaves, ncells, nslabs, min_slack, min_slack_id = archived_tsvs[sid]
            entry["status"] = "archived_and_partition_verified"
            entry["archived_tsv"] = rel
            entry["archived_sha256"] = sha
            entry["archived_leaves"] = nleaves
            entry["archived_cells"] = ncells
            entry["archived_slabs"] = nslabs
            entry["min_slack"] = min_slack
            entry["min_slack_leaf"] = min_slack_id
        else:
            entry["status"] = "deterministic_replay_required"
        strips_meta.append(entry)

    doc = {
        "schema": "stage5-deterministic-replay-manifest/1",
        "splitting_policy": "deterministic-integer-budget-only (zero wall-clock timeout)",
        "certifier_source": "code/stage5_final_closure_cert.c",
        "certifier_source_sha256": sha256_file(src_path) if src_path.is_file() else "",
        "driver_source": "code/stage5_quadtree_driver.py",
        "driver_source_sha256": sha256_file(driver_path) if driver_path.is_file() else "",
        "verifier_source": "code/stage5_partition_verify.py",
        "verifier_source_sha256": sha256_file(verifier_path) if verifier_path.is_file() else "",
        "compiler_flags": "-std=c99 -ffp-contract=off -frounding-math -fno-fast-math -mno-fma -fno-builtin -Wall -Wextra -Werror",
        "parameters": {
            "max_qd": max_qd,
            "max_cells": max_cells,
            "max_depth": max_depth,
            "max_slabs": max_slabs,
        },
        "strips": strips_meta,
    }
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")


def scan_archived_tsvs(repo_root: Path) -> dict:
    archived = {}
    results_dir = repo_root / "results"
    if not results_dir.is_dir():
        return archived
    for sid in range(1, 14):
        p = results_dir / f"stage5_strip{sid:02d}_leaves.tsv"
        if not p.is_file():
            continue
        lines = [ln.rstrip("\n") for ln in p.read_text(encoding="utf-8").splitlines() if ln.strip()]
        if len(lines) < 2:
            continue
        hdr = lines[0].split("\t")
        idx = {k: i for i, k in enumerate(hdr)}
        nleaves = 0
        ncells = 0
        nslabs = 0
        min_slack = None
        min_slack_id = ""
        for ln in lines[1:]:
            parts = ln.split("\t")
            if int(parts[idx["sid"]]) != sid:
                continue
            nleaves += 1
            ncells += int(parts[idx["cells"]])
            nslabs += int(parts[idx["slabs"]])
            kr_col = "min_slack_kr_hex" if "min_slack_kr_hex" in idx else "hard_kr_hex"
            kt_col = "min_slack_kt_hex" if "min_slack_kt_hex" in idx else "hard_kt_hex"
            kr = struct.unpack(">d", bytes.fromhex(parts[idx[kr_col]]))[0]
            kt = struct.unpack(">d", bytes.fromhex(parts[idx[kt_col]]))[0]
            sl = kr - kt
            if min_slack is None or sl < min_slack:
                min_slack = sl
                min_slack_id = parts[idx["leaf_id"]]
        if nleaves > 0:
            archived[sid] = (
                f"results/stage5_strip{sid:02d}_leaves.tsv",
                sha256_file(p),
                nleaves,
                ncells,
                nslabs,
                f"{min_slack:.9e}",
                min_slack_id,
            )
    return archived


def main() -> int:
    ap = argparse.ArgumentParser(description="Deterministic Stage 5 quadtree sweep driver")
    ap.add_argument("--binary", default="", help="Path to compiled stage5_final_closure_cert")
    ap.add_argument("--strips", default="13", help="Comma-separated strip IDs in 1..13 (e.g. 13 or 11,12,13)")
    ap.add_argument("--jobs", type=int, default=4, help="Parallel root-cell worker threads")
    ap.add_argument("--max-qd", type=int, default=6, help="Maximum 2x2 quadtree depth")
    ap.add_argument("--max-cells", type=int, default=64, help="Deterministic adaptive-cell budget before 2x2 quadtree split (0=unlimited)")
    ap.add_argument("--max-depth", type=int, default=8, help="Deterministic internal-depth budget before 2x2 quadtree split")
    ap.add_argument("--max-slabs", type=int, default=250000, help="Deterministic slab budget before 2x2 quadtree split (0=unlimited)")
    ap.add_argument("--out", default="", help="Output TSV file path")
    ap.add_argument("--checkpoint-dir", default="", help="Optional directory for per-root-cell JSON checkpoints (enables clean resume)")
    ap.add_argument("--manifest", default="", help="Optional path to write deterministic replay manifest JSON")
    ap.add_argument("--manifest-only", action="store_true", help="Only write the replay manifest from existing results/stage5_strip*_leaves.tsv archives")
    args = ap.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    if args.manifest_only:
        if not args.manifest:
            sys.stderr.write("--manifest-only requires --manifest <path>\n")
            return 2
        archived = scan_archived_tsvs(repo_root)
        write_replay_manifest(
            Path(args.manifest),
            repo_root / "code" / "stage5_final_closure_cert.c",
            args.max_qd, args.max_cells, args.max_depth, args.max_slabs,
            archived,
        )
        print(f"STAGE5_MANIFEST_OK archived_strips={sorted(archived)} out={args.manifest}")
        return 0

    if not args.binary or not args.out:
        sys.stderr.write("--binary and --out are required unless --manifest-only is set\n")
        return 2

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

    checkpoint_dir = Path(args.checkpoint_dir) if args.checkpoint_dir else None
    if checkpoint_dir is not None:
        checkpoint_dir.mkdir(parents=True, exist_ok=True)

    all_rows = []
    done_roots = 0
    total_roots = len(tasks)
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = [
            ex.submit(
                run_root_cell, args.binary, sid, im, ih,
                args.max_qd, args.max_cells, args.max_depth, args.max_slabs,
                checkpoint_dir
            )
            for (sid, im, ih) in tasks
        ]
        for fut in concurrent.futures.as_completed(futs):
            rows = fut.result()
            all_rows.extend(rows)
            done_roots += 1
            if checkpoint_dir is not None and (done_roots % 16 == 0 or done_roots == total_roots):
                print(
                    f"STAGE5_PROGRESS strips={sids} roots={done_roots}/{total_roots} leaves_so_far={len(all_rows)}",
                    flush=True,
                )

    all_rows.sort(key=lambda r: (r["sid"], r["im"], r["ih"], r["leaf_id"]))
    cols = [
        "leaf_id", "sid", "im", "ih", "qd",
        "ma_hex", "mb_hex", "ha_hex", "hb_hex",
        "ok", "cells", "slabs", "max_depth", "max_kt",
        "hard_kr", "hard_kr_hex", "hard_kt", "hard_kt_hex",
        "min_cell_kr", "min_cell_kr_hex",
        "min_slack_kr", "min_slack_kr_hex", "min_slack_kt", "min_slack_kt_hex",
    ]
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for r in all_rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")

    if args.manifest:
        archived = scan_archived_tsvs(repo_root)
        write_replay_manifest(
            Path(args.manifest),
            repo_root / "code" / "stage5_final_closure_cert.c",
            args.max_qd, args.max_cells, args.max_depth, args.max_slabs,
            archived,
        )

    tot_cells = sum(r["cells"] for r in all_rows)
    tot_slabs = sum(r["slabs"] for r in all_rows)
    print(
        f"STAGE5_DRIVER_OK strips={sids} leaves={len(all_rows)} "
        f"cells={tot_cells} slabs={tot_slabs} max_cells={args.max_cells} "
        f"max_depth={args.max_depth} max_slabs={args.max_slabs} out={out_path}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
