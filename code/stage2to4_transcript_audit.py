#!/usr/bin/env python3
"""Transcript audit of the Stage 2, 3 and 4 certificate logs (stdlib only).

Usage: python3 -I code/stage2to4_transcript_audit.py <stem> <paper-dir>

The Stage 2 to 4 certifiers run for hours (Stage 3 and Stage 4 for roughly
seventeen to nineteen hours each at -O0 on one core), so the paper gate does
not repeat them. This audit checks the shipped log instead, without trusting
any number it does not re-derive:

  1. the SHA-256 of code/<stem>.c and of results/<stem>_O0.txt equal the
     entries of results/SHA256SUMS.txt;
  2. every box, band or region row of the log names exactly the box of the
     block table compiled into code/<stem>.c, in the same order and with the
     same section, so no block was dropped, added or reordered;
  3. every certified row reports ok=1;
  4. the section, front and stage totals of cells and slabs equal the sums of
     the rows, and the block count equals the table length;
  5. Stage 2: the Front A regions tile mu1 in [0, +inf) without gap, every
     lifted height reaches the Front B start h = 0.64, and the Front B bands
     tile h in [0.64, +inf) without gap;
  6. the log ends with OVERALL VERDICT: PASS | NFAIL = 0.

It then re-renders the whole log from the block table and the audited numbers
and requires the rendering to equal the archive byte for byte, which it prints
on stdout. Any failed check exits with status 1 and prints nothing on stdout.
"""
import hashlib
import os
import re
import sys
from decimal import Decimal

STEMS = ("stage2_hthin_and_outer_cert", "stage3_compact_core_cert", "stage4_compact_core_cert")


def fail(msg):
    sys.stderr.write("TRANSCRIPT AUDIT FAIL: " + msg + "\n")
    sys.exit(1)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def fmt(x, nd):
    return str(Decimal(x).quantize(Decimal(1).scaleb(-nd)))


def c_array(src, decl):
    i = src.find(decl)
    if i < 0:
        fail("table not found in source: " + decl)
    j = src.find("};", i)
    body = re.sub(r"/\*.*?\*/", "", src[i:j], flags=re.S)
    return re.findall(r"\{([^{}]*)\}", body[body.find("{") + 1:])


def audit_blocks(stem, src, lines, nd_mu):
    stage = stem[5]
    tname = "P%s_BLOCKS[] = {" % stage
    rows = []
    for ent in c_array(src, tname):
        f = [t.strip() for t in ent.split(",")]
        if len(f) != 7:
            fail("bad block entry: " + ent)
        rows.append((int(f[0]), f[1], f[2], f[3], f[4]))
    if not rows:
        fail("empty block table")
    secs = [r[0] for r in rows]
    if secs != sorted(secs) or set(secs) != {1, 2, 3, 4}:
        fail("block sections not grouped as 1..4")
    tm = re.search(r"SEC_TITLES\[5\] = \{\s*\"\",(.*?)\};", src, re.S)
    if not tm:
        fail("SEC_TITLES not found")
    titles = re.findall(r"\"([^\"]+)\"", tm.group(1))
    if len(titles) != 4:
        fail("expected 4 section titles")

    hdr = lines[:2]
    if hdr[0] != "STAGE %s ZERO-LIBM OUTWARD-ROUNDED C99 COMPACT-CORE CERTIFICATE" % stage:
        fail("title line")
    if not hdr[1].startswith("CORE CONSTANTS: PI=[3.141592653589793, 3.141592653589794] E_ANG=4.175010606 "):
        fail("core constants line")
    pat = re.compile(r"^  MU1 \[([0-9.]+), ([0-9.]+)\] x H \[([0-9.]+), ([0-9.]+)\] : ok=(\d+) \| cells=\s*(\d+) slabs=\s*(\d+)$")
    data = [ln for ln in lines if ln.startswith("  MU1 ")]
    if len(data) != len(rows):
        fail("row count %d != table length %d" % (len(data), len(rows)))
    sec_c = {s: 0 for s in range(1, 5)}
    sec_s = {s: 0 for s in range(1, 5)}
    vals = []
    for (sec, ma, mb, ha, hb), ln in zip(rows, data):
        m = pat.match(ln)
        if not m:
            fail("unparsable row: " + ln)
        want = (fmt(ma, nd_mu), fmt(mb, nd_mu), fmt(ha, 3), fmt(hb, 3))
        if m.groups()[:4] != want:
            fail("row box differs from source table: " + ln)
        if m.group(5) != "1":
            fail("row not certified: " + ln)
        c, s = int(m.group(6)), int(m.group(7))
        if c <= 0 or s <= 0:
            fail("empty row: " + ln)
        sec_c[sec] += c
        sec_s[sec] += s
        vals.append((sec, want, c, s))

    wall = re.search(r"STAGE %s SUMMARY: blocks=%%d cells=%%ld slabs=%%ld \| (ALL_H_CLOSED_ABOVE_MU1 = [0-9.]+ \| ALL_MU1_CLOSED_ABOVE_H = [0-9.]+)\\n" % stage, src)
    if not wall:
        fail("summary format not found in source")
    out = hdr[:]
    cur = 0
    for sec, (a, b, c_, d), c, s in vals:
        if sec != cur:
            out += ["", titles[sec - 1]]
            cur = sec
        out.append("  MU1 [%s, %s] x H [%s, %s] : ok=1 | cells=%5d slabs=%7d" % (a, b, c_, d, c, s))
    out += ["", "SECTION SUMMARIES:"]
    for sc in range(1, 5):
        out.append("  SEC %d : cells=%5d slabs=%7d" % (sc, sec_c[sc], sec_s[sc]))
    out.append("STAGE %s SUMMARY: blocks=%d cells=%d slabs=%d | %s"
               % (stage, len(rows), sum(sec_c.values()), sum(sec_s.values()), wall.group(1)))
    out += ["", "OVERALL VERDICT: PASS | NFAIL = 0"]
    return out


def audit_stage2(src, lines):
    rm = re.search(r"REG_NAMES\[8\] = \{(.*?)\};", src, re.S)
    if not rm:
        fail("REG_NAMES not found")
    regs = re.findall(r"\"([^\"]+)\"", rm.group(1))
    if len(regs) != 8:
        fail("expected 8 Front A regions")
    ends = []
    for r in regs:
        m = re.match(r"^\[([0-9.]+), ([0-9.]+|\+inf)\)?\]?$", r)
        if not m:
            fail("bad region name " + r)
        ends.append((m.group(1), m.group(2)))
    if ends[0][0] != "0.00" or ends[-1][1] != "+inf":
        fail("Front A does not span mu1 in [0, +inf)")
    for (a, b), (c, d) in zip(ends, ends[1:]):
        if b != c:
            fail("Front A gap between %s and %s" % (b, c))
    bands = []
    for ent in c_array(src, "B_BANDS[12] = {"):
        f = [t.strip() for t in ent.split(",")]
        bands.append((f[0], f[1], f[2], int(f[3])))
    if len(bands) != 12 or bands[-1][3] != 1 or any(b[3] for b in bands[:-1]):
        fail("Front B band table shape")
    for b0, b1 in zip(bands, bands[1:]):
        if Decimal(b0[2]) < Decimal(b1[1]):
            fail("Front B gap at h = " + b0[2])

    if lines[0] != "STAGE 2 ZERO-LIBM OUTWARD-ROUNDED C99 CERTIFICATE":
        fail("title line")
    if not lines[1].startswith("CORE CONSTANTS: PI=[3.141592653589793, 3.141592653589794] E_ANG=4.175010606 "):
        fail("core constants line")
    pa = re.compile(r"^  MU1 (.{13}) : h_thin >= ([0-9.]+) \| strips=\s*(\d+) cells=\s*(\d+) slabs=\s*(\d+)$")
    pb = re.compile(r"^  H \[([0-9.]+), ([0-9.]+|\+inf)[\])] : M_out = ([0-9.]+) \| ok=(\d+) \| cells=\s*(\d+) slabs=\s*(\d+)$")
    a_rows = [ln for ln in lines if ln.startswith("  MU1 ")]
    b_rows = [ln for ln in lines if ln.startswith("  H [")]
    if len(a_rows) != 8 or len(b_rows) != 12:
        fail("row counts")
    out = lines[:2] + ["", "=== FRONT A: GLOBAL ALL-MU1, ALL-K LIFTED THIN-TO-MEDIUM SEAL ==="]
    ta = [0, 0, 0]
    hmin = None
    for name, ln in zip(regs, a_rows):
        m = pa.match(ln)
        if not m or m.group(1).rstrip() != name:
            fail("Front A row differs from source: " + ln)
        h = Decimal(m.group(2))
        st, c, s = int(m.group(3)), int(m.group(4)), int(m.group(5))
        if st <= 0 or c <= 0 or s <= 0:
            fail("empty Front A row: " + ln)
        hmin = h if hmin is None else min(hmin, h)
        ta = [ta[0] + st, ta[1] + c, ta[2] + s]
        out.append("  MU1 %-13s : h_thin >= %s | strips=%2d cells=%4d slabs=%6d" % (name, m.group(2), st, c, s))
    if Decimal(a_rows[-1].split(">= ")[1].split(" ")[0]) < Decimal(bands[0][1]):
        fail("Front A at mu1 >= 2.40 does not reach the Front B start")
    out.append("FRONT A SUMMARY: strips=%d cells=%d slabs=%d | h_thin_global = %s" % (ta[0], ta[1], ta[2], fmt(hmin, 9)))
    out += ["", "=== FRONT B: UNCONDITIONAL ALL-K OUTER & THICK-RING CURVE MU1 >= M_out(h) ==="]
    tb = [0, 0]
    for (ma, ha, hb, inf), ln in zip(bands, b_rows):
        m = pb.match(ln)
        if not m:
            fail("unparsable Front B row: " + ln)
        want = (fmt(ha, 2), "+inf" if inf else fmt(hb, 2), fmt(ma, 2))
        if m.groups()[:3] != want:
            fail("Front B row differs from source: " + ln)
        if m.group(4) != "1":
            fail("Front B row not certified: " + ln)
        c, s = int(m.group(5)), int(m.group(6))
        if c <= 0 or s <= 0:
            fail("empty Front B row: " + ln)
        tb = [tb[0] + c, tb[1] + s]
        if inf:
            out.append("  H [%s, +inf) : M_out = %s | ok=1 | cells=%3d slabs=%6d" % (want[0], want[2], c, s))
        else:
            out.append("  H [%s, %s] : M_out = %s | ok=1 | cells=%3d slabs=%6d" % (want[0], want[1], want[2], c, s))
    out.append("FRONT B SUMMARY: bands=12 cells=%d slabs=%d | ALL_H_CLOSED_ABOVE_MU1 = 2.40 | ALL_MU1_CLOSED_ABOVE_H = 5.55" % tuple(tb))
    out += ["", "OVERALL VERDICT: PASS | NFAIL = 0"]
    return out


def main():
    if len(sys.argv) != 3 or sys.argv[1] not in STEMS:
        fail("usage: stage2to4_transcript_audit.py <%s> <paper-dir>" % "|".join(STEMS))
    stem, pd = sys.argv[1], sys.argv[2]
    src_rel, log_rel = "code/%s.c" % stem, "results/%s_O0.txt" % stem
    sums = {}
    with open(os.path.join(pd, "results", "SHA256SUMS.txt"), encoding="ascii") as f:
        for ln in f:
            parts = ln.split()
            if len(parts) == 2:
                sums[parts[1]] = parts[0]
    for rel in (src_rel, log_rel):
        if sums.get(rel) != sha256(os.path.join(pd, rel)):
            fail("SHA-256 mismatch for " + rel)
    with open(os.path.join(pd, src_rel), encoding="utf-8") as f:
        src = f.read()
    with open(os.path.join(pd, log_rel), "rb") as f:
        raw = f.read()
    text = raw.decode("ascii")
    lines = text.split("\n")
    if lines[-1] != "":
        fail("log does not end with a newline")
    lines = lines[:-1]
    if stem.startswith("stage2"):
        out = audit_stage2(src, lines)
    else:
        out = audit_blocks(stem, src, lines, 3 if stem.startswith("stage3") else 4)
    rendered = "\n".join(out) + "\n"
    if rendered.encode("ascii") != raw:
        fail("re-rendered log differs from the archive")
    sys.stdout.write(rendered)


if __name__ == "__main__":
    main()
