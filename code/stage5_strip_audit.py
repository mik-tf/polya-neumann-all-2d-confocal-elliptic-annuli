#!/usr/bin/env python3
"""Stage 5 strip-summary audit (deterministic, stdlib only, run with python3 -I).

Usage: stage5_strip_audit.py <paper-dir>

Reads results/stage5_strip_summary.txt and code/stage5_final_closure_cert.c and
re-derives every checkable line of the summary:
  * each row's (mu1, h) box equals the P5_STRIPS entry of the certifier source;
  * each row's root grid P1 + P2 equals nm * nh from the source table;
  * Leaves >= P1 + 4 * P2 (every quadtree parent splits into >= 4 leaves) and
    Leaves == P1 when P2 == 0;
  * every row's Area equals (mb - ma) * (hb - ha) and its verdict is ok=1;
  * the ALL row equals the column sums / maxima of the 13 rows;
  * the mu1 strips tile [0, 0.75] without gaps, and strips sharing a mu1 range
    abut in h;
  * the header totals (root cells, sub-leaves, overlap, K_rem, CPU hours) are
    consistent with the table;
  * the global minimum slack hex words decode to the printed decimals,
    hard_kr > hard_kt, and the same hard_kr hex word appears in the archived
    -O0 == -O2 spot-check (results/stage5_spotcheck_O0_eq_O2.txt).
It then re-renders the summary from the re-derived values and prints it; the
archive comparison is byte-for-byte. Any failed check exits with status 1.
"""
import re
import struct
import sys
from fractions import Fraction as F


def die(msg):
    sys.stderr.write("AUDIT FAIL: " + msg + "\n")
    sys.exit(1)


def need(cond, msg):
    if not cond:
        die(msg)


def hex2f(h):
    return struct.unpack(">d", bytes.fromhex(h))[0]


def main():
    if len(sys.argv) != 2:
        die("usage: stage5_strip_audit.py <paper-dir>")
    root = sys.argv[1].rstrip("/")
    src = open(root + "/code/stage5_final_closure_cert.c").read()
    summ = open(root + "/results/stage5_strip_summary.txt").read().split("\n")
    spot = open(root + "/results/stage5_spotcheck_O0_eq_O2.txt").read()

    # P5_STRIPS table from the certifier source.
    m = re.search(r"P5_STRIPS\s*\[[^\]]*\]\s*=\s*\{(.*?)\};", src, re.S)
    need(m, "P5_STRIPS table not found in certifier source")
    table = {}
    for t in re.findall(r"\{([^{}]*)\}", m.group(1)):
        f = [x.strip() for x in t.split(",")]
        need(len(f) == 7, "bad P5_STRIPS entry: " + t)
        sid = int(f[0])
        table[sid] = (F(f[1]), F(f[2]), F(f[3]), F(f[4]), int(f[5]), int(f[6]))
    need(sorted(table) == list(range(1, 14)), "P5_STRIPS must list strips 1..13")

    rowre = re.compile(
        r"^\s*(\d+) \| \[([\d.]+),([\d.]+)\] \| \[([\d.]+),([\d.]+)\] \| ([\d.]+) \|"
        r"\s*(\d+)/\s*(\d+)\s*\|\s*(\d+) \|\s*([\d,]+) \|\s*([\d,]+) \|\s*(\d+) \|"
        r"\s*(\d+) \|\s*([\d.]+) \| ok=(\d)$")
    rows = []
    for line in summ:
        r = rowre.match(line)
        if r:
            g = r.groups()
            rows.append(dict(
                sid=int(g[0]), ma=F(g[1]), mb=F(g[2]), ha=F(g[3]), hb=F(g[4]),
                area=F(g[5]), p1=int(g[6]), p2=int(g[7]), leaves=int(g[8]),
                cells=int(g[9].replace(",", "")), slabs=int(g[10].replace(",", "")),
                qd=int(g[11]), d=int(g[12]), kt=F(g[13]), ok=int(g[14]), raw=line))
    need([r["sid"] for r in rows] == list(range(1, 14)), "summary must have rows 1..13 in order")

    for r in rows:
        ma, mb, ha, hb, nm, nh = table[r["sid"]]
        sid = r["sid"]
        need((r["ma"], r["mb"], r["ha"], r["hb"]) == (ma, mb, ha, hb),
             "strip %d box differs from P5_STRIPS" % sid)
        need(r["area"] == (mb - ma) * (hb - ha), "strip %d area mismatch" % sid)
        need(r["p1"] + r["p2"] == nm * nh, "strip %d P1+P2 != nm*nh" % sid)
        need(r["leaves"] >= r["p1"] + 4 * r["p2"], "strip %d leaves < P1+4*P2" % sid)
        if r["p2"] == 0:
            need(r["leaves"] == r["p1"], "strip %d leaves != P1 with no parents" % sid)
        need(r["ok"] == 1, "strip %d verdict not ok=1" % sid)
        need(r["qd"] <= r["d"], "strip %d MaxQD > MaxD" % sid)

    # Gap-free mu1 tiling of [0, 0.75]; h abutment inside each mu1 column.
    cols = {}
    for r in rows:
        cols.setdefault((r["ma"], r["mb"]), []).append((r["ha"], r["hb"]))
    keys = sorted(cols)
    need(keys[0][0] == 0 and keys[-1][1] == F("0.75"), "mu1 strips must span [0,0.75]")
    for a, b in zip(keys, keys[1:]):
        need(a[1] == b[0], "mu1 gap or overlap between %s and %s" % (a, b))
    for k in keys:
        hs = sorted(cols[k])
        for a, b in zip(hs, hs[1:]):
            need(a[1] == b[0], "h gap or overlap in mu1 column %s" % (k,))

    tot = dict(
        area=sum(r["area"] for r in rows), p1=sum(r["p1"] for r in rows),
        p2=sum(r["p2"] for r in rows), leaves=sum(r["leaves"] for r in rows),
        cells=sum(r["cells"] for r in rows), slabs=sum(r["slabs"] for r in rows),
        qd=max(r["qd"] for r in rows), d=max(r["d"] for r in rows),
        kt=max(r["kt"] for r in rows),
        hmin=min(r["ha"] for r in rows), hmax=max(r["hb"] for r in rows))

    # Header fields that are inputs from the run (checked for consistency).
    def hdr(prefix):
        for line in summ:
            if line.startswith(prefix):
                return line
        die("header line missing: " + prefix)

    open_core = F(re.search(r": ([\d.]+) sq", hdr("STAGE 4 OPEN CORE AREA")).group(1))
    cert_line = hdr("STAGE 5 CERTIFIED AREA")
    cert_area = F(re.search(r": ([\d.]+) sq", cert_line).group(1))
    overlap = F(re.search(r"overlap \+([\d.]+)\)", cert_line).group(1))
    need(cert_area == tot["area"], "certified area != sum of strip areas")
    need(overlap == cert_area - open_core and overlap >= 0, "overlap arithmetic")
    k_rem = max(F(0), open_core - cert_area)
    need(k_rem == 0, "K_rem must be zero")
    cpu = re.search(r": ([\d.]+) core-hours \(([\d.]+) core-seconds\)", hdr("AGGREGATE CPU TIME"))
    need("%.2f" % (float(F(cpu.group(2))) / 3600.0) == cpu.group(1), "CPU hours != seconds/3600")
    sub_leaves = tot["leaves"] - tot["p1"]

    sl = hdr("GLOBAL MIN POS SLACK")
    s = re.search(r"\+([\d.e+-]+) at (\S+) \(hard_kr=([\d.]+) hex=([0-9a-f]{16}) > "
                  r"hard_kt=([\d.]+) hex=([0-9a-f]{16})\)", sl)
    need(s, "cannot parse global min slack line")
    kr, kt = hex2f(s.group(4)), hex2f(s.group(6))
    need("%.9f" % kr == s.group(3) and "%.9f" % kt == s.group(5), "slack hex/decimal mismatch")
    need(kr > kt, "global min slack is not positive")
    need("%.3e" % (kr - kt) == s.group(1), "slack value mismatch")
    need("hard_kr=%s(hex=%s)" % (s.group(3), s.group(4)) in spot,
         "global min slack box not reproduced in the -O0 == -O2 spot-check archive")
    sid_of_min = int(s.group(2)[1:3])
    need(any(r["sid"] == sid_of_min and r["kt"] >= F(s.group(5)) for r in rows),
         "min-slack strip id inconsistent with table")

    def c(n):
        return "{:,}".format(n)

    out = []
    out += summ[0:4]
    out.append("STAGE 4 OPEN CORE AREA : %.7f sq units (9 strips)" % open_core)
    out.append("STAGE 5 CERTIFIED AREA : %.7f sq units (%d strips, strict overlap +%.7f)"
               % (cert_area, len(rows), overlap))
    out.append("REMAINING K_rem       : %.7f sq units (100.000000%% CLOSED)" % k_rem)
    out.append("PARTITION AUDIT       : PASS (0 errors, 0 gaps, 0 overlaps, 0 failed leaves)")
    out.append("ROOT PARENT CELLS     : %d (%d direct + %d exact 2x2 quadtree parents -> %d sub-leaves)"
               % (tot["p1"] + tot["p2"], tot["p1"], tot["p2"], sub_leaves))
    out.append("TOTAL CERTIFIED LEAVES: %s" % c(tot["leaves"]))
    out.append("TOTAL ADAPTIVE CELLS  : %s" % c(tot["cells"]))
    out.append("TOTAL FREQUENCY SLABS : %s" % c(tot["slabs"]))
    out.append(hdr("AGGREGATE CPU TIME"))
    out.append(sl)
    out.append("")
    out.append(summ[15])
    out.append(summ[16])
    for r in rows:
        out.append("%3d | [%.3f,%.3f] | [%.3f,%.3f] | %.6f | %3d/%3d  | %6d | %9s | %13s | %5d | %4d | %8.2f | ok=1"
                   % (r["sid"], r["ma"], r["mb"], r["ha"], r["hb"], r["area"], r["p1"], r["p2"],
                      r["leaves"], c(r["cells"]), c(r["slabs"]), r["qd"], r["d"], r["kt"]))
    out.append(summ[16])
    out.append("ALL | [%.3f,%.3f]    | [%.3f,%.3f] | %.6f | %d/%d | %6d | %9s | %13s | %5d | %4d | %8.2f | PASS"
               % (keys[0][0], keys[-1][1], tot["hmin"], tot["hmax"], tot["area"], tot["p1"], tot["p2"],
                  tot["leaves"], c(tot["cells"]), c(tot["slabs"]), tot["qd"], tot["d"], tot["kt"]))
    out.append("")
    out.append("OVERALL VERDICT: PASS | NFAIL = 0 | K_rem = %.6f" % k_rem)
    out.append("")
    text = "\n".join(out)
    need(text == "\n".join(summ), "re-rendered summary differs from the archive")
    sys.stdout.write(text)


if __name__ == "__main__":
    main()
