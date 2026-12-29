# Provenance

How each layer of this package was produced and what it covers. Date: 2026-12-28 (v1.1).

## Author and tools

The mathematics, the proof architecture and the choice of theorem are the author's, Michaël Perreault. Claude (Anthropic) was used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting. The author is responsible for every claim.

## What is proved and by what

- **Analytic reductions (paper, Sections 2 to 4):** separation of variables for the Neumann problem on the confocal annulus, the Hellmann-Feynman sign, the exact radial Prüfer counting, outer-radius monotonicity, the radial affine quasi-isometry, the Weinberger and Szegő closure on a low-frequency range, and the focal-slit domination by the filled ellipse. These are written proofs, checked by hand and by the exact numerical probe below. They are not formalized in Lean.
- **Certificates (Stages 1 to 5):** five outward-rounded interval programs in C99 with zero `libm` calls. Each cell of the parameter half-plane is closed when a certified reach exceeds a target. The stage logs in `results/` are the raw transcripts of those runs.
- **Exact probe (Section 2.4):** 62,170 Neumann eigenvalues of the separated problem on a grid of 56 shapes (7,923 high-frequency evaluations), with zero violations. It is a corroboration, not a link in the proof.
- **Lean 4:** package `PolyaNeumannConfocal2D` (Lean v4.36.0, no Mathlib), 63 theorems over 8 modules, `lake build` and `leanchecker` exit 0 on all 9 modules, axioms limited to `propext`, `Classical.choice` and `Quot.sound`. The exact-rational seam cover is proved by kernel `decide`. The calculus facts and the per-box certificate bounds are typed hypotheses, so the master theorem is conditional on them. Section 9.2 of the paper gives the details.

## Build and run record

- The Stage 1 certificate and the Stage 5 parity harness are rebuilt and compared by `code/build_and_verify.sh`; its output is `results/build_and_parity.log` and `code/c99_build_check.log`.
- Stage 2 and 3 certificates were run at `-O0` on a general-purpose Linux x86\_64 host. In v1.1, Stage 4 (`code/stage4_compact_core_cert.c`) was updated to replace the legacy `8.0` denominator in `bulk_unimodal_tau_hi` with exact downward-rounded `2.0 * SQRT2.lo` (matching Stage 5), audited for `FMA=0`, `hwsqrt=0`, `x87=0`, `libm=0`, and fully re-certified across all 21 blocks (3,242 cells, 7,336,824 slabs, `NFAIL=0`) with byte-identical parity across `-O0`, `-O2`, and `-O1 -fsanitize=undefined` (zero UBSan diagnostics; archived in `results/stage4_compact_core_cert_O0.txt` and `results/stage4_parity_O0_O2_ubsan.txt`), passing `code/stage2to4_transcript_audit.py`.
- Stage 5 in v1.1 enforces strict `kr > kt`, outward-rounded `sub(1, del)` arguments to `iacos01`, the exact `2*sqrt(2)` radial slope denominator in `bulk_unimodal_tau_hi`, rigorous handling of intervals straddling `pi/4` in `F_tp_trap_lo` and `cos_q_hi`, the `(2q, B_1)` transition gap via `dF_2q_B1_ok_hi`, and the Double-Bonnet turning-point sawtooth bound via `vcut_min`, `F_prime_v_hi`, `psi_prime_v_lo`, and `psi_prime_top_lo` in `code/stage5_final_closure_cert.c` and `code/stage5_core.h`; bundles the strictly deterministic integer-budget quadtree sweep driver `code/stage5_quadtree_driver.py` (zero wall-clock timeouts; aborts cleanly on unexpected process errors or malformed output), full 13-strip replay manifest `results/stage5_replay_manifest.json`, and exact IEEE-754/dyadic partition verifier `code/stage5_partition_verify.py`; archives complete post-fix directly executed, machine-verified leaf datasets for **all thirteen strips** (`results/stage5_strip01_leaves.tsv` through `results/stage5_strip13_leaves.tsv`: 46,885 leaves, 534,373 adaptive cells, 2,259,606,544 slabs, zero legacy leaves, min per-cell slack `+2.417527867e-08` across all adaptive cells at `s02_m00_h10_q22321`), all passing `code/stage5_partition_verify.py` (`PARTITION_VERIFY_PASS`) and audited for zero tail-threshold violations and zero legacy leaves in `results/stage5_tail_threshold_audit.txt`, plus the regenerated 12-box spot-check (9 archived leaves and 3 refined child sub-boxes of archived leaves; `results/stage5_spotcheck_O0_eq_O2.txt` and `results/stage5_spotcheck_ubsan.txt`) and 24-box parity log (`results/stage5_ref24_O0.txt`); and verifies `-O0 == -O2 == UBSan` byte-identical parity with `FMA=0`, `hwsqrt=0`, `x87=0`, `libm=0`. The Stage 2 to 4 logs are checked by `code/stage2to4_transcript_audit.py`. A full independent rerun of Stage 2 at `-O0` (gcc 15.2.0, Intel Xeon E5-2640 v2, 3429 s, 2026-12-21) reproduced `results/stage2_hthin_and_outer_cert_O0.txt` byte for byte (SHA-256 34e0f7cbba056c0c02fb34946b7b4a1a4ba79e850f1e54520718a01d9e956680).
- The figures were rendered locally by `code/make_figures.py` (matplotlib, vector PDF). The two PDFs were built with `mdtexpdf convert` on a remote Linux host, because LaTeX is not installed on the authoring machine.

## Honest limits

- The long Stage 2 to 5 runs are shipped as logs. `build_and_verify.sh` does not repeat them.
- The Stage 5 CPU and GPU drivers are shipped for inspection. The 24-box parity harness checks that the arithmetic agrees across optimization levels. It is not itself a closure claim, and one of its 24 boxes does not close by design of that test.
- Strict inequality for all shapes is not claimed. The theorem is the non-strict inequality.
- The Lean package does not formalize the analytic proofs of Sections 2 to 4 or the interval arithmetic.

## Scrubbing of internal labels

The working notes and run transcripts this package was assembled from carried internal working labels in header comments and in the transcripts. Those labels were renamed by a mechanical text substitution. No numeric content in any log or source file was altered, and the shipped digests in `results/SHA256SUMS.txt` are those of the files as shipped.
