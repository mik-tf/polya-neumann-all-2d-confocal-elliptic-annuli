# Provenance

How each layer of this package was produced and what it covers. Date: 2026-12-21.

## Author and tools

The mathematics, the proof architecture and the choice of theorem are the author's, Michaël Perreault. Claude (Anthropic) was used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting. The author is responsible for every claim.

## What is proved and by what

- **Analytic reductions (paper, Sections 2 to 4):** separation of variables for the Neumann problem on the confocal annulus, the Hellmann-Feynman sign, the exact radial Prüfer counting, outer-radius monotonicity, the radial affine quasi-isometry, the Weinberger and Szegő closure on a low-frequency range, and the focal-slit domination by the filled ellipse. These are written proofs, checked by hand and by the exact numerical probe below. They are not formalized in Lean.
- **Certificates (Stages 1 to 5):** five outward-rounded interval programs in C99 with zero `libm` calls. Each cell of the parameter half-plane is closed when a certified reach exceeds a target. The stage logs in `results/` are the raw transcripts of those runs.
- **Exact probe (Section 2.4):** 62,170 Neumann eigenvalues of the separated problem on a grid of 56 shapes (7,923 high-frequency evaluations), with zero violations. It is a corroboration, not a link in the proof.
- **Lean 4:** package `PolyaNeumannConfocal2D` (Lean v4.36.0, no Mathlib), 63 theorems over 8 modules, `lake build` and `leanchecker` exit 0 on all 9 modules, axioms limited to `propext`, `Classical.choice` and `Quot.sound`. The exact-rational seam cover is proved by kernel `decide`. The calculus facts and the per-box certificate bounds are typed hypotheses, so the master theorem is conditional on them. Section 9.2 of the paper gives the details.

## Build and run record

- The Stage 1 certificate and the Stage 5 parity harness are rebuilt and compared by `code/build_and_verify.sh`; its output is `results/build_and_parity.log` and `code/c99_build_check.log`.
- Stage 2 to 4 certificates were run at `-O0` on a general-purpose Linux x86\_64 host.
- Stage 5 was run as a distributed CPU sweep of the C99 certifier `code/stage5_final_closure_cert.c` over the nine open strips; the CPU and GPU wavefront drivers are companion code that no theorem depends on. The totals are 14,377 leaves, 816,790 cells, 4,345,116,346 slabs and 491.50 core-hours. A sampled `-O0` versus `-O2` spot-check of the Stage 5 core is in `results/stage5_spotcheck_O0_eq_O2.txt`. It is deterministic and is reproduced byte for byte by `code/stage5_spotcheck.sh`, which rebuilds each leaf box exactly from its quadtree id with `code/stage5_leaf_coords.c` (the naming rule of the distributed sweep driver, which is not shipped); all eleven reach words equal the original spot-check record. An earlier rerun with twelve-digit decimal boxes moved three words by 5, 45 and 19 ulps, every margin positive. The Stage 2 to 4 logs are checked by `code/stage2to4_transcript_audit.py`, not rerun, in the paper gate. A full independent rerun of Stage 2 at `-O0` (gcc 15.2.0, Intel Xeon E5-2640 v2, 3429 s, 2026-12-21) reproduced `results/stage2_hthin_and_outer_cert_O0.txt` byte for byte (SHA-256 34e0f7cbba056c0c02fb34946b7b4a1a4ba79e850f1e54520718a01d9e956680).
- The figures were rendered locally by `code/make_figures.py` (matplotlib, vector PDF). The two PDFs were built with `mdtexpdf convert` on a remote Linux host, because LaTeX is not installed on the authoring machine.

## Honest limits

- The long Stage 2 to 5 runs are shipped as logs. `build_and_verify.sh` does not repeat them.
- The Stage 5 CPU and GPU drivers are shipped for inspection. The 24-box parity harness checks that the arithmetic agrees across optimization levels. It is not itself a closure claim, and one of its 24 boxes does not close by design of that test.
- Strict inequality for all shapes is not claimed. The theorem is the non-strict inequality.
- The Lean package does not formalize the analytic proofs of Sections 2 to 4 or the interval arithmetic.

## Scrubbing of internal labels

The working notes and run transcripts this package was assembled from carried internal working labels in header comments and in the transcripts. Those labels were renamed by a mechanical text substitution. No numeric content in any log or source file was altered, and the shipped digests in `results/SHA256SUMS.txt` are those of the files as shipped.
