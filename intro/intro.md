---
title: "Every Confocal Elliptic Ring Obeys the Free-Edge Bound: An Introduction to the Neumann Proof"
description: "A plain-language companion introduction to Neumann Pólya's Conjecture for All Two-Dimensional Confocal Elliptic Annuli."
author: "Michaël Perreault"
date: "2026-12-28"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Every confocal elliptic ring obeys the free-edge bound"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** This companion introduction to the research paper *Neumann Pólya's Conjecture for All Two-Dimensional Confocal Elliptic Annuli* explains, in plain words, how a more than seventy-year-old counting inequality for a drum with free edges is proved for every ring bounded by two confocal ellipses, including the limiting case where the hole shrinks to a straight crack between the two foci. The proof cuts the space of shapes into five stages and closes each region with a computer certificate that cannot round in the wrong direction, and is accompanied by a standalone Lean 4 formalization.

**Keywords.** Pólya's conjecture; Neumann eigenvalues; Weyl law; confocal elliptic annuli; Mathieu functions; interval arithmetic; Lean 4.

*Version 1.1, 2026-12-28. DOI: [10.5281/zenodo.25503160](https://doi.org/10.5281/zenodo.25503160). This text is licensed under CC BY 4.0.*

# A drum with free edges {#sec.intro}

Strike a drum and it rings with a list of pure tones. The shape of the drum decides which tones appear. For a drum whose rim is clamped, the tones are the Dirichlet eigenvalues of the Laplacian. For a plate or membrane whose edge is left completely free, the tones are the Neumann eigenvalues, and the lowest one is always zero, because the whole plate can slide up and down without bending.

Pick a pitch $k$ and count the tones that sit at or below it. Call that number $N_N(k)$. In 1912 Hermann Weyl showed that for a large pitch the count is close to a simple area formula, $|\Omega| k^2 / (4\pi)$, where $|\Omega|$ is the area of the drum [Wey12]. In 1954 George Pólya asked whether the clamped count never exceeds that formula [Pol54], and the matching question for free edges is whether the free count never falls below it. Pólya proved the claim for shapes that tile the plane [Pol61], and Kellner completed the free-edge case for all such shapes [Kel66]. Szegő and Weinberger proved that the lowest nonzero free tone cannot be too high for a given area [Sze54, Wei56], which settles only the first step.

Free-edge drums are in some ways harder than clamped ones, because the counting function starts at one, not zero, and every boundary wiggle matters. The claim to prove is that for every pitch $k \ge 0$,
$$N_N(k) \;\ge\; \frac{|\Omega|}{4\pi}\,k^2 .$$

\begin{figure}[H]
\centering
\includegraphics[width=0.96\linewidth]{figures/fig_intro_drums.pdf}
\caption{Three drums that appear in this story. A solid drum, a drum with a hole, and a drum with a straight crack between two points. In the paper the hole and the crack are bounded by confocal ellipses.}
\label{fig:intro-drums}
\end{figure}

<!-- audio-description
Three side-by-side shapes. The first is a solid oval drum. The second is an oval ring with an oval hole. The third is an oval with a straight horizontal crack through the middle.
-->

Figure 1 shows the three kinds of shape that matter here. A drum with a hole is called doubly connected, and the known tiling and ball results do not reach it. The most natural family with a hole that is not a circle uses two ellipses that share the same pair of focal points. Such a ring is called a confocal elliptic annulus. As the inner ellipse is squeezed flatter, it collapses onto the segment between the foci, and the ring becomes a solid ellipse with a crack, which is the focal slit.

# One map of all shapes {#sec.map}

Every confocal elliptic ring is described by two numbers. The first, $\mu_1$, says how far the hole sits from the centre, with $\mu_1 = 0$ meaning the crack. The second, $h$, says how wide the ring is. Both can be as large as we like, so the family is a whole half-plane, and the theorem must hold at every point of it and at every pitch $k$.

A single estimate cannot work everywhere. A paper-thin ribbon behaves very differently from a thick, nearly round disc, and a crack behaves differently from both. The proof therefore tiles the half-plane by five stages. Early stages deal with thin rings and with rings far out to the right, where the two ellipses are almost circles. Later stages push the boundaries of the solved region inward until only a small compact core is left, and the last stage closes that core.

\begin{figure}[H]
\centering
\includegraphics[width=0.9\linewidth]{figures/fig_intro_map.pdf}
\caption{The map of the compact window of shapes, with the hole at most 1.3 from the centre and the ring at most 5.3 wide. Horizontal axis: how far the hole sits from the centre. Vertical axis: how wide the ring is. The colours mark the kinds of region that the later stages close, and the stages overlap. Outside this window the thin rings and the outer bands of the first two stages close the rest of the half-plane.}
\label{fig:intro-map}
\end{figure}

<!-- audio-description
A coloured map of a plane. Different coloured rectangles cover it, and a small region near the origin is covered by many thin overlapping strips.
-->

Figure 2 is the picture to keep in mind. Every seam between two coloured regions is an overlap, so a shape sitting on a seam is certainly covered by at least one of the two neighbouring arguments. The left edge of the map is the crack, and it is treated on exactly the same footing as every other edge.

# How a computer proves it {#sec.how}

For each small box of shapes and pitches, a short C program checks that the free-edge count really is above the area formula. The program does not use floating-point numbers in the usual way. Every quantity is stored as an interval whose ends are rounded outward, so the true value is always trapped inside. If the program reports that a box is closed, the inequality holds for every shape and every pitch in that box, and not only for the sample points that were tried.

Two further ingredients keep the number of boxes manageable. First, the problem separates into an angular part and a radial part, both governed by the Mathieu equation, so that the count of tones is the count of one-dimensional zeros that can be tracked exactly. Second, the tail of high pitches is handled by explicit error bounds, so that only a finite range of pitches needs to be checked box by box. The final stage alone uses $534{,}373$ adaptive cells and about $2.26$ billion small slabs across $46{,}885$ leaves, and the smallest archived per-cell margin by which any leaf closes is about $2.42 \times 10^{-8}$.

The same programs are written without any maths library at all; Stage 1, Stage 4, the Stage 5 24-box parity harness and the 12-box Stage 5 spot-check are compiled and run at multiple optimization levels and under UndefinedBehaviorSanitizer to confirm that their outputs agree bit for bit, while the long Stages 2 and 3 production runs were executed at `-O0` and verified from the shipped transcripts and block tables. An independent exact computation of $62{,}170$ eigenvalues on a grid of shapes found no violation of the inequality, which is reassuring evidence but is not used in the proof.

# What is proved {#sec.proved}

The result is that the free-edge count never falls below the area formula for any confocal elliptic annulus and any pitch, with the crack included. The paper also records exactly what is not claimed: the strict inequality is observed numerically but is not proved, and the analogous statement for other doubly connected families is not addressed. A standalone Lean 4 package checks the geometric identities, the separated counting argument, the continuity at the crack and the arithmetic of the cover, but it takes the calculus facts and the per-box certificate bounds as hypotheses, so its master theorem is conditional on them. The interval certificates themselves are verified by running the shipped programs and logs.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Nikolai Filonov, Michael Levitin, Iosif Polterovich and David Sher, whose proofs for Euclidean balls [FLPS23] and circular annuli [FLPS26a] led us to the counting method on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) was used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read-paper .unnumbered}

The full proofs, bibliography, zero-`libm` C99 interval certificates and the standalone Lean 4 formalization are in the accompanying research paper, *Neumann Pólya's Conjecture for All Two-Dimensional Confocal Elliptic Annuli* [Per26e]. It builds on our Dirichlet companions [Per26c, Per26d].

# References {#sec.refs .unnumbered}

[FLPS23] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for Euclidean balls", Invent. Math. 234 (2023), 129-169; arXiv:2203.07696. https://doi.org/10.1007/s00222-023-01198-1

[FLPS26a] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for Dirichlet eigenvalues of annuli", J. London Math. Soc. 113 (2026), e70425; arXiv:2505.21737. https://doi.org/10.1112/jlms.70425

[Kel66] R. Kellner, "On a theorem of Pólya", Amer. Math. Monthly 73 (1966), 856-858.

[Per26c] M. Perreault, "Dirichlet Pólya's Conjecture for Continuous Families of Confocal Elliptic Annuli", Version 2.0, Zenodo preprint (2026). https://doi.org/10.5281/zenodo.25392296

[Per26d] M. Perreault, "Dirichlet Pólya's Conjecture for All Two-Dimensional Confocal Elliptic Annuli", Version 1.0.1, Zenodo preprint (2026). https://doi.org/10.5281/zenodo.25455896

[Per26e] M. Perreault, "Neumann Pólya's Conjecture for All Two-Dimensional Confocal Elliptic Annuli", Version 1.0 (2026). https://github.com/mik-tf/polya-neumann-all-2d-confocal-elliptic-annuli

[Pol54] G. Pólya, "Mathematics and Plausible Reasoning", Princeton University Press, Princeton, 1954.

[Pol61] G. Pólya, "On the eigenvalues of vibrating membranes", Proc. London Math. Soc. (3) 11 (1961), 419-433. https://doi.org/10.1112/plms/s3-11.1.419

[Sze54] G. Szegő, "Inequalities for certain eigenvalues of a membrane of given area", J. Rational Mech. Anal. 3 (1954), 343-356.

[Wei56] H. F. Weinberger, "An isoperimetric inequality for the N-dimensional free membrane problem", J. Rational Mech. Anal. 5 (1956), 633-636.

[Wey12] H. Weyl, "Das asymptotische Verteilungsgesetz der Eigenwerte linearer partieller Differentialgleichungen", Math. Ann. 71 (1912), 441-479.
