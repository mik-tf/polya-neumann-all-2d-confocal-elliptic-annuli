---
title: "Neumann Pólya's Conjecture for All Two-Dimensional Confocal Elliptic Annuli"
description: "All-frequency proof of Neumann Pólya's conjecture for every two-dimensional confocal elliptic annulus, including the focal-slit ellipse with an insulated crack. The proof uses zero-libm outward-rounded C99 interval certificates; a standalone Lean 4 package checks the glue and finite arithmetic, and its master theorem is conditional on typed hypotheses."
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
header_title: "Neumann Pólya for all confocal elliptic annuli"
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Let $\Omega(\mu_1, \mu_1 + h)$ be the region between two confocal ellipses with foci $(\pm 1, 0)$, where $\mu_1 \ge 0$ is the inner elliptic radius and $h > 0$ the radial width. For $\mu_1 = 0$ the inner ellipse degenerates to the focal segment $[-1,1] \times \{0\}$, and $\Omega(0, h)$ is the full ellipse with an insulated crack along that segment. We develop an all-frequency five-stage certificate architecture for Neumann Pólya's inequality
$$N_N(\Omega; k) \;\ge\; \frac{|\Omega|}{4\pi}\, k^2,$$
where $N_N(\Omega; k)$ counts the Neumann eigenvalues of $-\Delta$ not exceeding $k^2$, the zero mode included. Stage 1 closes thin rings by exact Prüfer-angle counting, and Stages 2 to 4 close the outer and staircase regions via outward-rounded, zero-`libm` C99 interval certificates whose complete raw transcripts are archived and audited (in v1.1, Stage 4 is updated with the exact $2\sqrt{2}$ radial slope denominator in `bulk_unimodal_tau_hi` and re-certified byte-identically across `-O0`, `-O2`, and `-O1 -fsanitize=undefined`). Stage 5 closes the remaining compact core via $13$ overlapping strips; in v1.1 we supply the missing uniform spectral derivations (exact unimodal radial phase loss with both linear and quadratic terms bounded, angular Airy-Prüfer band bounds, and all-higher-frequency Vaaler monotonicity), fix strict reach-vs-target, `acos` rounding, the $2\sqrt{2}$ radial slope denominator, $\pi/4$-straddling cosine bounds, the $(2q, B_1)$ transition gap, and the Double-Bonnet turning-point sawtooth bound in `code/stage5_final_closure_cert.c` and `code/stage5_core.h`, bundle a strictly deterministic integer-budget quadtree sweep driver (`code/stage5_quadtree_driver.py`), replay manifest (`results/stage5_replay_manifest.json`), and exact IEEE-754 partition verifier (`code/stage5_partition_verify.py`), and archive complete machine-verified leaf datasets for ALL $13$ strips ($46{,}885$ leaves, $534{,}373$ adaptive cells, $2{,}259{,}606{,}544$ slabs, `PARTITION_VERIFY_PASS` on every strip, and zero tail-threshold violations or legacy leaves across all $46{,}885$ leaves in `results/stage5_tail_threshold_audit.txt`) alongside twelve `-O0 == -O2 == UBSan` spot-checked boxes (`9` archived leaves and `3` refined child sub-boxes of archived leaves). A standalone Lean 4 package of 63 theorems (no Mathlib) formalizes the geometric identities, separated Neumann count, focal-slit continuity, and exact rational seam cover, with its master theorem conditional on typed hypotheses.

**Keywords.** Pólya's conjecture; Neumann Laplacian; free membrane; Weyl law; confocal elliptic annuli; focal slit; Mathieu functions; Prüfer angle; interval arithmetic; Lean 4.

*Version 1.1, 2026-12-28 (revises Version 1.0.1 of 2026-12-21: fixes Lemma 2.1 periodic index $\lceil m/2\rceil^2$, slit face length wording, and Lemma 2.5 positive-$\mu_1$ scope; supplies explicit uniform spectral derivations for bulk radial phase loss with exact Neumann initial angle and quadratic term, angular Airy-Prüfer bands, all-higher-frequency Vaaler monotonicity, and Stage 2 outer-scaled transfer; fixes the $2\sqrt{2}$ denominator in `bulk_unimodal_tau_hi` in `stage4_compact_core_cert.c` and re-certifies Stage 4 across `-O0`, `-O2`, and UBSan; fixes strict $k_r > k_t$, outward-rounded `acos` argument, $2\sqrt{2}$ denominator in `bulk_unimodal_tau_hi`, $\pi/4$-straddling cosine bounds, the $(2q, B_1)$ transition gap via `dF_2q_B1_ok_hi`, and the Double-Bonnet turning-point sawtooth bound via `vcut_min`, `F_prime_v_hi`, `psi_prime_v_lo`, and `psi_prime_top_lo` in `stage5_final_closure_cert.c` and `stage5_core.h`; ships a zero-timeout integer-budget deterministic quadtree driver, replay manifest, exact partition verifier, full 46,885-leaf tail-threshold audit with zero legacy leaves, and complete directly certified leaf archives for all 13 Stage 5 strips). DOI: [10.5281/zenodo.25503160](https://doi.org/10.5281/zenodo.25503160). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction and Main Results {#sec.intro}

A free membrane (a drum whose edge is not clamped) vibrates at the Neumann eigenfrequencies of a bounded planar domain $\Omega$. Let $0 = \lambda_0 < \lambda_1 \le \lambda_2 \le \cdots$ be the Neumann eigenvalues of $-\Delta$ on $\Omega$, repeated with multiplicity, and let
$$N_N(\Omega; k) := \#\{ j \ge 0 : \lambda_j \le k^2 \}.$$
Weyl's law [Wey12] gives $N_N(\Omega; k) = \frac{|\Omega|}{4\pi} k^2 + \frac{|\partial\Omega|}{4\pi} k + o(k)$ for a nice domain, where the second term is the perimeter correction with the Neumann sign. Pólya [Pol54, Pol61] conjectured that the leading term is a lower bound for the Neumann counting function of every bounded Euclidean domain,
$$N_N(\Omega; k) \;\ge\; \frac{|\Omega|}{4\pi}\, k^2 \qquad (k \ge 0). \tag{1.1}$$
Pólya proved the Dirichlet inequality for tiling domains and the Neumann inequality for domains that tile the plane periodically [Pol61]; Kellner removed the periodicity condition in the Neumann case [Kel66]. Laptev [Lap97] extended it to Cartesian products of such domains. For Euclidean balls it is the theorem of Filonov, Levitin, Polterovich and Sher [FLPS23]. The Szegő-Weinberger inequality [Sze54, Wei56] gives the lowest nonzero eigenvalue the sharp bound $\lambda_1 |\Omega| \le \pi (j'_{1,1})^2$, which settles (1.1) on $[0, \sqrt{\lambda_1}]$ for every domain.

Doubly connected domains are not covered by those results. Our Dirichlet companions [Per26c, Per26d] treat the confocal elliptic annuli in the Dirichlet case. The Neumann case differs in a structural way: Neumann eigenvalues are not monotone under domain inclusion, so the Dirichlet comparison arguments are unavailable, and the focal slit $\mu_1 = 0$ carries a crack on which every mode must satisfy a Neumann condition on both faces.

**Setting.** Confocal elliptic coordinates are $x = \cosh\mu \cos\nu$, $y = \sinh\mu \sin\nu$ with $\mu \ge 0$ and $\nu \in \mathbb{R}/2\pi\mathbb{Z}$. The level sets of $\mu$ are ellipses with foci $(\pm 1, 0)$ and the metric is $(\sinh^2\mu + \sin^2\nu)(d\mu^2 + d\nu^2)$. We write $\Omega(\mu_1, \mu_2)$ for the region $\mu_1 < \mu < \mu_2$, $\mu_2 = \mu_1 + h$. At $\mu_1 = 0$ this is the open ellipse $\{\mu < \mu_2\}$ with the segment $[-1, 1] \times \{0\}$ removed, a doubly connected domain whose boundary consists of the outer ellipse and the two faces of the slit. Its Neumann problem is the problem with natural (free) conditions on all of that boundary, the two faces of the slit included.

```{=latex}
\begin{figure}[H]
\centering
\includegraphics[width=0.98\linewidth]{figures/fig_geometry.pdf}
\caption{Three confocal elliptic annuli with foci at $(\pm 1, 0)$. Panel (a) shows $\Omega(0.5, 1.2)$, panel (b) the focal-slit ellipse $\Omega(0, 1.2)$, whose inner boundary is the segment between the foci, and panel (c) a thin ring of width $h = 0.15$.}
\label{fig:geometry}
\end{figure}
```

<!-- audio-description
Three panels. Each shows a filled elliptic ring around two focal points. The middle ring has a straight slit between the foci in place of a hole, and the right ring is thin.
-->

Figure 1 shows the shapes covered by the theorem, from a thick ring to the slit and to a thin ring. The statement follows.

```{=latex}
\begin{theorem}[Neumann Pólya for all confocal elliptic annuli]\label{thm:main}
```

*For every $\mu_1 \in [0, \infty)$, every $h \in (0, \infty)$ and every $k \ge 0$, the confocal elliptic annulus $\Omega = \Omega(\mu_1, \mu_1 + h)$, including the focal-slit ellipse $\Omega(0, h)$ at $\mu_1 = 0$, satisfies*
$$N_N(\Omega; k) \;\ge\; \frac{|\Omega|}{4\pi}\, k^2, \qquad |\Omega| = \frac{\pi}{2}\bigl(\sinh 2\mu_2 - \sinh 2\mu_1\bigr).$$

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-1
label: PROVED
certificate: results/stage1_thin_ring_cert_O0.txt, results/stage2_hthin_and_outer_cert_O0.txt, results/stage3_compact_core_cert_O0.txt, results/stage4_compact_core_cert_O0.txt, results/stage5_strip_summary.txt, results/stage5_spotcheck_O0_eq_O2.txt
-->

The inequality is strict at every sampled $k > 0$ for each of the $56$ shapes of the numerical exploration of Section 2.4. The theorem as proved here is the non-strict inequality (1.1). Write $\mathcal W(k) = |\Omega| k^2/(4\pi)$ for the Weyl term and $\mathcal L$ for the perimeter of $\Omega$. The minimum of the perimeter-normalized margin $(N_N - \mathcal W)/(\mathcal L k/4\pi)$ over $56$ sampled shapes is $+0.164$, so the inequality leaves a sizeable fraction of the perimeter term in reserve.

**Remark 1.1 (the slit).** At $\mu_1 = 0$ each of the two faces of the crack $[-1, 1] \times \{0\}$ has Euclidean length $2$, so the two faces together contribute total length $I(0) = \int_0^{2\pi} |\sin\nu|\, d\nu = 4$ to the perimeter, giving $\mathcal L(0, h) = 4 + I(h) = \lim_{\mu_1 \to 0^+} \mathcal L(\mu_1, \mu_1 + h)$, where $I(\mu) = \int_0^{2\pi} \sqrt{\sinh^2\mu + \sin^2\nu}\, d\nu$. The area and the perimeter are continuous at $\mu_1 = 0$, which is why the Weyl bookkeeping is uniform across the slit. Section 2 shows that the slit problem separates in the same Mathieu form as every other annulus, with Neumann conditions $M'(0) = M'(h) = 0$ in all four Mathieu classes. The slit is therefore a member of the family, not a limit that needs a separate argument.

## Five-Stage Partition of the Parameter Space {#sec.overview}

The proof tiles the half-plane $(\mu_1, h) \in [0, \infty) \times (0, \infty)$ by five stages. Each later stage closes part of what the earlier stages leave open. Table 1 records the stages, the region each one closes, and the area $K_{\mathrm{rem}}$ of the compact set left open after it.

| Stage | Region closed | Method | Cells | Slabs | $K_{\mathrm{rem}}$ after |
|-----|------------------------|--------------------|----------|-------------|----------|
| 1 | thin rings, $h \le 0.023999999$ for all $\mu_1$ (and $h \le 0.054499999$ on $\mu_1 \le 0.10$) | exact radial count, Prüfer angle, 116 $\mu_1$-boxes | 116 | n/a | n/a |
| 2 | thin band $h \le 0.150499999$, and outer bands $\mu_1 \ge M_{\mathrm{out}}(h)$ up to $h = 5.55$ | quarter-circle left-sum, Vaaler tail, outer monotonicity | 5161 + 142 | 914,962 + 479,427 | 9.738425 |
| 3 | right wall $\mu_1 \ge 1.20$, top wall $h \ge 5.05$, upper staircase, lower lift | compact-core engine with Riccati turning points | 3205 | 7,481,482 | 4.054925 |
| 4 | right wall $\mu_1 \ge 0.75$, top wall $h \ge 4.07$, deeper staircase and lift | Airy first-zero turning point, Vaaler-15 tail | 3242 | 7,336,824 | 2.215200 |
| 5 | the nine strips of Table 15 left in the compact core $[0, 0.75] \times [0.150, 4.070]$ | Airy-Prüfer angular band, adaptive quadtree | 534,373 | 2,259,606,544 | 0 |

: Five-stage partition of the parameter half-plane. Cells and slabs are taken from the certificate logs. The values of $K_{\mathrm{rem}}$ are the exact areas recorded in `lean/PolyaNeumannConfocal2D/Manifest.lean` (kernel-checked arithmetic: $9.738425 - 4.054925 = 5.683500$, and $2.215200$ for the open core after Stage 4). In Stage 2 the two numbers are the thin-band cells and the outer-band cells. A slab is one step of the march in outer frequency $k_o$ on which the certificate advances its interval state.

Stage 1 and Stage 2 settle the thin strip and the outer region. Stages 3 and 4 push the walls inward and build staircases. Stage 5 closes the last compact core with $13$ overlapping strips whose total area $2.215875$ strictly exceeds the $2.215200$ left by Stage 4. Figure \ref{fig:atlas} shows the resulting atlas of the half-plane.

```{=latex}
\begin{figure}[H]
\centering
\includegraphics[width=0.96\linewidth]{figures/fig_atlas.pdf}
\caption{Atlas of the $(\mu_1, h)$ half-plane. Panel (a) shows the whole region, panel (b) magnifies the compact core with its numbered Stage 5 strips. Adjacent closed regions overlap or share their seam, so the closed certified sets cover the half-plane.}
\label{fig:atlas}
\end{figure}
```

<!-- audio-description
Two panels. The left panel shows the half-plane of inner elliptic radius against width, tiled by colored regions for the five stages. The right panel enlarges a small compact core near the origin, covered by thirteen numbered overlapping strips.
-->

**Scope and Verification Architecture.** The result rests on three layers, each with a different kind of trust.

1. **Analytic layer (Section 2 and the stage sections that state the bounds).** Separation of variables, the exact one-dimensional Neumann counting lemma, the monotonicity facts and the analytic lower bounds that every certificate relies on.
2. **Certificate layer.** Five self-contained C99 programs evaluate those bounds in outward-rounded double precision with no `libm`, no fused multiply-add; where they are run at multiple optimization levels and under UndefinedBehaviorSanitizer (Stage 1, Stage 4, the Stage 5 24-box parity harness, and the Stage 5 12-box spot-check), the outputs are byte-identical, while the long Stages 2 and 3 production runs were made at `-O0` and audited from the shipped logs and compiled block tables. Their logs are shipped with a SHA-256 digest list, `results/SHA256SUMS.txt`, that the reader can check.
3. **Lean layer (Section 9.2).** A standalone Lean 4 package formalizes the geometric identities, the separated count, the slit continuity and the seam cover.

The analytic layer fixes what the certificates must verify. The certificates do the finite computations that cannot be done by hand. The Lean package checks the glue that turns local statements into the global theorem, conditional on the calculus facts and on the per-box certificate bounds, which it takes as typed hypotheses.

# Separation of Variables and Neumann Counting {#sec.sep}

The Dirichlet integral is conformally invariant, so the Neumann form domain of $\Omega(\mu_1, \mu_2)$ is $H^1\bigl((\mu_1, \mu_2) \times \mathbb{R}/2\pi\mathbb{Z}\bigr)$ with the weighted $L^2$ norm $\int (\sinh^2\mu + \sin^2\nu)\, |u|^2$. Using $\sinh^2\mu + \sin^2\nu = \tfrac12(\cosh 2\mu - \cos 2\nu)$ and the parameter $q = k^2/4$, the eigenvalue problem $-\Delta u = k^2 u$ separates as $u = M(\mu)\Phi(\nu)$ with
$$\begin{aligned}
-\Phi'' + 2q \cos 2\nu\, \Phi &= \alpha_m(q)\, \Phi, \\
-M'' + \bigl(\alpha - 2q\cosh 2\mu\bigr) M &= \sigma\, M, \qquad M'(\mu_1) = M'(\mu_2) = 0.
\end{aligned} \tag{2.1}$$
The angular operator is the periodic Mathieu operator [DLMF28, McL47] with eigenvalues $\alpha_0(q) < \alpha_1(q) \le \alpha_2(q) \le \cdots$. For each angular eigenvalue $\alpha_m$ the radial Neumann problem has eigenvalues $\sigma_{m,0}(q) < \sigma_{m,1}(q) < \cdots$. The classes $ce_{2r}$, $ce_{2r+1}$, $se_{2r+1}$, $se_{2r+2}$ are all handled by the same radial problem. For fixed $q$ the periodic Mathieu functions form a complete orthogonal system in $L^2(\mathbb{R}/2\pi\mathbb{Z})$ [DLMF28, §28.11; McL47], so expanding an eigenfunction in this system shows that every Neumann eigenfunction is a finite sum of separated products $M\Phi$ with the same $q$.

**Lemma 2.1 (Hellmann-Feynman monotonicity).** *Each $\sigma_{m,n}(q)$ is strictly decreasing in $q$, with*
$$\frac{d\sigma_{m,n}}{dq} = -2 \iint (\cosh 2\mu - \cos 2\nu)\, M^2 \Phi^2 \, d\mu\, d\nu \;<\; 0,$$
*and $\sigma_{0,0}(0) = 0$, $\sigma_{m,n}(0) = \lceil m/2 \rceil^2 + (n\pi/h)^2 > 0$ otherwise (since the ordered periodic eigenvalues of $-\partial_\nu^2$ on $\mathbb{R}/2\pi\mathbb{Z}$ are $0, 1, 1, 4, 4, \dots$, i.e. $\lceil m/2 \rceil^2$ for $m \ge 0$). Consequently the Neumann eigenvalue $\lambda_{m,n}$ of $-\Delta$ satisfies $\lambda_{m,n} \le k^2$ if and only if $\sigma_{m,n}(k^2/4) \le 0$.*

*Proof.* Normalize $\Phi$ in $L^2(\mathbb{R}/2\pi\mathbb{Z})$ and $M$ in $L^2(\mu_1, \mu_2)$, each separately. Differentiating (2.1) in $q$ gives $\alpha_m'(q) = 2\int \cos 2\nu\, \Phi^2$ and $\sigma_{m,n}'(q) = \alpha_m'(q) - 2\int \cosh 2\mu\, M^2 = -2\iint (\cosh 2\mu - \cos 2\nu)\, M^2 \Phi^2 < 0$, because $\cosh 2\mu - \cos 2\nu \ge \cosh 2\mu - 1 \ge 0$ with equality only at $\mu = 0$, $\nu = 0$, a null set. At $q = 0$ the problem decouples into $-\Phi'' = \lceil m/2 \rceil^2 \Phi$ (eigenfunctions $1$, $\cos r\nu$, $\sin r\nu$ for $r = 1, 2, \dots$) and the cosine modes $\cos(n\pi(\mu - \mu_1)/h)$. The equivalence follows because $\lambda = 4q$ is the unique $q$-value at which the eigenvalue crosses zero. $\square$

**Lemma 2.2 (exact radial count by the Prüfer angle [Pru26]).** *Fix $q \ge 0$ and an angular eigenvalue $a = \alpha_m(q)$. Let $M$ solve $-M'' + (a - 2q\cosh 2\mu) M = 0$ with $M(\mu_1) = 1$, $M'(\mu_1) = 0$, and let $z$ be its number of interior zeros in $(\mu_1, \mu_2)$. Let $N_{\mathrm{rad}}$ be the number of radial Neumann eigenvalues $\sigma_{m,n}(q) \le 0$. If $a > 2q\cosh 2\mu_2$ then $N_{\mathrm{rad}} = 0$, except $N_{\mathrm{rad}} = 1$ at $q = a = 0$. Otherwise*
$$N_{\mathrm{rad}} = \begin{cases} z + 1 & \text{if } M(\mu_2) = 0 \text{ or } M(\mu_2) M'(\mu_2) \le 0,\\ z & \text{if } M(\mu_2) M'(\mu_2) > 0.\end{cases}$$

*Proof.* Write $M = \rho\cos\theta$, $M' = -\rho\sin\theta$ with $\theta(\mu_1) = 0$. Then
$$\theta' = (2q\cosh 2\mu - a)\cos^2\theta + \sin^2\theta,$$
so $\theta' = 1$ whenever $\theta \in \tfrac{\pi}{2} + \pi\mathbb{Z}$. The angle can therefore cross each half-integer multiple of $\pi$ only upward. The $n$-th radial eigenvalue satisfies $\sigma_n \le 0$ if and only if $\theta(\mu_2) \ge n\pi$, by Sturm oscillation applied to the shifted problem. Counting the values of $n \ge 0$ with $n\pi \le \theta(\mu_2)$ and sorting by where $\theta(\mu_2)$ falls relative to $\tfrac{\pi}{2} + \pi\mathbb{Z}$ gives the three cases. $\square$

Lemma 2.2 is the exact finite-dimensional engine of Stage 1. The later stages replace it by certified lower bounds on $N_{\mathrm{rad}}$, which is all that (1.1) needs, because $N_N(\Omega; k) = \sum_m N_{\mathrm{rad}}(\alpha_m(q), q)$.

## Focal slit continuity {#sec.slit}

At $\mu_1 = 0$ the domain $\Omega(0, h)$ is the ellipse $\{\mu < h\}$ with the crack $[-1, 1] \times \{0\}$ removed, and the coordinate $\mu = 0$ parametrizes the two faces of the crack by $\nu \in (0, \pi)$ and $\nu \in (\pi, 2\pi)$. The form domain is again $H^1((0, h) \times \mathbb{R}/2\pi\mathbb{Z})$ with the same weight, because the crack imposes no continuity across itself. The weak form of the Neumann problem therefore has natural conditions $\partial_\mu u = 0$ on $\mu = 0$ and $\mu = h$ in all four Mathieu classes, which gives $M'(0) = M'(h) = 0$.

**Proposition 2.3 (slit comparison).** *The slit annulus has $N_N(\Omega(0, h); k) \ge N_N(E(h); k)$, where $E(h) = \{\mu < h\}$ is the filled ellipse, for every $k \ge 0$. Moreover $|\Omega(0, h)| = |E(h)|$ and $\mathcal L(0, h) = 4 + I(h)$.*

*Proof.* The filled ellipse is the same separated problem with the extra condition $M(0) = 0$ in the two $se$ classes, so its form domain is a closed subspace of the slit form domain. The min-max principle gives $\lambda_j(\Omega(0, h)) \le \lambda_j(E(h))$ for every $j$. The area of a segment is zero, and each of the two crack faces has length $2$, giving total crack perimeter $I(0) = 4$. $\square$

Proposition 2.3 shows that the slit is not an extra case for the counting argument: any lower bound for the filled ellipse transfers to the slit, and the slit adds the two crack faces to the perimeter.

## Universal first-eigenvalue closure {#sec.weinberger}

By Weinberger [Wei56], every bounded planar domain with discrete Neumann spectrum satisfies $\lambda_1 |\Omega| \le \pi (j'_{1,1})^2$ with $j'_{1,1} = 1.84118378\ldots$, with no connectivity assumption. The proof uses only test functions in $H^1(\Omega)$ and the area, so it applies to the slit domain $\Omega(0, h)$, whose Neumann form domain is the one fixed at the start of Section 2 and whose spectrum is discrete there. For $0 \le k < k_1 = \sqrt{\lambda_1}$ we have $N_N = 1$ and
$$\mathcal W(k) := \frac{|\Omega|}{4\pi}k^2 < \frac{|\Omega|\lambda_1}{4\pi} \le \frac{(j'_{1,1})^2}{4} \approx 0.8474894 < 1 .$$
Hence (1.1) holds on $[0, k_1]$ for every confocal annulus, slit included, with a universal surplus $1 - (j'_{1,1})^2/4 = 0.1525106$. Every certificate below therefore starts at $k_1$.

## Reductions that hold without domain monotonicity {#sec.reductions}

Neumann eigenvalues are not monotone under inclusion, so two exact reductions replace it.

**Lemma 2.4 (outer-radius monotonicity).** *For all $\mu_1 \ge 0$, all $k \ge 0$ and $\mu_2 \le \mu_2'$ we have $N_N(\Omega(\mu_1, \mu_2); k) \le N_N(\Omega(\mu_1, \mu_2'); k)$.*

*Proof.* On every angular branch with $a \le 2q\cosh 2\mu_2$, the Prüfer angle of Lemma 2.2 satisfies $\partial_{\mu_2}\theta(\mu_2) = (2q\cosh 2\mu_2 - a)\cos^2\theta + \sin^2\theta \ge 0$. By Lemma 2.2 the count $N_{\mathrm{rad}}$ is therefore nondecreasing in $\mu_2$ on each branch, and branches with $a > 2q\cosh 2\mu_2$ contribute zero until they open. $\square$

**Lemma 2.5 (radial affine quasi-isometry).** *Let $(\mu_1^*, h^*)$ be a reference shape, and let $(\mu_1, h)$ satisfy either $\mu_1 = \mu_1^* = 0$ or $\mu_1 > 0$ (so that the weight ratio $\frac{\sinh^2\mu + \sin^2\nu}{\sinh^2\mu^* + \sin^2\nu}$ has a strictly positive infimum; note that transferring from $\mu_1^* > 0$ to the slit $\mu_1 = 0$ yields infimum $0$ at $(\mu, \nu) = (0, 0)$ and is not used). The affine map $\mu = \mu_1 + (h/h^*)(\mu^* - \mu_1^*)$ is a bijection of $H^1$ forms. By min-max, every Neumann eigenvalue satisfies*
$$\lambda_j(\mu_1, \mu_1 + h) \le \Lambda_{\mathrm{box}}\, \lambda_j(\mu_1^*, \mu_1^* + h^*), \qquad \Lambda_{\mathrm{box}} = \frac{\max(h^*/h,\, h/h^*)}{(h/h^*)\,\inf \dfrac{\sinh^2\mu + \sin^2\nu}{\sinh^2\mu^* + \sin^2\nu}},$$
*hence $N_N(\Omega(\mu_1, \mu_1 + h); k) \ge N_N(\Omega(\mu_1^*, \mu_1^* + h^*); k/\sqrt{\Lambda_{\mathrm{box}}})$. In the slit-containing boxes $\mu_1 \in [0, \mu_b]$, the C99 certificates never apply Lemma 2.5 across $\mu_1^* > 0 \to \mu_1 = 0$; they evaluate the separated radial and angular lower bounds directly uniformly over $\mu_1 \in [0, \mu_b]$.*

*Proof.* The map is bi-Lipschitz on $[\mu_1, \mu_1 + h]$ and preserves the periodic factor, so it preserves $H^1$ and the Neumann condition. The Rayleigh quotient changes by at most the factor $\Lambda_{\mathrm{box}}$, and min-max applies to each eigenvalue. $\square$

Lemma 2.5 reduces a finite window of frequencies on a whole parameter box to one certified count at the center of the box, against a slightly dilated Weyl curve. Lemma 2.4 transfers a bound at a smaller outer radius to a larger one, which is how the outer bands of Stage 2 and the right walls of Stages 3 and 4 are closed.

## An exact numerical probe {#sec.probe}

Before building the proof, we computed every exact Neumann eigenvalue up to $k = 80$ on a grid of $56$ shapes, $\mu_1 \in \{0, 0.05, 0.2, 0.5, 1, 2, 4\}$ and $h \in \{0.01, 0.05, 0.1, 0.25, 0.5, 1, 2, 4\}$, by the radial count of Lemma 2.2 with high-precision Mathieu characteristic values. Both $N_N(k) - \mathcal W(k)$ and the normalized margin $(N_N - \mathcal W)/(\mathcal L k/4\pi)$ decrease on each plateau of $N_N$, so the infimum over a plateau is the left limit $k \to k_j^-$ at an eigenfrequency. Phase A tests all $62{,}170$ exact eigenfrequencies up to $k_{\mathrm{cap}} = \min(80, \sqrt{8 \cdot 1500/S})$ with $S = \sinh 2\mu_2 - \sinh 2\mu_1$. Phase B tests $7{,}923$ exact two-dimensional counts on $k \in [k_{\mathrm{cap}}, 80]$. The arithmetic is 80-bit `long double` on $8$ threads, and the run takes $676.60$ s. There are $0$ violations. Table 2 lists the smallest normalized margin for each shape.

| $\mu_1$ \\ $h$ | 0.01 | 0.05 | 0.10 | 0.25 | 0.50 | 1.00 | 2.00 | 4.00 |
|---|---|---|---|---|---|---|---|---|
| 0.00 | 1.364570 | 0.748588 | 0.735297 | 0.711856 | 0.600655 | 0.332915 | 0.250769 | 0.164052 |
| 0.05 | 1.357553 | 0.750592 | 0.738195 | 0.685391 | 0.563958 | 0.352231 | 0.249991 | 0.164192 |
| 0.20 | 1.305853 | 0.758894 | 0.736181 | 0.651015 | 0.515955 | 0.395369 | 0.246506 | 0.164422 |
| 0.50 | 1.183607 | 0.712110 | 0.698668 | 0.616247 | 0.537569 | 0.437331 | 0.239136 | 0.164521 |
| 1.00 | 1.064650 | 0.571677 | 0.557893 | 0.492553 | 0.431060 | 0.393611 | 0.231400 | 0.164462 |
| 2.00 | 0.511438 | 0.439409 | 0.422945 | 0.420634 | 0.427487 | 0.365151 | 0.226850 | 0.164389 |
| 4.00 | 0.426872 | 0.418200 | 0.423161 | 0.399980 | 0.422906 | 0.364594 | 0.226113 | 0.164375 |

: Minimum perimeter-normalized margin $(N_N - \mathcal W)/(\mathcal L k/4\pi)$ over $k \in [0, 80]$ for the $56$ probed shapes. Rows are $\mu_1$ (the first row is the focal slit), columns are $h$. All entries are positive.

The global minimum of the normalized margin is $+0.164051757$, attained at $(\mu_1, h) = (0, 4)$, $k = 0.067371^-$, where $N_N = 1$ and $\mathcal W = 0.845624$. The global minimum of the raw difference is $+0.153985606$ at $(\mu_1, h) = (4, 4)$, $k = 0.001234^-$. This agrees with the universal surplus $0.1525106$ of Section 2.2 up to the slight area deficit of the inner core. The same run on the $8$ filled ellipses $E(h)$ also gives $0$ violations, with minimum margin $+0.166284$ at $h = 4$. Figure \ref{fig:slack} summarizes the probe together with the shrinking residual area across the stages.

```{=latex}
\begin{figure}[H]
\centering
\includegraphics[width=0.98\linewidth]{figures/fig_slack.pdf}
\caption{(a) Residual area $K_{\mathrm{rem}}$ after Stages 2 to 5. (b) Minimum normalized margin from the exact probe against $h$, one curve per $\mu_1$; every curve stays above $0.16$. (c) Base-10 logarithm of the number of certified slabs in each Stage 5 strip.}
\label{fig:slack}
\end{figure}
```

<!-- audio-description
Three panels. Panel a shows four bars for the open area after each stage, falling to zero. Panel b shows seven curves of the minimum normalized margin against width on a log axis, all clearly above zero. Panel c shows bars for the number of slabs certified in each of thirteen strips.
-->

The probe is numerical evidence and is not part of the proof. It shows that the inequality has room everywhere on the sampled grid, and it identifies the two places where the room is smallest: the first eigenfrequency, which Section 2.2 closes analytically, and the onset of the first transverse radial mode on thin rings. The certificates of the five stages are what turn this evidence into a theorem.

# Stage 1: Thin Rings, Including the Slit {#sec.stage1}

```{=latex}
\begin{theorem}[Stage 1]
```

*For every $\mu_1 \in [0, \infty)$, every $0 < h \le 0.023999999$ and every $k \ge 0$, $\Omega(\mu_1, \mu_1 + h)$ satisfies (1.1). The regional thresholds are $h_{\mathrm{thin}} \ge 0.087999999$ on $\mu_1 \in [0, 0.005]$, $h_{\mathrm{thin}} \ge 0.054499999$ on $\mu_1 \in [0, 0.10]$, $h_{\mathrm{thin}} \ge 0.023999999$ on $\mu_1 \in [0.10, 4.00]$ and $h_{\mathrm{thin}} \ge 0.024499999$ on $[4.00, \infty)$.*

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-2
label: PROVED
certificate: results/stage1_thin_ring_cert_O0.txt
-->

*Proof of Theorem 2.* The proof rests on four elementary lemmas, all evaluated by `code/stage1_thin_ring_cert.c`.

1. **Angular Mathieu lower bound.** Let $M(b, q) = \#\{j \ge 0 : \alpha_j(q) \le b\}$ and $F(b, q) = \frac1\pi \int_0^{2\pi} \sqrt{(b - 2q\cos 2\eta)_+}\, d\eta$. For $q \le Q_1 = 1.62$ elementary Jensen and operator-comparison bounds give $F - M \le 1 + 2\sqrt{2Q_1}$. For $q \ge Q_1$, extending the Dirichlet problem on $[z, \pi/2]$ by zero embeds it into all four quarter-period Mathieu form domains, and the modified Prüfer equation $\theta_D' = \sqrt{u}\,(1 + w\sin 2\theta_D)$ with $w = u'/(4u^{3/2}) \in [0, 1)$ gives, after one integration by parts, $F - M \le E_{\mathrm{ang}}^- = 4.600000001$ uniformly in $(b, q)$.
2. **Longitudinal mode and quarter-circle left-sum.** Testing the constant function $M = 1$ gives $\sigma_0 \le \alpha - qS/h$. Testing the span of $1, \cos(\pi(\mu - \mu_1)/h), \dots, \cos(n\pi(\mu - \mu_1)/h)$ with $\cosh 2\mu \ge \cosh 2\mu_1$ gives $\sigma_n \le (n\pi/h)^2 + \alpha - 2q\cosh 2\mu_1$, and therefore
$$N_N(k) \ge M\!\left(\tfrac{qS}{h}, q\right) + \sum_{n=1}^{N_{\max}} M\!\left(2q\cosh 2\mu_1 - \left(\tfrac{n\pi}{h}\right)^2, q\right).$$
The lattice sum is compared with a quarter-disk area through $D(R) = R + \sum_{n=1}^{\lfloor R\rfloor}\sqrt{R^2 - n^2} - \frac{\pi}{4}R^2 - c_+R$ with $c_+ = 1 - \pi/4 = 0.214601836$, which is continuous, strictly concave on each $(N, N+1)$, and nonnegative.
3. **Quadratic unimodality radial bounds.** For $p(\mu) = \tfrac{k^2}{2}\cosh 2\mu - b$ the function $w = p'/(4p^{3/2})$ has at most one critical point on $[1, \infty)$ in the variable $X = \cosh 2\mu$, because the critical-point equation is the quadratic $\tfrac12 k^2X^2 + 2bX - \tfrac32 k^2 = 0$. Hence $w$ is unimodal for every $(b, k)$, and the bulk and turning-point radial counts are bounded below uniformly in $\mu_1 \in [0, \infty)$, with the constant
$$\mathcal C(\mu_1, h) = \min\bigl(2\cosh(\mu_1 + h),\ \cosh h + \coth(2\mu_1)\sinh h\bigr)$$
bounded at both ends of the $\mu_1$ range.
4. **Bonnet-Abel high-frequency tail and first-cell scaling.** Stieltjes summation by parts against the nonincreasing lower envelope, together with Bonnet's second mean value theorem on the sawtooth $x - \lfloor x\rfloor - \tfrac12$, gives in the variables $\varepsilon = e^{-2\mu_1}$ and $\kappa = ke^{\mu_1}$ a bound of the form $N_N - \mathcal W \ge \kappa\,(\tilde\alpha - \tilde\delta\kappa^{-1/3} - \tilde\beta\kappa^{-1/2} - E_{\mathrm{ang}}^-/\kappa)$. On the first cell the identity $(e^{2h} - 1 - 2h) + \varepsilon^2(1 - e^{-2h} - 2h) = \sum_{m \ge 2}\frac{(2h)^m}{m!}(1 - (-1)^m\varepsilon^2)$ has nonnegative coefficients for every $\varepsilon \in [0, 1]$, which carries the certificate at $h_{\min}$ down to $h \to 0^+$.

The four lemmas are combined by a four-interval relay over frequency, and the relay is verified in interval arithmetic on $116$ boxes in $\mu_1$. Table 3 gives representative boxes and Table 4 the regional summary.

| $\mu_1$ box | $h_{\mathrm{thin}}$ certified |
|---|---|
| $[0, 0.005]$ | 0.087999999 |
| $[0.095, 0.100]$ | 0.054499999 |
| $[0.10, 0.12]$ | 0.047999999 |
| $[0.50, 0.52]$ | 0.026499999 |
| $[1.48, 1.50]$ | 0.024499999 |
| $[1.50, 1.60]$ | 0.023999999 |
| $[3.9, 4.0]$ | 0.024499999 |
| $[4.0, \infty)$ | 0.024499999 |

: Selected Stage 1 boxes and their certified thin-ring thresholds, from the shipped log.

Table 4 repeats the thresholds in aggregate form, one row per region of $\mu_1$.

| Region | $h_{\mathrm{thin}}$ |
|---|---|
| slit region $[0, 0.10]$ | 0.054499999 |
| middle $[0.10, 1.50]$ | 0.023999999 |
| outer $[1.50, 4.00]$ | 0.023999999 |
| far $[4.00, \infty)$ | 0.024499999 |

: Regional Stage 1 thresholds. The global threshold over all $\mu_1$ is $0.023999999$, binding in the box $[1.0400, 1.0600]$.

The log reports $116$ boxes in $\mu_1$, $0$ failures, and the verdict `CERTIFIED_UNCONDITIONAL`. The certified value of $\pi$ used is the interval $[3.1415926535897927, 3.1415926535897940]$. The Stage 1 theorem is stated only for $h \le 0.023999999$ for all $\mu_1$, while the higher slit thresholds are reported because they are certified in the same run and are used again in Stage 2.

# Stage 2: Thin Band and Outer Bands {#sec.stage2}

Stage 2 has two fronts. Front A raises the thin-ring threshold with the quarter-circle left-sum and the Vaaler tail [Vaa85]. Front B closes the unbounded outer bands $\mu_1 \ge M_{\mathrm{out}}(h)$ by outer-scaled interval coordinates ($\kappa_o = k e^{\mu_2}$, $\varepsilon_2 = e^{-2\mu_2} \in [0, e^{-2(M_{\mathrm{out}} + h_a)}]$): outer-radius monotonicity (Lemma 2.4) alone cannot transfer a growing Weyl area, so `code/stage2_hthin_and_outer_cert.c` instead encloses the rescaled Weyl coefficient $W_{\mathrm{out}}(\mu_1, h) = \frac{1}{8}(1 - \varepsilon_2^2 - e^{-2h}(1 - \varepsilon_1^2))$, the radial phase profile $\psi_{\mathrm{out}}$, and the angular/Vaaler error envelopes uniformly across the entire unbounded ray $\mu_1 \ge M_{\mathrm{out}}$ (and across $h \in [h_a, h_b]$, including $[6.20, \infty)$ where $\rho = e^{-h} \in [0, e^{-6.20}]$) in one outward-rounded interval march plus high-frequency Vaaler tail.

```{=latex}
\begin{theorem}[Stage 2]
```

*Inequality (1.1) holds for all $k \ge 0$ in two regions. Front A: all $(\mu_1, h)$ with $0 < h \le 0.150499999$ (with larger thresholds on the $\mu_1$ ranges of Table 5). Front B: for each of the twelve $h$ bands of Table 6, all $\mu_1 \ge M_{\mathrm{out}}$ listed for that band.*

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-3
label: PROVED
certificate: results/stage2_hthin_and_outer_cert_O0.txt
-->

*Proof of Theorem 3.* The constants are $E_{\mathrm{ang}}^- = 4.175010606$ (sharpening Stage 1 by direct Sturm-Liouville / Riccati interval verification on $q \le Q_1$ and modified Prüfer integration by parts on $q \ge Q_1$), together with the degree-3 Vaaler constants $2c_3 = 0.250241911$ and $2q_{\max} = 0.922761479$. The uniform spectral estimates governing the outer-scaled march and the all-higher-frequency Vaaler tail (which extend to Stages 3, 4, and 5) are derived explicitly in Section 7.1 below. Front A covers eight strips of $\mu_1$ with $98$ subintervals ("strips" in the log), $5161$ cells and $914{,}962$ slabs.

| $\mu_1$ range | $h_{\mathrm{thin}}$ | Strips | Cells | Slabs |
|---|---|---|---|---|
| $[0, 0.15]$ | 0.150499999 | 38 | 1608 | 342,407 |
| $[0.15, 0.35]$ | 0.164999999 | 20 | 963 | 184,296 |
| $[0.35, 0.50]$ | 0.224999999 | 7 | 398 | 62,964 |
| $[0.50, 0.75]$ | 0.294999999 | 7 | 488 | 81,209 |
| $[0.75, 1.00]$ | 0.379999999 | 7 | 411 | 71,192 |
| $[1.00, 1.50]$ | 0.444999999 | 7 | 414 | 67,146 |
| $[1.50, 2.40]$ | 0.564999999 | 7 | 493 | 61,785 |
| $[2.40, \infty)$ | 0.649999999 | 5 | 386 | 43,963 |

: Stage 2 Front A: certified thin-band thresholds. Totals: $98$ strips, $5161$ cells, $914{,}962$ slabs, and global threshold $h_{\mathrm{thin}} = 0.150499999$.

Front B certifies twelve bands in $h$ and closes everything to the right of the outer radius $M_{\mathrm{out}}$ in each band.

| $h$ band | $M_{\mathrm{out}}$ | Cells | Slabs |
|-------------|-------------|-------------|----------|
| $[0.64, 1.00]$ | 2.40 | 16 | 6715 |
| $[1.00, 1.50]$ | 2.40 | 32 | 18,579 |
| $[1.50, 2.00]$ | 2.40 | 32 | 46,925 |
| $[2.00, 2.30]$ | 2.40 | 16 | 53,893 |
| $[2.30, 2.60]$ | 2.40 | 16 | 88,796 |
| $[2.60, 2.95]$ | 2.30 | 13 | 116,857 |
| $[2.95, 3.30]$ | 2.30 | 6 | 44,574 |
| $[3.30, 4.10]$ | 1.90 | 5 | 40,658 |
| $[4.10, 4.80]$ | 1.35 | 2 | 19,466 |
| $[4.80, 5.55]$ | 0.55 | 2 | 24,785 |
| $[5.55, 6.20]$ | 0.00 | 1 | 11,277 |
| $[6.20, \infty)$ | 0.00 | 1 | 6902 |

: Stage 2 Front B: twelve outer bands, all closed. Totals: $142$ cells, $479{,}427$ slabs. The log reports `ALL_H_CLOSED_ABOVE_MU1` $= 2.40$ (every $h$ up to $5.55$ is closed for $\mu_1 \ge 2.40$) and `ALL_MU1_CLOSED_ABOVE_H` $= 5.55$ (every $\mu_1$ is closed for $h \ge 5.55$).

The two fronts leave open a compact set of area $K_{\mathrm{rem}} = 9.738425$, the sum of $4.054925$ (the part that Stages 4 and 5 still have to close after Stage 3) and $5.683500$ (the part that Stage 3 removes); these areas are recorded in `lean/PolyaNeumannConfocal2D/Manifest.lean`. The log verdict is `PASS` with `NFAIL = 0`.

# Stage 3: Right Wall, Top Wall, Staircase and Lift {#sec.stage3}

Stage 3 introduces a compact-box outer-scaled engine. Its ingredients are an exact $16$-cell concave secant angular integral, an exact corner-monotone Weyl upper bound over each box, the Vaaler [Vaa85] plus Riccati turning-point bound of Stage 2 extended to compact boxes, and a rescaled Neumann count with a truncated Dirichlet-Neumann Rayleigh-Ritz bridge. The Rayleigh-Ritz certificate is an inertia count of a shifted matrix by Bunch-Kaufman $LDL^T$ factorization [BK77] in outward-rounded arithmetic.

```{=latex}
\begin{theorem}[Stage 3]
```

*Inequality (1.1) holds for all $k \ge 0$ on the four sections of Tables 7 to 10, which together with Stage 2 leave an open compact set of area $4.054925$.*

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-4
label: PROVED
certificate: results/stage3_compact_core_cert_O0.txt
-->

*Proof of Theorem 4.* The sections are the right wall $\mu_1 \in [1.20, 2.40]$ for all $h > 0$, the top wall $h \in [5.05, 5.55]$ for all $\mu_1$ (slit included), an upper staircase on $\mu_1 \in [0.25, 1.20]$, and a lower lift on $\mu_1 \in [0.50, 1.20]$. Table 7 lists the blocks of the first section, and Tables 8 to 10 the others.

| Block ($\mu_1 \times h$) | Cells | Slabs |
|---|---|---|
| $[2.30, 2.40] \times [0.56, 2.60]$ | 82 | 179,996 |
| $[1.90, 2.30] \times [0.56, 3.30]$ | 214 | 734,600 |
| $[1.50, 1.90] \times [0.56, 4.10]$ | 357 | 1,153,828 |
| $[1.35, 1.50] \times [0.44, 4.10]$ | 230 | 786,068 |
| $[1.20, 1.35] \times [0.44, 1.50]$ | 118 | 109,356 |
| $[1.20, 1.35] \times [1.50, 2.90]$ | 242 | 1,330,135 |
| $[1.20, 1.35] \times [2.90, 4.80]$ | 22 | 220,463 |

: Stage 3 Section 1, right wall $\mu_1 \in [1.20, 2.40]$ for all $h > 0$: $1265$ cells, $4{,}514{,}446$ slabs.

The second section of Stage 3 is the top wall, and it contains the focal slit.

| Block ($\mu_1 \times h$) | Cells | Slabs |
|---|---|---|
| $[0, 0.15] \times [5.05, 5.55]$ | 14 | 117,876 |
| $[0.15, 0.35] \times [5.05, 5.55]$ | 1 | 18,808 |
| $[0.35, 0.55] \times [5.05, 5.55]$ | 1 | 14,068 |

: Stage 3 Section 2, top wall: $16$ cells, $150{,}752$ slabs. The first block contains the focal slit.

The third section of Stage 3 is the upper staircase, which lies between the right wall and the lower lift.

| Block ($\mu_1 \times h$) | Cells | Slabs |
|---|---|---|
| $[1.00, 1.20] \times [2.80, 4.80]$ | 67 | 717,138 |
| $[0.875, 1.00] \times [3.20, 4.80]$ | 22 | 268,693 |
| $[0.75, 0.875] \times [3.45, 4.80]$ | 16 | 219,554 |
| $[0.55, 0.75] \times [3.80, 4.80]$ | 16 | 282,875 |
| $[0.50, 0.55] \times [4.00, 5.05]$ | 7 | 123,426 |
| $[0.35, 0.50] \times [4.35, 5.05]$ | 9 | 170,979 |
| $[0.30, 0.35] \times [4.65, 5.05]$ | 2 | 55,622 |
| $[0.25, 0.30] \times [4.85, 5.05]$ | 1 | 24,121 |

: Stage 3 Section 3, upper staircase: $140$ cells, $1{,}862{,}408$ slabs.

The fourth section of Stage 3 is the lower lift, which is made of many small cells.

| Block ($\mu_1 \times h$) | Cells | Slabs |
|---|---|---|
| $[1.10, 1.20] \times [0.44, 1.25]$ | 100 | 73,885 |
| $[1.00, 1.10] \times [0.44, 1.10]$ | 136 | 94,143 |
| $[0.85, 1.00] \times [0.375, 1.00]$ | 481 | 276,668 |
| $[0.75, 0.85] \times [0.375, 0.80]$ | 314 | 155,407 |
| $[0.65, 0.75] \times [0.29, 0.75]$ | 601 | 311,815 |
| $[0.50, 0.65] \times [0.29, 0.38]$ | 152 | 41,958 |

: Stage 3 Section 4, lower lift: $1784$ cells, $953{,}876$ slabs.

In total Stage 3 certifies $24$ blocks, $3205$ cells and $7{,}481{,}482$ slabs, with `NFAIL = 0`, `ALL_H_CLOSED_ABOVE_MU1` $= 1.20$ and `ALL_MU1_CLOSED_ABOVE_H` $= 5.05$. The check constant is `F_SEC_CHK` $= 0.899607960$, the certified lower bound of the secant angular integral at one fixed test input, which the program tests against a fixed window. The area removed from $K_{\mathrm{rem}}$ is $5.683500$, leaving $4.054925$.

# Stage 4: Deeper Walls via Airy First-Zero Turning Points {#sec.stage4}

Stage 4 refines the Stage 3 engine at the turning point. The first zero of the Airy function bounds the radial phase near the turning point of the potential, and the Vaaler majorant is taken at degree $15$ for the high-frequency tail, with constant $2c_{15} = 0.067704013$. The check constants are `F_SEC_CHK` $= 0.899607960$ and `F_TP_CHK` $= 0.380660210$, the certified lower bounds of the secant integral and of the turning-point trapezoid integral at fixed test inputs, each tested against a fixed window, with the same $E_{\mathrm{ang}}^- = 4.175010606$.

```{=latex}
\begin{theorem}[Stage 4]
```

*Inequality (1.1) holds for all $k \ge 0$ on the four sections of Tables 11 to 14, so that only nine strips of total area $2.215200$ remain open.*

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-5
label: PROVED
certificate: results/stage4_compact_core_cert_O0.txt
-->

*Proof of Theorem 5.* The first section of Stage 4 is the right wall on $\mu_1 \in [0.75, 1.20]$.

| Block ($\mu_1 \times h$) | Cells | Slabs |
|---|---|---|
| $[1.10, 1.20] \times [1.25, 2.80]$ | 109 | 235,597 |
| $[1.00, 1.10] \times [1.10, 2.80]$ | 169 | 329,061 |
| $[0.875, 1.00] \times [1.00, 2.10]$ | 212 | 313,739 |
| $[0.875, 1.00] \times [2.10, 3.20]$ | 74 | 401,670 |
| $[0.8125, 0.875] \times [0.80, 2.125]$ | 306 | 410,034 |
| $[0.8125, 0.875] \times [2.125, 3.45]$ | 82 | 483,499 |
| $[0.75, 0.8125] \times [0.80, 1.68]$ | 257 | 366,056 |
| $[0.75, 0.8125] \times [1.68, 2.78]$ | 176 | 746,175 |
| $[0.75, 0.8125] \times [2.78, 3.45]$ | 28 | 218,736 |

: Stage 4 Section 1, right wall $\mu_1 \in [0.75, 1.20]$: $1413$ cells, $3{,}504{,}567$ slabs.

The second section of Stage 4 is the top wall, again with the focal slit included.

| Block ($\mu_1 \times h$) | Cells | Slabs |
|---|---|---|
| $[0, 0.075] \times [4.07, 4.25]$ | 4 | 78,997 |
| $[0.075, 0.15] \times [4.00, 4.25]$ | 5 | 75,043 |
| $[0, 0.15] \times [4.25, 5.05]$ | 10 | 85,090 |

: Stage 4 Section 2, top wall blocks with $\mu_1 \in [0, 0.15]$ and $h \in [4.00, 5.05]$, slit included: $19$ cells, $239{,}130$ slabs.

The third section of Stage 4 is the deep upper staircase.

| Block ($\mu_1 \times h$) | Cells | Slabs |
|---|---|---|
| $[0.15, 0.25] \times [3.95, 5.05]$ | 15 | 150,195 |
| $[0.25, 0.35] \times [3.65, 4.85]$ | 28 | 391,302 |
| $[0.35, 0.50] \times [3.20, 4.35]$ | 51 | 572,525 |
| $[0.50, 0.65] \times [3.00, 4.00]$ | 43 | 464,088 |
| $[0.65, 0.75] \times [2.60, 3.80]$ | 78 | 712,527 |

: Stage 4 Section 3, deep upper staircase on $\mu_1 \in [0.15, 0.75]$: $215$ cells, $2{,}290{,}637$ slabs.

The fourth section of Stage 4 is the lower lift.

| Block ($\mu_1 \times h$) | Cells | Slabs |
|---|---|---|
| $[0.65, 0.75] \times [0.75, 1.45]$ | 881 | 1,030,767 |
| $[0.55, 0.65] \times [0.38, 0.70]$ | 425 | 174,527 |
| $[0.50, 0.55] \times [0.38, 0.59]$ | 205 | 82,580 |
| $[0.425, 0.50] \times [0.22, 0.308]$ | 84 | 14,616 |

: Stage 4 Section 4, lower lift on $\mu_1 \in [0.425, 0.75]$: 1595 cells, 1,302,490 slabs.

Altogether Stage 4 certifies $21$ blocks, $3242$ cells and $7{,}336{,}824$ slabs, with `NFAIL = 0`, `ALL_H_CLOSED_ABOVE_MU1` $= 0.75$ and `ALL_MU1_CLOSED_ABOVE_H` $= 4.07$, verified byte-identically across `-O0`, `-O2`, and `-O1 -fsanitize=undefined` with `FMA=0`, `hwsqrt=0`, `x87=0`, and `libm=0` (`results/stage4_compact_core_cert_O0.txt` and `results/stage4_parity_O0_O2_ubsan.txt`). The compact remainder is the union of nine strips, listed in Table 15 as $\mu_1$ interval against the open $h$ interval.

| Strip | $\mu_1$ | open $h$ interval |
|---|---|---|
| 1 | $[0, 0.075]$ | $(0.1505, 4.070)$ |
| 2 | $[0.075, 0.15]$ | $(0.1505, 4.000)$ |
| 3 | $[0.15, 0.25]$ | $(0.165, 3.950)$ |
| 4 | $[0.25, 0.35]$ | $(0.165, 3.650)$ |
| 5 | $[0.35, 0.425]$ | $(0.225, 3.200)$ |
| 6 | $[0.425, 0.50]$ | $(0.308, 3.200)$ |
| 7 | $[0.50, 0.55]$ | $(0.590, 3.000)$ |
| 8 | $[0.55, 0.65]$ | $(0.700, 3.000)$ |
| 9 | $[0.65, 0.75]$ | $(1.450, 2.600)$ |

: The nine open strips left by Stage 4, of total area $K_{\mathrm{rem}} = 2.215200$.

These nine strips are exactly the input of Stage 5. Their union is contained in the rectangle $[0, 0.750] \times [0.150, 4.070]$, and the next section covers them by overlapping strips and closes each cell of the cover.

# Stage 5: Final Closure of the Compact Core {#sec.stage5}

## Uniform Spectral Estimates Underlying Stages 2 to 5 {#sec.stage5_estimates}

Before summarizing the Stage 5 cover, we derive explicitly the three uniform spectral estimates evaluated in `code/stage5_final_closure_cert.c` (and in simplified form in Stages 2 to 4) in outer-scaled variables $k_o := k e^{\mu_2}$, $\beta_{\mathrm{out}} := 2 b / k_o^2$, $\varepsilon_2 := e^{-2\mu_2}$, $\varepsilon_1 := e^{-2\mu_1}$, and $\rho := e^{-h}$.

1. **Unimodal bulk radial phase loss (`0.6405 * w_max`, `bulk_unimodal_tau_hi`).** On an oscillatory radial interval $[\mu_1, \mu_2]$ where $p(\mu) = 2q\cosh 2\mu - b > 0$ ($q = \frac{1}{4}\varepsilon_2 k_o^2$), the scaled Prüfer angle $\tilde\theta$ defined by $M = p^{-1/4}\tilde\rho\cos\tilde\theta$, $M' = -p^{1/4}\tilde\rho\sin\tilde\theta$ has exact Neumann initial angle $\tilde\theta(\mu_1) = 0 \pmod{\pi}$ (since $M'(\mu_1) = 0$ and $M(\mu_1) > 0$, so $N_{\mathrm{rad}} = \lfloor \tilde\theta(\mu_2)/\pi \rfloor + 1$) and satisfies
   $$\tilde\theta'(\mu) = \sqrt{p(\mu)}\bigl(1 - w(\mu)\sin 2\tilde\theta(\mu)\bigr), \qquad w(\mu) := \frac{p'(\mu)}{4 p(\mu)^{3/2}} = \frac{\sinh 2\mu}{2\sqrt{2q}\,(\cosh 2\mu - \alpha)^{3/2}} \ge 0,$$
   with $\alpha := b/(2q) = \beta_{\mathrm{out}}/\varepsilon_2$. In the variable $X = \cosh 2\mu \ge 1$ (with $X > \alpha$ by positivity $p(\mu) > 0$), differentiating $\sqrt{X^2 - 1}/(X - \alpha)^{3/2}$ yields $X^2 + 2\alpha X - 3 = 0$, whose unique root in $(\max(1, \alpha), \infty)$ is $X_s = -\alpha + \sqrt{\alpha^2 + 3}$ when $\alpha < 1$, and no root in $(\alpha, \infty)$ when $\alpha \ge 1$ (for $\alpha = 1$ the quadratic root $X = 1$ is excluded by $p(\mu) > 0$, i.e. $X > 1$). Thus $w(\mu)$ is unimodal on $[\mu_1, \mu_2]$, and on the extended half-line $[\mu_1, \infty)$ ($X \in [X_1, \infty)$, $X_1 = \cosh 2\mu_1$) its maximum is attained at $X_u := \max(X_1, X_s)$ and equals $w_{\max} := \frac{\sqrt{X_u^2 - 1}}{2\sqrt{2q}\,(X_u - \alpha)^{3/2}}$, which therefore upper-bounds $\max_{\mu \in [\mu_1, \mu_2]} w(\mu)$. Whenever $w_{\max} < 0.95 < 1$, we have $\tilde\theta' > 0$, so changing variables to $\tilde\theta \in [0, \Theta]$ ($\Theta := \tilde\theta(\mu_2)$) and writing $\frac{1}{1 - w\sin 2\tilde\theta} - 1 = w\sin 2\tilde\theta + \frac{w^2\sin^2 2\tilde\theta}{1 - w\sin 2\tilde\theta}$ gives the exact phase-loss decomposition
   $$\int_{\mu_1}^{\mu_2} \sqrt{p}\, d\mu - \Theta \;=\; \int_0^{\Theta} w(\tilde\theta)\sin 2\tilde\theta\, d\tilde\theta \;+\; \int_0^{\Theta} \frac{w(\tilde\theta)^2\sin^2 2\tilde\theta}{1 - w(\tilde\theta)\sin 2\tilde\theta}\, d\tilde\theta.$$
   Both terms must be upper-bounded with their exact signs (the quadratic term is nonnegative and increases the loss). For the linear term, because $w \ge 0$ is unimodal, every superlevel set $\{w \ge t\} \subset [0, \Theta]$ is a single interval $[a_t, b_t]$ on which $\int_{a_t}^{b_t}\sin 2\theta\, d\theta = \frac{1}{2}(\cos 2a_t - \cos 2b_t) \le 1$, so layer-cake integration yields $\int_0^{\Theta} w(\tilde\theta)\sin 2\tilde\theta\, d\tilde\theta \le w_{\max}$. For the positive quadratic term, changing variables back to $\mu$ cancels $1 - w\sin 2\tilde\theta$ identically via $d\tilde\theta / (1 - w\sin 2\tilde\theta) = \sqrt{p}\, d\mu$:
   $$\int_0^{\Theta} \frac{w^2\sin^2 2\tilde\theta}{1 - w\sin 2\tilde\theta}\, d\tilde\theta \;=\; \int_{\mu_1}^{\mu_2} w(\mu)^2\sqrt{p(\mu)}\sin^2(2\tilde\theta(\mu))\, d\mu \;\le\; \int_{X_1}^{\infty} \frac{\sqrt{X^2 - 1}}{8\sqrt{2q}\,(X - \alpha)^{5/2}}\, dX.$$
   When $\alpha \in [-1, 1)$ (every Mathieu eigenvalue satisfies $b \ge -2q$, hence $\alpha \ge -1$), splitting at $X_u = \max(X_1, X_s)$ gives: (i) on $[X_1, X_u]$, $\int_{X_1}^{X_u} \frac{w(X)}{4(X - \alpha)}\, dX \le \frac{w_{\max}}{4}\ln\frac{X_s - \alpha}{1 - \alpha} \le \frac{\ln 2}{4}\, w_{\max}$ because $X_s - \alpha \le 2(1 - \alpha) \iff \alpha^2 \le 1$; and (ii) on $[X_u, \infty)$, the ratio $g(X) := \frac{X^2 - 1}{(X - \alpha)^2}$ has derivative $g'(X) = \frac{2(1 - \alpha X)}{(X - \alpha)^3}$ and satisfies $g(X) \le 2 g(X_u)$ for all $X \ge X_u$: for $\alpha \le 0$, $g$ increases on $[1, \infty)$ to $\sup g = 1$ while $2 g(X_s) - 1 = \frac{1 - \alpha^2}{(X_s - \alpha)^2} \ge 0$, so $g(X) \le 1 \le 2 g(X_s) \le 2 g(X_u)$; for $\alpha \in (0, 1)$, $g$ increases on $[1, 1/\alpha]$ to its maximum $g(1/\alpha) = \frac{1}{1 - \alpha^2}$ and decreases on $[1/\alpha, \infty)$, and at $X_s$ we have $2(1 - \alpha^2) g(X_s) - 1 = \frac{1 - 5\alpha^2 - 4\alpha^4 + 4\alpha^3\sqrt{\alpha^2 + 3}}{(X_s - \alpha)^2} \ge 0$ (manifestly positive for $\alpha^2 < 1/8$ since $1 - 5\alpha^2 - 4\alpha^4 > 5/16$, and nonnegative for $\alpha^2 \ge 1/8$ since $16\alpha^6(\alpha^2 + 3) - (4\alpha^4 + 5\alpha^2 - 1)^2 = (\alpha^2 - 1)^2(8\alpha^2 - 1) \ge 0$), so $g(X) \le 2 g(X_s) \le 2 g(X_u)$ when $X_u \le 1/\alpha$ and $g(X) \le g(X_u) \le 2 g(X_u)$ when $X_u > 1/\alpha$. Hence $\sqrt{X^2 - 1} \le \sqrt{2}\,\frac{X - \alpha}{X_u - \alpha}\sqrt{X_u^2 - 1}$ on $[X_u, \infty)$, and the tail integral is at most $\frac{\sqrt{2}}{2}\, w_{\max}$. Combining linear and quadratic bounds gives
   $$\frac{\Theta}{\pi} \;\ge\; \frac{1}{\pi}\int_{\mu_1}^{\mu_2} \sqrt{p}\, d\mu - \frac{1 + \frac{\ln 2}{4} + \frac{\sqrt{2}}{2}}{\pi}\, w_{\max} \;\ge\; \frac{1}{\pi}\int_{\mu_1}^{\mu_2} \sqrt{p}\, d\mu - \frac{2}{\pi}\, w_{\max}, \qquad \frac{1 + \frac{\ln 2}{4} + \frac{\sqrt{2}}{2}}{\pi} \approx 0.598548 < \frac{2}{\pi} \approx 0.636620 < 0.6405.$$
   When $\beta_{\mathrm{out}} \ge \varepsilon_2$ (so $\alpha_0 := \beta_{\mathrm{out}}/\varepsilon_2 \ge 1$ and $X_1 > \alpha_0$, with $p(\mu_1) = \frac{1}{2} k_o^2(\beta_{\mathrm{in}} - \beta_{\mathrm{out}}) > 0$ and $p'(\mu_1) = \frac{1}{2} k_o^2\rho^2(1 - \varepsilon_1^2)$), $w(\mu)$ is strictly decreasing on $[\mu_1, \mu_2]$ with exact maximum $w_1 = w(\mu_1) = \frac{\rho^2(1 - \varepsilon_1^2)}{2\sqrt{2}\, k_o\,(\beta_{\mathrm{in}} - \beta_{\mathrm{out}})^{3/2}}$; for all $X \ge X_1 > \alpha_0 \ge 1$, $g'(X) = \frac{2(1 - \alpha_0 X)}{(X - \alpha_0)^3} < 0$ gives $g(X) \le g(X_1)$ and quadratic integral $\le \frac{1}{2} w_1$, so total phase loss is at most $(1 + \frac{1}{2}) w_1 = \frac{3}{2} w_1$ (hence $\frac{3}{2\pi} w_1$). For any $\beta \le \beta_{\mathrm{out}}$, $p(\mu; b) \ge p(\mu; b_{\mathrm{out}}) > 0$ pointwise with unchanged $p'(\mu)$, so $w(\mu; \beta) \le w(\mu; \beta_{\mathrm{out}}) \le w_1$ (keeping the unimodal linear term $\le w_1$) and $X - \alpha(\beta) \ge X - \alpha_0$ pointwise on $[X_1, \infty)$ (keeping the quadratic integral $\le \frac{1}{2} w_1$), so the same bound $\frac{3}{2\pi} w_1$ holds uniformly for every $\beta \le \beta_{\mathrm{out}}$, matching `bulk_unimodal_tau_hi` exactly.

2. **Angular Airy-Prüfer band bound (`angular_airy_band_c_lo`, `angular_airy_uniform_c_lo`).** Fix a signed band $\alpha = b/(2q) \in [a_l, a_h] \subset (-1, 1)$ with $a_l \ge 0$ or $a_h \le 0$ and $q \ge q_{\mathrm{lo}} > 2$. The quarter-period Mathieu potential $u(\eta) = 2q(\cos 2\eta_0 - \cos 2\eta)$ has its unique turning point at $\eta_0 = \frac{1}{2}\arccos\alpha \in (0, \pi/2)$ with slope $a := u'(\eta_0) = 4q\sin 2\eta_0 > 0$. On the evanescent interval $[0, \eta_0]$, comparison against the constant-coefficient hyperbolic barrier at the midpoint $\eta_0/2$ (using $\cos\eta_0 - \cos 2\eta_0 \ge g_{\min} > 0$) bounds the logarithmic derivative at $\eta_0$ by $r_{\mathrm{norm}} \le 0.730\, k_{\mathrm{dec}}^{1/3} + 2 g_{\mathrm{lo}}/(\sinh(g_{\mathrm{lo}}\eta_0) a^{1/3})$. On $[\eta_0, \eta_0 + s_{\max}]$, writing $\eta = \eta_0 + s$ and $u(\eta_0 + s) = a s\,\chi(s)$ with explicit two-sided trigonometric bounds $\chi_{\mathrm{lo}} \le \chi(s) \le \chi_{\mathrm{hi}}$ (where $\chi(s) = \frac{\sin s}{s}\frac{\sin(2\eta_0 + s)}{\sin 2\eta_0}$), Sturm comparison against the constant-slope Airy equation $y'' + \chi_{\mathrm{lo}} a s\, y = 0$ (rescaled to $x = (\chi_{\mathrm{lo}} a)^{1/3} s$) locates a certified first zero $s_z \le x_z / (\chi_{\mathrm{lo}} a)^{1/3} \le s_{\max}$ with exact action $\int_{\eta_0}^{\eta_0 + s_z} \sqrt{u}\, d\eta \le A_z := \sqrt{\chi_{\mathrm{hi}}/\chi_{\mathrm{lo}}}\,\frac{2}{3} x_z^{3/2}$. On the remaining strictly oscillatory interval $[\eta_z, \pi/2]$ ($\eta_z := \eta_0 + s_z$, $u_z := u(\eta_z)$, $u_{\mathrm{end}} := u(\pi/2) = 2q(\alpha + 1)$), note that $u(\eta) = 2q(\alpha - \cos 2\eta)$ ($\alpha = \cos 2\eta_0 \in (-1, 1)$) satisfies $(u')^2 = 16q^2(1 - \cos^2 2\eta) = a^2 + 16q\alpha u - 4u^2$ and hence $u'' = 8q\alpha - 4u$. For the Prüfer weight $w(\eta) := u'(\eta)/(4 u(\eta)^{3/2}) > 0$, direct substitution gives
   $$w'(\eta) = \frac{2 u u'' - 3(u')^2}{8 u^{5/2}}, \qquad 2 u u'' - 3(u')^2 = -3a^2 - 32q\alpha u + 4u^2 = 16q^2\bigl(\cos^2 2\eta + 2\alpha\cos 2\eta - 3\bigr) < 0$$
   strictly on $(\eta_0, \pi/2)$, because $y \mapsto y^2 + 2\alpha y - 3$ is convex on $[-1, \alpha]$ with strictly negative endpoint values $-2(1 + \alpha) < 0$ at $y = -1$ and $-3(1 - \alpha^2) < 0$ at $y = \alpha$. Thus $w$ is strictly decreasing on $[\eta_z, \pi/2]$, even though $u' = 4q\sin 2\eta$ itself need not be monotone after $\eta_z$. On $[\eta_0, \eta_0 + s_z]$, Sturm comparison against the upper-potential Airy equation $y'' + \chi_{\mathrm{hi}} a s\, y = 0$ (whose normalized solution $Y_0(x)$ with $Y_0(0) = 1$, $Y_0'(0) = 0$ satisfies $Y_0(x) > 0$ on $[0, 1.984]$, verified in `certify_airy_zero_constants`) shows that the first zero satisfies $s_z \ge 1.984/(\chi_{\mathrm{hi}} a)^{1/3}$, whence $u_z \ge \chi_{\mathrm{lo}} a s_z \ge c_u a^{2/3}$ with
   $$c_u := \frac{1.984\,\chi_{\mathrm{lo}}}{\chi_{\mathrm{hi}}^{1/3}}$$
   (matching `code/stage5_final_closure_cert.c` lines 3376 and 4032). Moreover, whenever $c_{\mathrm{ang}} > -0.3185$ (so $A_z + E_z < \frac{\pi}{2}(2 + 0.3185) < 3.642$ with $A_z \ge \frac{2}{3}(1.984)^{3/2}\sqrt{\chi_{\mathrm{hi}}/\chi_{\mathrm{lo}}} > 1.8629\sqrt{\chi_{\mathrm{hi}}/\chi_{\mathrm{lo}}}$), one has $w(\eta_z) < 1$ uniformly for both signs $\alpha \le 0$ and $\alpha > 0$: because $u'(\eta) = 4q\sin 2\eta > 0$ is concave on $[\eta_0, \eta_z] \subset (0, \pi/2)$ with $u(\eta_0) = 0$, concavity gives $u'(\eta_0 + t) \ge (t/s_z)u'_z$ on $[0, s_z]$ and integrating yields $u_z \ge \frac{1}{2} s_z u'_z$, whence $w(\eta_z) = u'_z/(4 u_z^{3/2}) \le \frac{1}{2 s_z \sqrt{u_z}} \le \frac{\sqrt{\chi_{\mathrm{hi}}/\chi_{\mathrm{lo}}}}{2 \cdot 1.984^{3/2}} < \frac{3.642/1.8629}{2 \cdot 2.7945} < 0.36 < 1$ (valid identically for both `angular_airy_band_c_lo` and `angular_airy_uniform_c_lo`, which subtracts the cotangent term in $\chi_{\mathrm{lo}}$ for both signs). Consequently the sine Prüfer equation $\theta'(\eta) = \sqrt{u}(1 + w\sin 2\theta) > 0$ starts cleanly at $\theta(\eta_z) = 0$ (where $y(\eta_z) = 0$), and $\frac{1}{1 + w\sin 2\theta} - 1 = -w\sin 2\theta + \frac{w^2\sin^2 2\theta}{1 + w\sin 2\theta}$ yields
   $$\int_{\eta_z}^{\pi/2} \sqrt{u}\, d\eta - \Theta_{\mathrm{end}} \;=\; -\int_0^{\Theta_{\mathrm{end}}} w(\theta)\, d(\sin^2\theta) \;+\; \int_0^{\Theta_{\mathrm{end}}} \frac{w(\theta)^2\sin^2 2\theta}{1 + w(\theta)\sin 2\theta}\, d\theta.$$
   Because $w \ge 0$ is strictly decreasing and $\sin^2(0) = 0$, integration by parts gives $\int_0^{\Theta_{\mathrm{end}}} w\, d(\sin^2\theta) = w(\Theta_{\mathrm{end}})\sin^2\Theta_{\mathrm{end}} - \int_0^{\Theta_{\mathrm{end}}} \sin^2\theta\, dw(\theta) \ge 0$, so the linear term makes a nonpositive contribution to the phase loss. For the remaining positive quadratic loss, substituting $d\theta/(1 + w\sin 2\theta) = \sqrt{u}\, d\eta$ and $u'\, d\eta = du$ together with $u' = \sqrt{a^2 + 16q\alpha u - 4u^2} \le a + 4\sqrt{q u}$ (valid for all $\alpha \in (-1, 1)$ since $16q\alpha u - 4u^2 \le 16 q u$) gives
   $$\int_0^{\Theta_{\mathrm{end}}} \frac{w(\theta)^2\sin^2 2\theta}{1 + w(\theta)\sin 2\theta}\, d\theta \;=\; \int_{\eta_z}^{\pi/2} \frac{(u')^2}{16 u^{5/2}}\sin^2(2\theta)\, d\eta \;\le\; \int_{u_z}^{u_{\mathrm{end}}} \frac{u'}{16 u^{5/2}}\, du \;\le\; \frac{a}{24\, u_z^{3/2}} + \frac{\sqrt{q}}{4\, u_z} \;\le\; \frac{1}{24\, c_u^{3/2}} + \frac{1}{4\, c_u (16 s_2^2)^{1/3} q^{1/6}} \;=:\; E_{z,1} + E_{z,2} \;=\; E_z,$$
   where the last step uses $u_z \ge c_u a^{2/3}$ and $a = 4q\sin 2\eta_0 \ge 4q s_2$ (with $s_2 \le \sin 2\eta_0$). Combining the four quarter-period Mathieu classes yields the uniform band lower bound
   $$M(b, q) \;\ge\; 2\left\lfloor \frac{1}{2} k_o f(\beta_{\mathrm{out}}) + c_{\mathrm{ang}} \right\rfloor, \qquad c_{\mathrm{ang}} := 2 - \frac{2}{\pi}(A_z + E_z),$$
   whenever $c_{\mathrm{ang}} > -0.3185$ (improving over the global floor $E_{\mathrm{ang}}^-$ across all interior bands).

3. **All-higher-frequency Vaaler degree-$N$ remainder (`find_p5_best_kout0`, lines 4544-4563).** For any fixed box $(\mu_1, h) \in [\mu_a, \mu_b] \times [h_a, h_b]$, `find_p5_best_kout0` returns the minimum threshold $k_{\mathrm{thresh}}$ certified across three routines: (i) the lifted inner-monotone routine `s4_monotone_only_k0` (lines 4548-4556, calling `s4_monotone_eval_at` at lines 1615-1686), (ii) the unified outer-scaled tail `find_p5_unified_kout0` (line 4557, lines 4220-4542, invoked when `best > 2000.0`), and (iii) the decoupled outer tail `find_p4_decoupled_outer_kout0` (line 4558, lines 2885-2970, invoked when `best > 8000.0`). In every case, proving that a certificate at $k_o = k_t$ implies $N_N(\Omega; k) \ge \mathcal{W}(\Omega; k)$ for **all** $k_o \ge k_t$ requires **fixing the successful threshold witness** (cutoffs, mode-partition weights, and loss bounds certified at $k_t$) rather than varying those parameters with $k_o$:

   - **Unified tail (`find_p5_unified_kout0`, lines 4220-4542).** Because $N_{\mathrm{rad}}(b) = \lfloor \Theta/\pi \rfloor + 1 = \Theta/\pi + \frac{1}{2} - s(\Theta/\pi)$ ($s(x) = x - \lfloor x \rfloor - \frac{1}{2}$), Stieltjes summation over the radial thresholds with bulk loss $\le \tau_{\mathrm{bulk}}$, sliver loss $\le \frac{1}{2} + \tau_{\mathrm{sliv}}$, and turning-point loss $\le l_{\mathrm{ric}}$ uses exact leading coefficients
     $$c_{\mathrm{bulk}} := 0.5 - \tau_{\mathrm{bulk}}, \qquad c_{\mathrm{tp}} := 0.5 - l_{\mathrm{ric}} \qquad (c_{\mathrm{bulk}} \ge c_{\mathrm{tp}} > 0).$$
     Writing $\mathrm{pos\_main} = c_{\mathrm{tp}} F_{2,\mathrm{ok}}^{\mathrm{lo}} + (c_{\mathrm{bulk}} - c_{\mathrm{tp}}) F_{1,\mathrm{ok}}^{\mathrm{lo}}$, $\mathrm{sliv\_pen} = (c_{\mathrm{tp}} + \tau_{\mathrm{sliv}})\Delta I_{\mathrm{sliv,ok}}^{\mathrm{hi}} + (c_{\mathrm{bulk}} + \tau_{\mathrm{sliv}})\Delta f_{\mathrm{tr}}$, and $\mathrm{perim} = \mathrm{pos\_main} - \mathrm{sliv\_pen} - \mathrm{ang\_cost}$ (lines 4516-4521), where $\Delta I_{\mathrm{sliv,ok}}^{\mathrm{hi}}$ bounds $F(B_{\mathrm{cut}}) - F(B_1)$ (`dI_sliv_ok_hi`, line 4286) and $\Delta f_{\mathrm{tr}}$ bounds $F(B_1) - F(B_{\mathrm{bk}})$ across **both** candidate bulk branches (`ma > 0.0` inner-bulk quadrature bound, lines 4393-4432, and `q_lo > 16.0` unimodal-bulk branch, lines 4433-4445; in the unimodal branch, for any $(\varepsilon_2, \eta)$ on the box and $b_{\mathrm{bk}} < \varepsilon_{2,\mathrm{lo}}$, the elementary square-root bound gives $\sqrt{\varepsilon_2\sin^2\eta + \frac{1}{2}(\varepsilon_2 - b_{\mathrm{bk}})} - \sqrt{\varepsilon_2\sin^2\eta} \le \sqrt{\frac{1}{2}(\varepsilon_2 - b_{\mathrm{bk}})}$, so $\Delta F \le \frac{4}{\pi}\cdot\frac{\pi}{2}\sqrt{\frac{1}{2}(\varepsilon_{2,\mathrm{hi}} - b_{\mathrm{bk}})} = \sqrt{2(\varepsilon_{2,\mathrm{hi}} - b_{\mathrm{bk}})}$ uniformly over the entire box, evaluated as `df2 = isqrt(mul(pt(2.0), sub(pt(eps2_hi), pt(b_bk)))).hi` at line 4440 and combined via $\min(\mathrm{df1}, \mathrm{df2})$ before line 4442 explicitly adds `dF_2q_B1_ok_hi` from lines 4262-4273, bounding $F(B_1) - F(2q) = \frac{4}{\pi} e^{-\mu_2}\int_0^{\pi/2}\frac{\sinh^2\mu_1}{\sqrt{\sinh^2\mu_1 + \sin^2\eta} + \sin\eta}\, d\eta$ on $(2q, B_1)$ uniformly over $[\mu_a, \mu_b] \times [h_a, h_b]$, so both `sliv_pen` and the sliver sawtooth bounds `saw_s1`, `saw_s2` at lines 4523-4524 cover the entire interval $[B_{\mathrm{bk}}, B_{\mathrm{cut}}]$). Here
     $$\mathrm{ang\_cost} = \mathrm{ER}_{\mathrm{base}}\,\psi_{\mathrm{tot,ok}}^{\mathrm{hi}} + e_{\mathrm{mid,ex}}\,\Delta\psi_{\mathrm{mid}} + e_{\mathrm{edg,ex}}\,\Delta\psi_{\mathrm{edges},15} + e_{\mathrm{sl,ex}}\,\Delta\psi_{\mathrm{sliv},2q}^{\mathrm{hi}} + e_{\mathrm{sh,ex}}\,\Delta\psi_{\mathrm{pt,shell}}$$
     (lines 4479-4488), where $\mathrm{ER}_{\mathrm{pt}} = 1 + 2\delta_{\mathrm{ang}}$, $\mathrm{ER}_{\mathrm{base}} = \mathrm{ER}_{\mathrm{pt}}$ (if $\mu_{\mathrm{vdc}} < 0$) or $\min(\mathrm{ER}_{\mathrm{pt}}, 2 C_N^{\mathrm{hi}} + 4\pi S_{J,N}^{\mathrm{hi}}\delta_{\mathrm{ang,vdc}})$, $E_{\mathrm{tp,edg}} = 2.6370$, $E_{\mathrm{tp,mid}} = \min(2.6370, 2 - 2 c_{\mathrm{ang}})$ when `angular_airy_uniform_c_lo` succeeds, $e_{\mathrm{mid,ex}} = \max(0, E_{\mathrm{tp,mid}} - \mathrm{ER}_{\mathrm{base}})$, $e_{\mathrm{edg,ex}} = \max(0, E_{\mathrm{tp,edg}} - E_{\mathrm{tp,mid}})$, $e_{\mathrm{sl,ex}} = \max(0, E_{\mathrm{ang}}^- - \mathrm{ER}_{\mathrm{base}})$, and $e_{\mathrm{sh,ex}} = \mathbf{1}_{\mu_{\mathrm{vdc}} > \mu_{\mathrm{cut}}}\max(0, \mathrm{ER}_{\mathrm{pt}} - \mathrm{ER}_{\mathrm{base}})$. Letting $c_{\mathrm{bulk}}, c_{\mathrm{tp}}, E_{\mathrm{tp,mid}}$ vary with $k_o$ is **not** termwise monotone ($c_{\mathrm{bulk}} - c_{\mathrm{tp}}$ and both terms of $\mathrm{sliv\_pen}$ can move adversely, and decreasing $E_{\mathrm{tp,mid}}$ increases $e_{\mathrm{edg,ex}}$). Instead, fix at $k_o = k_t$ the winning triple $(\mu_{\mathrm{cut}}, \mu_{\mathrm{vdc}}, N)$, the winning bulk branch and cutoff $b_{\mathrm{bk}}^* := b_{\mathrm{bk}}(k_t)$ (when the unimodal branch is chosen), the sawtooth cutoffs $l_1^* := (\kappa_{\mathrm{in}}^{\mathrm{lo}}(k_t))^{-4/3}$ (in `sawtooth_band_term_hi`), $L_2^* := L_2(k_t)$ (in `saw_s2`), and $l_{2,d}^* := l_{2,d}(k_t)$ (in `saw_tp_hi`), the Vaaler quadrature parameter $\eta^* \in \texttt{ETAS}$ attaining `vaaler_vdc_outer_deg_hi` at $k_t$, and the threshold loss/angular values $\tau_{\mathrm{bulk}}^*, \Delta f_{\mathrm{tr}}^*, l_{\mathrm{ric}}^*, \tau_{\mathrm{sliv}}^*, L_{\mathrm{sliv}}^*, \mathrm{ER}_{\mathrm{pt}}^*, \mathrm{ER}_{\mathrm{base}}^*, E_{\mathrm{tp,mid}}^*, E_{\mathrm{tp,edg}}^*$. Every fixed witness bound remains **admissible** for all $k_o \ge k_t$: (a) in the inner-bulk branch ($\mu_a > 0$), increasing $\kappa_{\mathrm{in}} \ge k_o \rho_{\mathrm{lo}}$ preserves the $D_0$ threshold and decreases $w_{\mathrm{low}} \propto \kappa_{\mathrm{in}}^{-1}$ and $\Delta f_{\mathrm{tr}}$, while in the unimodal-bulk branch holding $b_{\mathrm{bk}}^* < \varepsilon_{2,\mathrm{lo}}$ fixed keeps $\alpha_{\mathrm{hi}}$ and $X_u$ fixed and decreases $\tau_{\mathrm{bulk}}(b_{\mathrm{bk}}^*, k_o) \propto q_{\mathrm{lo}}^{-1/2} \le \tau_{\mathrm{bulk}}^*$ with unchanged $\Delta f_{\mathrm{tr}}^*$; (b) increasing $\kappa_{\mathrm{cut,lo}}$ and $k_{\mathrm{lo}}$ makes `tau_tp_best_cert_hi` $\le l_{\mathrm{ric}}^*$ and `tau_band_cert_hi` $\le \tau_{\mathrm{sliv}}^*$ nonincreasing and decreases $w_{\mathrm{ang}}, w_{\mathrm{vdc}} \propto k_{\mathrm{lo}}^{-1}$, keeping $\mathrm{ER}_{\mathrm{pt}}^*, \mathrm{ER}_{\mathrm{base}}^*$ admissible; (c) `angular_airy_uniform_c_lo` at $q_{\mathrm{lo}}(k_t)$ certifies $c_{\mathrm{ang}}^*$ simultaneously for every $q \ge q_{\mathrm{lo}}(k_t)$ ($a \ge a_{\mathrm{lo}}$, decreasing $g_{\mathrm{lo}}/\sinh(g_{\mathrm{lo}}\eta_0)$, $s_z \le s_{\max}$, and $q^{-1/6} \le q_{\mathrm{lo}}(k_t)^{-1/6}$), so $E_{\mathrm{tp,mid}}^*$ remains a valid bound on $[-1.7q, 1.7q]$ for all $k_o \ge k_t$. With these threshold witnesses held fixed, all box-only constants ($F_{2,\mathrm{ok}}^{\mathrm{lo}}, F_{1,\mathrm{ok}}^{\mathrm{lo}}, \Delta I_{\mathrm{sliv,ok}}^{\mathrm{hi}}, \psi_{\mathrm{tot,ok}}^{\mathrm{hi}}, \Delta\psi_{2q,\mathrm{ok}}^{\mathrm{hi}}, \Delta\psi_{\mathrm{edges},15}, \Delta\psi_{\mathrm{sliv},2q}^{\mathrm{hi}}, \Delta\psi_{\mathrm{pt,shell}}$) are independent of $k_o$, so $\mathrm{perim}^*(k_o) \equiv \mathrm{perim}(k_t)$ is identically constant (with zero cancellation in $c_{\mathrm{bulk}}^* - c_{\mathrm{tp}}^*$ or $e_{\mathrm{edg,ex}}^*$). Meanwhile every term of $\mathrm{tot\_err}^*(k_o)$ (lines 4490-4526) is nonincreasing for $k_o \ge k_t$: $\mathrm{endp}(k_o) \propto k_o^{-1}$ and $\mathrm{saw\_bulk}(k_o) \propto k_o^{-1/2}$ decrease strictly; $\mathrm{saw\_sliv} = \min(s_1, s_2)$ has constant $s_1$ and (at fixed cutoffs $l_1^*, L_2^*$) constant boundary terms $\frac{1}{2}\sqrt{l_1^*}$, $\frac{1}{2}\min(\sqrt{L_2^*}, L_2^*/\sqrt{v_h})$ plus dyadic pieces $\propto \kappa_{\mathrm{in}}^{-1}$; for the turning-point sawtooth `saw_tp_hi` (lines 4316-4334 and 4493-4511), in $v = (b - 2q)/k_o^2 \in [v_{\mathrm{cut,min}}, v_h(\mu_2)]$ with undoubled `vcut_min` $= e^{-2\mu_{2,\mathrm{hi}}}\sinh^2\mu_{\mathrm{cut}}$ matching `vh_min` $= \frac{1}{4}(1 - \varepsilon_{2,\mathrm{hi}})^2$, both $F'(v) = \frac{2}{\pi}\int_0^{\pi/2}(v + \varepsilon_2\sin^2\eta)^{-1/2}d\eta$ (`F_prime_v_hi`, lines 4149-4161) and $\psi'(v) = \frac{1}{2\pi}\int_0^{\sqrt{v_h - v}} ((v + z^2)(v + \varepsilon_2 + z^2))^{-1/2}dz$ (`psi_prime_v_lo`, lines 4163-4188) are positive and strictly decreasing in $v$, so applying Bonnet's second mean value theorem twice on each dyadic interval $[v_1, v_2]$ gives $\left|\int_{v_1}^{v_2} s(k_o \tilde\psi(v)) F'(v)\, dv\right| \le \frac{F'(v_1)}{8 k_o \psi'(v_2)}$, while splitting $[v_{\mathrm{top}}, v_h(\mu_2)]$ at the moving cut $v_{\mathrm{cut2}}(\mu_2) = v_h(\mu_2) - l_{2,d}^*$ gives $\frac{1}{2} F'(v_{h,\min} - l_{2,d}^*)\, l_{2,d}^*$ plus $\frac{F'(v_{\mathrm{top}})}{8 k_o \psi'_{v,\mathrm{top,lo}}}$ (`psi_prime_top_lo`, lines 4190-4218, bounding $\psi'(v_h(\varepsilon_2) - l_{2,d}^*; \varepsilon_2)$ uniformly over $\varepsilon_2 \in [\varepsilon_{2,\mathrm{lo}}, \varepsilon_{2,\mathrm{hi}}]$), which has constant `sl2` plus terms $\propto k_o^{-1}$; and $\mathrm{vdc\_tp}(k_o)$ (`vaaler_vdc_outer_deg_hi` at fixed $\eta^*$, lines 2472-2510) has fixed $m_{\max}$ and $l_{2j} = j c_{2,\mathrm{blk}}/k_o$, so each per-block term $(\mathrm{res}_b + \mathrm{non}_b)/k_o$ equals $\frac{2}{k_o} + \frac{4}{\sqrt{\pi j c_{2,\mathrm{blk}} k_o}}$ when uncapped ($\delta = \sqrt{l_{2j}/\pi} \le 0.25$) and $\frac{2}{k_o} + \frac{2\delta}{j c_{2,\mathrm{blk}}} + \frac{2}{\pi\delta k_o}$ when capped at $\delta = 0.25$ (continuous at the switch, plus an additional $k_o^{-1}$ contribution from initial `sj_hi = 1.0`, line 2492, all strictly decreasing in $k_o$), and the tail $2q_{\max}^{\mathrm{hi}}(k_o^{-1} + \frac{1}{3}c_t (\eta^*)^{3/2})$ decreases strictly. Thus $\mathrm{perim}(k_t) - \mathrm{tot\_err}^*(k_o) \ge \mathrm{perim}(k_t) - \mathrm{tot\_err}(k_t) \ge 0$ for every $k_o \ge k_t$.

   - **Alternate tail branches (`find_p5_best_kout0`, lines 4548-4558).** Both alternate routines preserve the exact same fixed-witness proof:
     1. `s4_monotone_only_k0` (lines 4548-4556, calling `s4_monotone_eval_at` at lines 1615-1686) certifies `g.lo >= 0` at inner-scaled frequency $\kappa_0 = k_{0,\mathrm{in}}$ and lifts to $\mathrm{ko}_4 \ge k_{0,\mathrm{in}} e^{h_b}$. For any $(\mu_1, h) \in [\mu_a, \mu_b] \times [h_a, h_b]$ and $k_o \ge \mathrm{ko}_4$, one has $\kappa_{\mathrm{in}} = k_o e^{-h} \ge k_{0,\mathrm{in}} e^{h_b - h} \ge k_{0,\mathrm{in}}$. Fixing the threshold witness $(\tau_{\mathrm{bulk}}^*, b_{>2q}^*, L_{\mathrm{tp}}^*, \eta_0^*, \mathrm{ER}^*)$ at $k_{0,\mathrm{in}}$ (and cutoffs $(l_1^*, l_2^*)$ in `sawtooth_band_term_hi`): increasing $\kappa_0 \ge k_{0,\mathrm{in}}$ keeps the $D_0$ and $\mu$-shift inequalities valid and decreases $w_{\mathrm{low}}, w_{\mathrm{ang}}(\eta_0^*, \kappa_0) \propto \kappa_0^{-1}$, `tau_band_cert_hi`, and `tau_tp_best_cert_hi`, keeping `perim` constant; meanwhile `ang_sp` decreases via $(1 + \tau_{\mathrm{bulk}}^* + L_{\mathrm{tp}}^*)/\kappa_0$, `delta_t` decreases (at fixed `jump_hi*`) because $D_0/\kappa_0^{2/3}$ decreases in every quadrature term of `f_sum_hi`, `bulk_saw_c / sqrt(kap0)` and `E_ANG / kap0` decrease strictly, and `sawtooth_band_term_hi` at fixed $(l_1^*, l_2^*)$ is nonincreasing.
     2. `find_p4_decoupled_outer_kout0` (line 4558, lines 2885-2970, when `best > 8000.0` and $H_{\min} = \mu_a + h_a \ge 1.50$) fixes $(N, h_c)$ ($N \in \{7, 15\}$, $\mu_s = H_{\min} - h_c$, $L_1^{\mathrm{hi}} = 0.81837$) and uses the moving turning-point cut $\mu_{\mathrm{cut}}(\mu_2) := \mu_2 - h_c \ge \mu_s$ over $(\mu_1, h) \in [\mu_a, \mu_b] \times [h_a, h_b]$ (so $\mu_2 = \mu_1 + h \ge H_{\min}$). Because $x \mapsto e^{-x}\sinh^3(x - h_c)$ has positive derivative $e^{-x}\sinh^2(x - h_c)(3\cosh(x - h_c) - \sinh(x - h_c)) > 0$ for all $x > h_c$, the angular Prüfer denominator satisfies $k\sinh^3(\mu_2 - h_c) = k_o e^{-\mu_2}\sinh^3(\mu_2 - h_c) \ge k_o e^{-H_{\min}}\sinh^3(\mu_s) \ge k_o e^{-(\mu_a + h_b)}\sinh^3(\mu_s) = k_{\mathrm{lo}}\sinh^3(\mu_s)$ (line 2918) uniformly across the box, even when $\mu_1 > \mu_a$. Fixing the threshold witness $(l_{\mathrm{tp}}^*, \mathrm{ER}^*, l_{2,d}^*, \eta^*)$ at $k_o = k_t$: increasing $k_o \ge k_t$ increases $\kappa_s = k_o e^{-h_c}$ and $k_{\mathrm{lo}} = k_o e^{-(\mu_a + h_b)}$, keeping $l_{\mathrm{tp}}^*$ and $\mathrm{ER}^*$ admissible and `perim` constant, while `endp_hi` $\propto k_o^{-1}$, `saw_hi` (via the same Double-Bonnet `F_prime_v_hi`, `psi_prime_v_lo`, `psi_prime_top_lo` bounds at lines 2934-2963 with fixed $l_{2,d}^*$), and `vdc_hi` at fixed $\eta^*$ all decrease or remain nonincreasing.
     3. Finally, `cert_box_v5_rec2` (lines 3908-3975) either computes `ko_target` on the cell via `find_p5_best_kout0` or inherits `ko_inherited` from an enclosing ancestor box (valid by box-inclusion monotonicity of every envelope) and advances the slab march until $k_r > k_t$, closing $[0, k_r] \cup [k_t, \infty) = [0, \infty)$.

## Stage 5 Cover, Leaf Archive, and Reproducibility Status {#sec.stage5_cover}

Stage 5 covers the nine strips of Table 15 by thirteen overlapping strips of the rectangle $[0, 0.750] \times [0.150, 4.070]$, listed in Tables 16 and 17. Each strip is cut into root parent cells. A root cell that does not close within exact deterministic integer caps (`--max-cells 64`, `--max-depth 8`, `--max-slabs 250000`, with zero wall-clock timeouts) is split by the deterministic quadtree driver (`code/stage5_quadtree_driver.py`, matching the exact binary-midpoint $2 \times 2$ splitting rule of `code/stage5_leaf_coords.c`) into four sub-leaves to depth at most $6$. Each leaf is then certified by the adaptive single-axis subdivision of `code/stage5_final_closure_cert.c`, which in v1.1 enforces strict $k_r > k_t$, outward-rounded `sub(1, del)` arguments to `iacos01` in `angular_airy_uniform_c_lo`, the exact $2\sqrt{2}$ factor in `bulk_unimodal_tau_hi`, and rigorous handling of intervals straddling $\pi/4$ in `F_tp_trap_lo` and `cos_q_hi`.

```{=latex}
\begin{theorem}[Stage 5]
```

*Under the deterministic Stage 5 interval certifier `code/stage5_final_closure_cert.c`, inequality (1.1) holds for all $k \ge 0$ across all thirteen overlapping strips covering the compact remainder of Stage 4 (`results/stage5_strip01_leaves.tsv` through `results/stage5_strip13_leaves.tsv`). In the v1.1 archive, all $2{,}512$ root parent cells ($1{,}273$ direct and $1{,}239$ exact $2 \times 2$ quadtree parents producing $45{,}612$ sub-leaves, for $46{,}885$ leaves, $534{,}373$ adaptive cells, and $2{,}259{,}606{,}544$ frequency slabs in total, 100% directly executed under the final certifier with zero legacy leaves) are certified with `ok=1`, strict per-cell $k_r > k_t$ across every adaptive cell, archived leaf-by-leaf, verified with `code/stage5_partition_verify.py` (`PARTITION_VERIFY_PASS`, zero gaps, zero overlaps, zero failed leaves, global minimum per-cell slack $+2.418 \times 10^{-8}$ at `s02_m00_h10_q22321`, tracked across every adaptive cell by `p5_record_leaf` at `code/stage5_final_closure_cert.c` lines 3871-3905), and verified across all $46{,}885$ leaves in `results/stage5_tail_threshold_audit.txt` (`0` tail-threshold violations, `0` legacy leaves), alongside twelve `-O0 == -O2 == UBSan` spot-checked boxes (`9` archived leaves and `3` refined child sub-boxes of archived leaves; `results/stage5_spotcheck_O0_eq_O2.txt` and `results/stage5_spotcheck_ubsan.txt`) and the complete replay manifest (`results/stage5_replay_manifest.json`).*

```{=latex}
\end{theorem}
```

<!-- statement
id: thm-6
label: PROVED
certificate: results/stage5_strip01_leaves.tsv, results/stage5_strip02_leaves.tsv, results/stage5_strip03_leaves.tsv, results/stage5_strip04_leaves.tsv, results/stage5_strip05_leaves.tsv, results/stage5_strip06_leaves.tsv, results/stage5_strip07_leaves.tsv, results/stage5_strip08_leaves.tsv, results/stage5_strip09_leaves.tsv, results/stage5_strip10_leaves.tsv, results/stage5_strip11_leaves.tsv, results/stage5_strip12_leaves.tsv, results/stage5_strip13_leaves.tsv, results/stage5_replay_manifest.json, results/stage5_strip_summary.txt, results/stage5_spotcheck_O0_eq_O2.txt, results/stage5_spotcheck_ubsan.txt
-->

*Proof of Theorem 6.* The certified quantity on a cell is a reach $k_r$, the largest frequency up to which the interval count of the Neumann modes exceeds the Weyl upper bound, together with a target $k_t$ above which an analytic tail takes over: a Vaaler tail of degree $N \in \{1, 2, 3, 7, 15\}$ selected per cell. A cell is closed if and only if $k_r > k_t$ in outward-rounded arithmetic. The adaptive outer mesh `MY_OUT` takes values in $\{64, 128, 192\}$, because a fixed value of $64$ meets an $O(1/64^2)\,k_o^2$ trapezoid floor near $k_o \approx 3880$. The multi-degree Vaaler choice reduces the worst-case target from above $20{,}300$ to at most $7349.16$.

| Strip | $\mu_1$ | $h$ | Area | Direct/split | Leaves |
|--------|----------------|----------------|------------|------------|----------|
| 1 | $[0, 0.075]$ | $[0.150, 1.200]$ | 0.078750 | 66/190 | 1732 |
| 2 | $[0, 0.075]$ | $[1.200, 4.070]$ | 0.215250 | 74/118 | 30,948 |
| 3 | $[0.075, 0.150]$ | $[0.150, 1.200]$ | 0.078750 | 60/196 | 1243 |
| 4 | $[0.075, 0.150]$ | $[1.200, 4.000]$ | 0.210000 | 82/110 | 6585 |
| 5 | $[0.150, 0.250]$ | $[0.164, 1.200]$ | 0.103600 | 154/102 | 562 |
| 6 | $[0.150, 0.250]$ | $[1.200, 3.950]$ | 0.275000 | 106/86 | 1713 |
| 7 | $[0.250, 0.350]$ | $[0.164, 1.200]$ | 0.103600 | 132/124 | 709 |
| 8 | $[0.250, 0.350]$ | $[1.200, 3.650]$ | 0.245000 | 109/83 | 1101 |
| 9 | $[0.350, 0.425]$ | $[0.224, 3.200]$ | 0.223200 | 86/106 | 1338 |
| 10 | $[0.425, 0.500]$ | $[0.307, 3.200]$ | 0.216975 | 107/85 | 501 |
| 11 | $[0.500, 0.550]$ | $[0.589, 3.000]$ | 0.120550 | 57/39 | 213 |
| 12 | $[0.550, 0.650]$ | $[0.699, 3.000]$ | 0.230100 | 144/0 | 144 |
| 13 | $[0.650, 0.750]$ | $[1.449, 2.600]$ | 0.115100 | 96/0 | 96 |
| Total |  |  | 2.215875 | 1273/1239 | 46,885 |

: Stage 5 strips: geometry. "Direct/split" counts root parent cells closed directly or split into sub-leaves ($1239$ roots give $45{,}612$ sub-leaves, so there are $1273 + 45{,}612 = 46{,}885$ leaf boxes).

Table 16 records the geometry of the thirteen strips. Table 17 gives, for the same strips, the number of cells and slabs and the depth and target reached.

| Strip | Cells | Slabs | QD/D | max $k_t$ |
|--------|------------|------------------|--------|----------|
| 1 | 72,670 | 109,110,104 | 3/7 | 3073.12 |
| 2 | 245,847 | 1,538,047,100 | 6/7 | 7349.15 |
| 3 | 35,910 | 42,224,333 | 2/6 | 2601.85 |
| 4 | 70,104 | 341,246,837 | 5/8 | 6299.40 |
| 5 | 22,909 | 22,284,635 | 1/6 | 2224.69 |
| 6 | 38,611 | 127,232,610 | 4/8 | 5723.13 |
| 7 | 10,905 | 7,684,971 | 2/6 | 1822.46 |
| 8 | 14,746 | 36,133,450 | 3/7 | 4800.94 |
| 9 | 10,292 | 15,852,247 | 2/6 | 4164.03 |
| 10 | 5780 | 8,591,094 | 2/6 | 3800.24 |
| 11 | 2479 | 4,161,741 | 1/6 | 3402.50 |
| 12 | 3358 | 5,226,873 | 0/6 | 3258.85 |
| 13 | 762 | 1,810,549 | 0/5 | 2885.84 |
| Total | 534,373 | 2,259,606,544 | 6/8 | 7349.15 |

: Stage 5 strips: certificate effort. QD/D gives the maximal quadtree level and the maximal adaptive depth, and $k_t$ is the largest target frequency (rounded to two decimals).


The thirteen strips cover the nine Stage 4 strips with a strict overlap of $2.215875 - 2.215200 = 0.000675$, so the compact remainder drops from $2.215200$ to $0$. There are no failures: $\texttt{NFAIL} = 0$.

**Tightest archived per-cell slack.** The smallest positive slack across every adaptive cell of every archived leaf (tracked per cell by `p5_record_leaf` at `code/stage5_final_closure_cert.c` lines 3871-3905 via `min_slack_kr` and `min_slack_kt`) across all $46{,}885$ archived leaves ($534{,}373$ adaptive cells) is $+2.417527867 \times 10^{-8}$, at the leaf `s02_m00_h10_q22321` with minimum-slack adaptive-cell reach $k_r = 6849.678695994$ (hex `40bac1adbf054b55`) against target $k_t = 6849.678695970$ (hex `40bac1adbf04e380`); that leaf's maximum-slab pair (`hard_kr`, `hard_kt`) is $6849.681877871$ (hex `40bac1ae8f8c5299`) against $6849.678695970$. The margin is small in decimal terms, but it is positive in the outward-rounded arithmetic, where every operation is rounded in the safe direction, and so it is a valid certificate.

**Reproducibility spot-check, deterministic driver, and full 13-strip leaf archive.** Twelve boxes across Strips 1 to 13 (nine archived leaves: `03`, `04`, `05`, `06`, `08`, `09`, `10`, `11`, `12`, where `12` is `s13_m00_h07` run as a whole root cell; and three refined child sub-boxes of archived leaves: `01` = `s04_m00_h07_q32112` inside `s04_m00_h07_q3211`, `02` = `s02_m02_h04_q223211` inside `s02_m02_h04_q22321`, and `07` = `s04_m00_h07_q32133` inside `s04_m00_h07_q3213`), chosen among the deepest, slowest and tightest regions, were rerun under the fixed v1.1 certifier at `-O0`, `-O2`, and `-O1 -fsanitize=undefined -fno-sanitize-recover=all` and agree bit for bit (`nfail = 0`, zero UBSan diagnostics). Table 18 lists them, with the post-fix `-O0 == -O2` hex words archived in `results/stage5_spotcheck_O0_eq_O2.txt` and the full `-O1 -fsanitize=undefined` transcript archived in `results/stage5_spotcheck_ubsan.txt`. In v1.1 we ship the strictly deterministic integer-budget quadtree driver `code/stage5_quadtree_driver.py` (which aborts cleanly on any unexpected process error or malformed output rather than splitting), the exact IEEE-754/dyadic partition verifier `code/stage5_partition_verify.py`, the complete replay manifest `results/stage5_replay_manifest.json` covering Strips 1 to 13, and complete machine-verifiable leaf archives for **all thirteen strips** (`results/stage5_strip01_leaves.tsv` through `results/stage5_strip13_leaves.tsv`, totaling $46{,}885$ leaves, $534{,}373$ cells, and $2{,}259{,}606{,}544$ slabs with zero legacy leaves), each verified with `code/stage5_partition_verify.py` (`PARTITION_VERIFY_PASS`), together with the full $46{,}885$-leaf tail-threshold audit `results/stage5_tail_threshold_audit.txt`.

| Cell | Reach $k_r$ | Hex of $k_r$ | Remark |
|-------------|-------------|-------------|----------|
| `s04_m00_h07_q32112` | 5388.018672419 | `40b50c04c7b73459` | |
| `s02_m02_h04_q223211` | 5047.558647321 | `40b3b78f0382c6ff` | deepest, QD 6 |
| `s02_m00_h09_q22002` | 7039.390308695 | `40bb7f63eb45491d` | focal slit, high $k_t$ |
| `s01_m00_h31_q202` | 3020.835008684 | `40a799ab86421b09` | focal slit |
| `s02_m00_h10_q22321` | 6849.681877871 | `40bac1ae8f8c5299` | lowest cell slack (min cell 6849.678695994) |
| `s06_m01_h04_q02` | 3662.111707214 | `40ac9c3931b01c8d` | |
| `s04_m00_h07_q32133` | 5408.064259506 | `40b52010734f9dc9` | |
| `s06_m01_h12_q2` | 5350.829354930 | `40b4e6d4509acb2c` | |
| `s08_m02_h11_q23` | 3782.208018003 | `40ad8c6a8155f267` | |
| `s09_m03_h18_q0` | 2693.825107365 | `40a50ba67478f4a1` | |
| `s10_m05_h15_q0` | 2155.490131136 | `40a0d6faf277e3e5` | |
| `s13_m00_h07` | 2630.037225838 | not applicable | cell with `ok=1` |

: Twelve spot-checked Stage 5 boxes (nine archived leaves and three refined child sub-boxes `01`, `02`, `07` of archived leaves) under the fixed v1.1 certifier, byte-identical across `-O0`, `-O2`, and `-O1 -fsanitize=undefined`; hex words from `results/stage5_spotcheck_O0_eq_O2.txt` and UBSan transcript in `results/stage5_spotcheck_ubsan.txt`. The first eleven are `--box` runs with reach values and IEEE-754 hex encodings; the last (`s13_m00_h07`, which is also an archived leaf in Strip 13) is a `--cell` run.

A separate `24`-box byte-parity harness (`code/stage5_ref24.c`) produces a $2441$-byte output that is identical at `-O0` and `-O2` and identical to the shipped `results/stage5_ref24_O0.txt`. In that file, $23$ of the $24$ boxes close and box $1$ does not. The harness is a parity test for the arithmetic, not a closure claim, and no theorem uses it.

The Stage 5 theorem completes the cover. The nine strips of Table 15 are the part of the compact region left by Stages 1 to 4, and the thirteen strips of Table 16 cover them, so Table 1 together with the seam overlaps at $h = 0.1505$, $\mu_1 = 0.75$ and $h = 4.07$ shows that no gap remains.

# Assembly of the Proof {#sec.assembly}

The theorem follows from the five stage theorems and the cover of the half-plane.

*Proof of Theorem \ref{thm:main}.* Let $(\mu_1, h) \in [0, \infty) \times (0, \infty)$ and $k \ge 0$. If $k \le k_1$, inequality (1.1) holds by Section 2.2. Otherwise:

- if $h \le 0.150499999$, Theorem 3 applies (and Theorem 2 for $h \le 0.023999999$);
- if $h \ge 5.55$, Theorem 3 applies for every $\mu_1 \ge 0$;
- if $\mu_1 \ge 2.40$ and $h$ is any positive value up to $5.55$, the outer bands of Table 6 and Theorem 3 apply together with Lemma 2.4;
- if $\mu_1 \ge 1.20$, Theorem 4 applies; if $\mu_1 \ge 0.75$, Theorem 5 applies;
- if $5.05 \le h < 5.55$, Theorem 4 applies for $\mu_1 \le 0.55$ (the top wall of Stage 3), and Theorem 3 with Lemma 2.4 applies for $\mu_1 \ge 0.55$ (the band $[4.80, 5.55]$ of Table 6); together they give `ALL_MU1_CLOSED_ABOVE_H` $= 5.05$ in Stage 3; if $4.07 \le h \le 5.05$, Theorems 4 and 5 apply for every $\mu_1 \ge 0$ (`ALL_MU1_CLOSED_ABOVE_H` $= 4.07$ in Stage 4); if $4.00 \le h \le 4.07$, they apply for every $\mu_1 \ge 0.075$ (Table 12);
- otherwise $(\mu_1, h)$ lies in the rectangle $[0, 0.75] \times [0.150, 4.070]$, which is covered by Theorems 4, 5 and 6.

Each closed region is closed for all $k \ge 0$, because every certificate cell carries both a reach $k_r$ and an analytic tail beyond its target $k_t$. $\square$

The case analysis above is the same cover that the Lean package checks as a purely arithmetical statement (Section 9.2). The cover has no gap: the certified regions are closed sets, and adjacent regions either overlap or share their seam (for example at $h = 4.07$, $4.00$, $3.65$, $3.00$ and $2.60$, at $\mu_1 = 0.75$, and between the Stage 5 strips), so every seam point belongs to a certified region.

# Independent Cross-Check, Zero-libm Audit, and Lean 4 Formalization {#sec.verification}

## Certificate hygiene {#sec.hygiene}

All five certificates, the Stage 5 closure certifier `code/stage5_final_closure_cert.c` included, are compiled with:

> `gcc -std=c99 -ffp-contract=off -frounding-math -fno-fast-math` `-mno-fma -fno-builtin -Wall -Wextra -Werror`

The Stage 1 certificate, the Stage 4 certificate (`results/stage4_parity_O0_O2_ubsan.txt`), the Stage 5 12-box spot-check (`results/stage5_spotcheck_O0_eq_O2.txt` and `results/stage5_spotcheck_ubsan.txt`) and the Stage 5 parity harness (`results/stage5_ref24_O0.txt`) are verified byte-identically across `-O0`, `-O2`, and `-O1 -fsanitize=undefined`; the production Stage 2 and 3 runs were made at `-O0`. Each non-sanitized binary has no `<math.h>` include, no `-lm`, and the dynamic section lists `libc.so.6` only as needed library. A disassembly scan finds zero fused multiply-add instructions (`FMA=0`), zero hardware square-root instructions (`hwsqrt=0`), and zero x87 instructions (`x87=0`). The outward-rounded interval type is built by one-ulp steps on the IEEE-754 bit pattern, so no rounding-mode switch is needed. Where multiple optimization levels are run the outputs are byte-identical, and the shipped logs are checked by `sha256sum -c results/SHA256SUMS.txt`. The script `code/build_and_verify.sh` rebuilds the Stage 1 certificate and the Stage 5 byte-parity harness at both optimization levels, audits both binaries (no `libm`, no fused multiply-add), reruns them, compares the outputs with each other and with the shipped logs, and verifies the shipped digests. The script `code/stage5_spotcheck.sh` rebuilds the Stage 5 core at `-O0` and `-O2`, reruns the twelve boxes of Table 18 and reproduces `results/stage5_spotcheck_O0_eq_O2.txt` byte for byte. The script `code/stage5_strip_audit.py` checks the internal consistency of the Stage 5 strip summary and that its minimum-slack leaf is reproduced in the spot-check record. The spot-check takes about 25 minutes on one 2 GHz core. The Stage 2, 3 and 4 runs take hours (Stage 3 and Stage 4 about 17 to 19 hours each on one core), so they are not repeated by the paper gate; a full independent rerun of Stage 2 at `-O0` (gcc 15.2.0, Intel Xeon E5-2640 v2, 3429 s) reproduced its log byte for byte, with the same SHA-256 as in `results/SHA256SUMS.txt`. Instead `code/stage2to4_transcript_audit.py` checks the source and log digests, matches every logged box to the block table compiled into the source, requires `ok=1` on every row, re-derives every total and the tiling of the regions and bands, and re-renders each log byte for byte. Each full run can be reproduced from its command line.

## Standalone Lean 4 Formalization {#sec.lean}

The directory `lean/` holds the standalone Lean 4 package `PolyaNeumannConfocal2D`, written for Lean 4 [dMU21] (v4.36.0) with no Mathlib. It has eight modules, `GridCover`, `BoxData`, `GluingCover`, `Manifest`, `EllipticCoordinates`, `NeumannCounting`, `FocalSlit` and `MasterAssembly`, with 63 theorems in total, and a file `AxiomsCheck.lean` that prints the axioms of the main results. The command `lake build` and the kernel replay `leanchecker` both exit with status 0 on all nine modules. The sources contain no `sorry`, no `admit`, no `native_decide` and no custom axiom. The only axioms that appear are `propext`, `Classical.choice` and `Quot.sound`.

What Lean proves is the following. The exact-rational seam cover `grid_ok` is proved by kernel `decide`, so the cover of Section 8 has no gap as a finite arithmetical statement. The same holds for the manifest arithmetic that records the certificate totals, the confocal metric factor, the Jacobian, the area identity and the Weyl term, the Hermite floor identity, the one-dimensional Neumann count with its sum-of-products lower bound, the continuity and limit lemma for the focal slit, and the monotonicity in the outer radius.

What Lean does not prove is equally explicit. The calculus facts, namely the fundamental theorem of calculus for the angular and radial integrals, are typed hypotheses in a structure called `Calculus`. The per-box certificate bounds, called `Good` for each certified box, are typed hypotheses as well. Moreover, the theorem `neumann_polya_all_confocal_annuli` in `MasterAssembly` (namespace `PolyaNeumannConfocal2D`) is stated over rational shapes with abstract rational functions `Wf` and `NN` (with no explicit frequency variable) taking the five stage families of bounds as typed hypotheses, while the generic real-interval cover is proved separately in `GluingCover`. The analytic proofs of Section 2 and of the stage sections, and the interval arithmetic of the C99 certificates are not formalized. The Lean package is an independent machine check of the finite seam arithmetic and logical glue, whereas the mathematical proof rests on the analytic derivations of Sections 2 to 7 combined with the C99 interval certificates (with full raw logs archived for Stages 1 to 4 and complete partition-verified leaf TSV archives for all 13 Stage 5 strips).

# Concluding remarks {#sec.concluding}

We have constructed a five-stage analytical and zero-`libm` C99 interval-certificate architecture for the Neumann Pólya inequality $N_N(\Omega; k) \ge \frac{|\Omega|}{4\pi}k^2$ across every two-dimensional confocal elliptic annulus $\Omega(\mu_1, \mu_1 + h)$ with $\mu_1 \in [0, \infty)$ and $h \in (0, \infty)$, the doubly connected focal-slit ellipse $\mu_1 = 0$ included, and for every frequency $k \ge 0$. All five stages are completely archived and independently machine-verifiable directly from the shipped transcripts and leaf TSV archives (`results/`), with the Stage 5 deterministic quadtree driver (`code/stage5_quadtree_driver.py`), replay manifest (`results/stage5_replay_manifest.json`), and exact partition verifier (`code/stage5_partition_verify.py`) verifying all 13 Stage 5 strips ($46{,}885$ leaves, $534{,}373$ cells, $2{,}259{,}606{,}544$ slabs, zero legacy leaves) with zero gaps and zero overlaps.

Three points are worth recording. First, the slit is a member of the family: the area and perimeter are continuous at $\mu_1 = 0$ (each crack face has length $2$, total $4$), the separated problem has the same Neumann conditions in all four Mathieu classes, and the slit count dominates that of the filled ellipse (Proposition 2.3). Second, the margin is robust: in the exact probe of Section 2.4 the perimeter-normalized margin never falls below $+0.164$, and the tightest archived Stage 5 adaptive-cell slack across all $46{,}885$ leaves ($534{,}373$ adaptive cells) has strict positive slack $+2.418 \times 10^{-8}$ in outward-rounded arithmetic. Third, the proof does not use any strict domain monotonicity: the reductions of Section 2.3 and the outer-scaled interval envelopes of Stages 2 to 5 are valid for Neumann eigenvalues.

The result is the Neumann counterpart of the Dirichlet theorem for the same family [Per26d]. The inequality proved here is the non-strict inequality (1.1). The numerical probe shows strict inequality on the $56$ sampled shapes, and strictness for all shapes is not claimed.

# Code and data {#sec.code}

The code and data are archived (DOI: 10.5281/zenodo.25503160) at:

> <https://github.com/mik-tf/polya-neumann-all-2d-confocal-elliptic-annuli>

The package that accompanies this paper contains:

- `code/`: the C99 certificate programs of Stages 1 to 5, the Newton probe, the Stage 5 core headers, the deterministic quadtree driver and partition verifier, the CPU and GPU drivers, the parity harness, the figure script and the build script `build_and_verify.sh`;
- `results/`: the certificate logs for Stages 1 to 4, the Stage 4 `-O0 == -O2 == UBSan` parity log, the complete leaf TSV archives for Stage 5 Strips 1 to 13, the 46,885-leaf tail-threshold audit, the 12-box `-O0 == -O2` and UBSan spot-check logs, the replay manifest, the probe log, the Stage 5 strip summary and `SHA256SUMS.txt`;
- `lean/`: the standalone Lean 4 package, its axioms audit and its checker log;
- `figures/` and `intro/`: the vector figures of this paper and the plain-language companion introduction.

Everything is self-contained. Reproduction of the Stage 1 to 4 logs and the parity harness needs a C99 compiler on x86\_64; the figures need Python 3 and the formal package needs Lean 4. The Stage 5 closure was run as a distributed multi-node CPU sweep of the C99 certifier `code/stage5_final_closure_cert.c` ($2{,}259{,}606{,}544$ slabs across $46{,}885$ leaves), built with the flags of Section 9.1. The CPU and GPU wavefront drivers (`code/stage5_cpu_bfs.c`, `code/stage5_h100.cu`) are companion code, and no theorem depends on them. Because rerunning all 13 strips takes hundreds of core-hours, the package ships all 13 directly executed, partition-verified leaf archives (`results/stage5_strip01_leaves.tsv` through `results/stage5_strip13_leaves.tsv`), checks the summary consistency with `code/stage5_strip_audit.py`, checks every strip partition with `code/stage5_partition_verify.py`, verifies the tail threshold and zero legacy leaves on all $46{,}885$ archived leaves in `results/stage5_tail_threshold_audit.txt`, and replays the twelve cells of Table 18 with `code/stage5_spotcheck.sh`.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Nikolai Filonov, Michael Levitin, Iosif Polterovich and David Sher, whose proof of Pólya's conjecture for Euclidean balls [FLPS23] and for circular annuli [FLPS26a] led us to the Prüfer-angle counting used here. We thank the maintainers of Lean 4 and of the open-source tools used to build this paper.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) was used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.references .unnumbered}

[BK77] J. R. Bunch, L. Kaufman, "Some stable methods for calculating inertia and solving symmetric linear systems", Math. Comp. 31 (1977), 163-179. <https://doi.org/10.1090/S0025-5718-1977-0428694-0>

[DLMF28] NIST Digital Library of Mathematical Functions, Chapter 28, "Mathieu Functions and Hill's Equation". https://dlmf.nist.gov/28

[dMU21] L. de Moura, S. Ullrich, "The Lean 4 theorem prover and programming language", in: Automated Deduction, CADE 28, Lecture Notes in Computer Science 12699, Springer, 2021, 625-635. <https://doi.org/10.1007/978-3-030-79876-5_37>

[FLPS23] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for Euclidean balls", Invent. Math. 234 (2023), 129-169; arXiv:2203.07696. <https://doi.org/10.1007/s00222-023-01198-1>

[FLPS26a] N. Filonov, M. Levitin, I. Polterovich, D. A. Sher, "Pólya's conjecture for Dirichlet eigenvalues of annuli", J. London Math. Soc. 113 (2026), e70425; arXiv:2505.21737. <https://doi.org/10.1112/jlms.70425>

[Kel66] R. Kellner, "On a theorem of Pólya", Amer. Math. Monthly 73 (1966), 856-858.

[Lap97] A. Laptev, "Dirichlet and Neumann eigenvalue problems on domains in Euclidean spaces", J. Funct. Anal. 151 (1997), 531-545.

[McL47] N. W. McLachlan, "Theory and Application of Mathieu Functions", Oxford University Press, Oxford, 1947.

[Per26c] M. Perreault, "Dirichlet Pólya's Conjecture for Continuous Families of Confocal Elliptic Annuli", Version 2.0, Zenodo preprint (2026). <https://doi.org/10.5281/zenodo.25392296>

[Per26d] M. Perreault, "Dirichlet Pólya's Conjecture for All Two-Dimensional Confocal Elliptic Annuli", Version 1.0.1, Zenodo preprint (2026). <https://doi.org/10.5281/zenodo.25455896>

[Pol54] G. Pólya, "Mathematics and Plausible Reasoning", Princeton University Press, Princeton, 1954.

[Pol61] G. Pólya, "On the eigenvalues of vibrating membranes", Proc. London Math. Soc. (3) 11 (1961), 419-433. https://doi.org/10.1112/plms/s3-11.1.419

[Pru26] H. Prüfer, "Neue Herleitung der Sturm-Liouvilleschen Reihenentwicklung stetiger Funktionen", Math. Ann. 95 (1926), 499-518.

[Sze54] G. Szegő, "Inequalities for certain eigenvalues of a membrane of given area", J. Rational Mech. Anal. 3 (1954), 343-356.

[Vaa85] J. D. Vaaler, "Some extremal functions in Fourier analysis", Bull. Amer. Math. Soc. 12 (1985), 183-216. <https://doi.org/10.1090/S0273-0979-1985-15349-2>

[Wei56] H. F. Weinberger, "An isoperimetric inequality for the N-dimensional free membrane problem", J. Rational Mech. Anal. 5 (1956), 633-636.

[Wey12] H. Weyl, "Das asymptotische Verteilungsgesetz der Eigenwerte linearer partieller Differentialgleichungen", Math. Ann. 71 (1912), 441-479.
