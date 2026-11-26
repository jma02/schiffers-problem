# Leads toward the unconditional one-wave problem (soft case first)

This note records attempts on Problem 1 **without** restricting the
reference, as of experiment 40. Nothing here proves the conjecture. It
sorts approaches into dead ends, barriers, and open leads, with the
reasons.

## Reformulation: pockets

For soft data, the simplest possible counterexample is an **invisible
extra component**. If the total field \(u_D\) of a soft obstacle
vanishes on the boundary of a region \(W\) with \(\overline W\subset E_D\),
then \(D\) and \(D\cup W\) have the same far field. Equivalently, \(W\) is a
*non-scattering* Dirichlet obstacle for the incident field \(u_D\). The
general collision replaces \(W\) by a discrepancy component that may
touch \(\partial D\). Either way, the reference field must carry a
**nodal pocket**: a bounded region in its exterior on whose boundary
both \(\Re u\) and \(\Im u\) vanish.

## Dead ends (checked)

1. **Linear orthogonality.** Green's identity in the pocket \(\Omega\)
   against every superposed total field \(U_g\) of the reference gives
   \(\int_{\partial\Omega\cap E}U_g\,\partial_\nu u=0\). If the wall did not
   separate \(E\), the traces of \(U_g\) would be dense (by a
   single-layer argument with the reference's Green function), forcing
   \(\partial_\nu u=0\) and, by Holmgren, \(u\equiv0\). But the wall always
   encloses \(\Omega\). The orthogonal complement is then exactly the
   Dirichlet eigenspace of \(\Omega\), so the argument returns the known
   eigenvalue fact. The same happens with the nested far-field
   difference formula and with reciprocity, which turns the one measured
   column into one row of the far-field kernel.
2. **Local identities.** Rellich identities, the stress tensor, and the
   identity \(\int_{\partial W}\partial_\nu u\,e^{-ikx\cdot y}=0\) hold
   automatically for any eigenfunction. A contradiction must use the
   **global** structure, namely plane wave plus outgoing field.
3. **Degree counting.** The vortex charges in \(W\), the windings of
   \(\partial_\nu u\) on \(\partial W\) and on \(\partial D\), and the
   exterior vortices satisfy a single balance with no forced
   contradiction. The [phase obstruction](phase-obstruction.md) is the
   strongest topological statement available.

## Barriers

4. **Complex media have pockets trivially.** Glue an entire field
   \(\varphi\) that has a closed nodal curve (for example \(J_0(k|x-c|)\))
   to \(e^{ikx\cdot d}\) by any smooth interpolation \(u\) without zeros
   on the gluing set. Then \(q=(\Delta+k^2)u/u\) is a compactly supported
   complex potential whose total field equals \(u\). It is
   non-scattering and contains the pocket. A real \(q\) (lossless) is
   equivalent to \(\operatorname{div}\Im(\bar u\nabla u)=0\) on the gluing
   set, which becomes a flux-matching problem for \(u=\rho e^{i\chi}\).
   A sign \(q\ge0\) is the extra condition
   \(\Delta\rho/\rho+k^2\ge|\nabla\chi|^2\).
   **Open:** does a real \(q\ge0\) with a pocket exist? If it does,
   clouds of tiny soft obstacles homogenize to the potential \(q\)
   (Cioranescu–Murat "strange term"). That would give soft obstacles of
   fixed size, at fixed \(k\), with pocket residuals tending to zero.
   No proof based on uniform estimates could then work, although exact
   uniqueness would be untouched.

## Open leads

5. **Entire eigenfunctions forbid a pocket** (now developed in [pocket-shapes.md](pocket-shapes.md), experiment 46). If \(u|_W\) extends to an
   entire Helmholtz solution, then \(u^s=u-e^{ikx\cdot d}\) is entire and
   radiating, hence zero. That is impossible for a nonempty obstacle. So
   **disk and ellipse pockets are impossible**: the Dirichlet
   eigenfunctions are Bessel and Mathieu products, which are Herglotz
   waves. By the Garabedian–Millar reflection principle, a solution that
   vanishes on an analytic closed curve continues outward as far as the
   Schwarz function \(S\) of \(\partial W\) allows, with singularities
   tied to those of \(S\) (cf. the Khavinson–Shapiro conjecture). All
   singularities of the continuation must lie inside \(D\), while \(u\)
   must stay a plane wave plus an outgoing field at infinity.
   **Lead:** for quadrature-type pockets (\(S\) meromorphic in \(W\)), try
   to show that the continued field has only finitely many isolated
   singular points of finite multipole order. Then a finite outgoing
   multipole field must vanish on \(\partial D\), and in odd dimension
   [experiment 34](finite-multipoles.md) forbids that. In 2D the Bessel
   analogue of that algebraic argument is missing.
6. **Pocket search** (`pocket_search.py`, experiment 40). Minimize the
   dimensionless residual
   \(R=\bigl[\int_{\partial W}|u|^2/\int_W|u|^2\bigr]\,|W|/|\partial W|\)
   over star-shaped \(D\) and \(W\) (four Fourier modes each) at moderate
   size, where no uniqueness theorem applies. \(R\) is about \(1\) for a
   field of uniform size and \(0\) only for an exact pocket. A first run
   without the factor \(|W|/|\partial W|\) only found the trivial escape
   \(|W|\to\infty\), with \(R\sim1/\)size. Results are below.

   **Result of the corrected run** (16 random starts, Nelder–Mead, about
   2500 evaluations each; floating point). These are local optima, not a
   global bound:

   | quantity | value |
   | --- | --- |
   | best \(R\) | **0.287** (seed 14), with \(\lvert W\rvert=43\) and \(W\) about 2 from \(D\) |
   | median \(R\) | 0.59 |
   | starting \(R\) | 0.84–2.2 |
   | mean radius of \(D\) at the best optima | at the upper bound 4 in 12 of 16 runs |

   No pocket appears at moderate size (mean radius of \(D\) at most 4,
   \(18.5\le\lvert W\rvert\le80\), \(k=1\)). The best residual stays far from
   0. The optimizer saturates the size bound on \(D\) and parks \(W\) close
   to it. So the infimum may well fall as obstacles grow, consistent
   with barrier 4. A search over smooth four-mode shapes at moderate
   size is weak evidence against a pocket there; it cannot speak to
   large, rough or multi-component obstacles.

## What to try next

* **Item 4:** settle whether a real potential \(q\ge0\) with a nodal
  pocket exists. Start with the flux-matching construction of
  \(u=\rho e^{i\chi}\) on an annulus. A positive answer is a rigorous
  barrier theorem; a negative answer would be a structural fact worth
  transferring to obstacles.
* **Item 5:** prove the finite-singularity property for quadrature-domain
  pockets, then find a 2D replacement for the odd-dimensional algebraic
  argument of experiment 34. That would exclude a whole explicit class
  of pocket shapes, which is the first unconditional restriction on
  pockets beyond Faber–Krahn and analyticity.

## Lead 7: a necessary condition on the pocket alone (disjoint case)

Let \(W\) be a disjoint pocket of the soft reference \(D\), and let
\(\varphi=u|_W\), a Dirichlet eigenfunction of \(W\) at \(k^2\). Then
\(E_D\) is connected and contains \(\overline W\), so \(\varphi\) and \(u\)
are **the same analytic function**. Hence:

* every singularity of the analytic continuation of \(\varphi\) out of
  \(W\), along paths in \(E_D\), lies in \(\overline D\); and
* outside a large ball, \(\varphi=e^{ikx\cdot d}+(\text{outgoing})\).
  Expanding \(\varphi\) on a large circle as an incoming Herglotz part plus
  an outgoing part, the **incoming density is a single Dirac mass at
  \(d\)**.

So a disjoint-pocket counterexample needs a domain \(W\) with a
Dirichlet eigenfunction whose continuation (i) has compact singular
support and (ii) has the incoming part of a single plane wave. In
addition, (iii) some closed nodal curve of \(\varphi\) must surround that
singular support, and that curve becomes \(\partial D\). Conditions (i)–(ii)
involve only \(W\). Disks and ellipses fail (ii), since their
eigenfunctions are entire with incoming density \(\cos(n\theta)\) or a
Mathieu function, never a Dirac mass. A generic analytic \(W\) presumably
fails (i).

**Test to build:** for a family of analytic domains \(W\) (for example
\(|z|=1+\epsilon\,\Re z^m\)), compute the eigenfunction at \(k^2\). Expand its
continuation on circles beyond \(W\) (radial ODE coefficients
\(\alpha_n J_n+\beta_nY_n\)) and measure how close the incoming
coefficients are to those of a plane wave. Showing that (ii) is
impossible for every \(W\) would settle the disjoint-pocket case of
Schiffer's problem in 2D. Pockets attached to \(D\) need the same
argument applied to a discrepancy component that touches \(\partial D\).

## Experiment 41: the lossless barrier (item 4), exact vs approximate

**Approximate pockets: done.** In `resonant_pocket.py`, a radial ring
\(q=4\) on \(a<r<a+L\) (with \(k=1\), bounded, \(q\ge0\), lossless) is tuned
to the \(n=0\) cavity resonance. Inside, the field is close to a multiple
of \(J_0\), which vanishes on \(r=j_{0,1}\). The mode matching is exact
(Bessel / modified Bessel); only the resonance tuning is floating point.

| \(L\) | resonant \(a\) | \(\lvert A_0\rvert\) | max over \(n>0\) of \(\lvert A_n\rvert\) | \(R\) |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 4.92689 | 2.63 | 0.95 | 0.21 |
| 1.0 | 4.98296 | 6.45 | 0.76 | 6.9e-3 |
| 2.0 | 4.99583 | 36.7 | 0.55 | 6.4e-6 |
| 3.0 | 4.99625 | 207 | 0.38 | 6.1e-9 |

For comparison, \(R=1\) for the plane wave alone. So \(R\to0\)
exponentially in \(L\) with \(0\le q\le4\). By Cioranescu–Murat
homogenization (not carried out here), soft clouds then give obstacles
of bounded size whose pocket residual is as small as we like. Hence **no
proof of one-wave uniqueness can rest on a lower bound for the pocket
residual uniform in \((k,\text{diameter})\)**. A much simpler obstacle
version is probably a nearly closed soft ring with a narrow slit,
resonant at \(k\). It is not computed here.

**Exact pocket: not achieved.** Two rigorous constraints shape any exact
construction.

1. *Decoupling lemma.* For real \(q\), \(\Re u\) and \(\Im u\) solve the same
   real equation \(\Delta v+(k^2-q)v=0\). Suppose \(u|_W\) is real up to a
   constant phase (always the case for a simple eigenvalue). Unique
   continuation for \(\Delta+V\) with \(V\in L^\infty\) in the plane then
   makes \(u\) real up to that phase everywhere, contradicting
   \(u=e^{ikx\cdot d}+\)(radiating). So an exact pocket needs a **multiple**
   eigenvalue with \(\Re u|_W\) and \(\Im u|_W\) independent, for example
   \(J_1(r)(\alpha e^{i\theta}+\beta e^{-i\theta})\) with
   \(\lvert\alpha\rvert\ne\lvert\beta\rvert\). The resonant pockets above,
   with \(A_0\) dominant, are therefore of the one kind that can never be
   exact. Radial \(q\) is excluded independently by Bourget.
2. *Enclosure.* If \(\operatorname{supp}q\) does not separate \(W\) from
   infinity, \(u|_W\) continues to infinity outside the support. This is
   exactly lead 7, so it is no easier than the obstacle problem. The
   medium must surround the pocket. On the surrounding ring, the
   lossless fields without zeros are exactly \(u=\rho e^{i\chi}\) with
   \(\operatorname{div}(\rho^2\nabla\chi)=0\). Here \(\rho>0\) is free and
   \(q=k^2-|\nabla\chi|^2+\Delta\rho/\rho\). An exact design must:
   * match the vortex winding of the pocket field (\(\pm1\)) across the
     ring, which needs either a zero of \(u\) inside the ring, placed in a
     locally Helmholtz patch, or an exterior vortex of the outgoing field;
   * transport \(\rho^2\) along the gradient lines of \(\chi\), with one
     compatibility condition per line, and match Cauchy data on both
     boundary circles;
   * keep \(q\ge0\).

   I checked that natural closed-form families fail. The family
   \(u=f(\operatorname{Im}G)e^{i\operatorname{Re}G}\) with \(G\) analytic is
   automatically lossless, but forces \(f\equiv1\) globally once \(q\) has
   compact support. Conformal transplantation gives
   \(q=k^2(1-|F'|^2)\), which cannot be compactly supported and
   nonnegative unless \(F\) is rigid.

**Assessment.** The exact barrier is a genuine construction problem in
the same family as constructing non-scattering penetrable media for a
single plane wave, which is open in the literature as far as I know.

## Follow-up: can a differential symmetry couple the pocket to infinity?

A [boundary trace calculation](quadratic-wall-symmetries.md) excludes solid
ellipsoids and full confocal ellipsoidal shells as pockets in every dimension,
including attachment, without continuing through the focal set. It also
explains why picking an order-two symmetry to fit an unknown planar pocket
does not furnish a general proof: no nontrivial real such symmetry can take
the one physical field to another Dirichlet field on the whole smooth pocket.
The weaker integral tests all admit analytic collar data on every positively
curved analytic oval. Those data need not have the prescribed incoming wave
or even extend across the interior.
