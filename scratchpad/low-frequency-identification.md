# One prescribed hard wave at low frequency identifies every obstacle without an analytic patch

**Theorem.** Let \(N\in\{2,3\}\). Let \(D\subset\mathbb R^N\) be an
admissible sound-hard obstacle whose boundary contains **no relatively
open real-analytic patch**. Then there is \(k_0(D)>0\) such that for
**every** \(0<k<k_0(D)\) and **every** incident direction \(d\), the
single far field \(u_\infty(\cdot,d)\) determines \(D\) among all
admissible sound-hard obstacles. The rival can have any size, position
or topology, and its boundary may be analytic.

This is a fixed-reference, deterministic statement, not a residual or
almost-every one. The class is explicit, for example every \(C^2\)
boundary that is nowhere \(C^3\), or that has a dense set of
nonanalytic points. Contrast:

* [Experiment 30](single-hard-generic.md) covers *every* \(k\) but only
  a residual set of references, with no explicit membership test.
* [Exposed patches](exposed-patch.md) need **both** obstacles to have no
  analytic patch.
* [Outer recovery](outer-recovery.md) and [hard components](hard-components.md)
  reach this conclusion only with \(N\) generic waves.

The frequency threshold depends on \(D\). This is **not** a uniform
small-\(k\) theorem on the class, because \(C_D\) below is not bounded
over it.

## Proof: two containments from two existing notes

1. **\(D\subset D'\) for every rival, at every \(k\) and \(d\).** This is
   the orientation argument of [experiment 19](prescribed-generic.md). If
   \(D\not\subset D'\), then part of \(\partial D\) is exposed in the
   unbounded exterior of \(D'\). By the [exposed-patch argument](exposed-patch.md),
   at equal data that exposed piece contains an analytic subpatch. In
   \(N=3\) that argument needs \(N-2=1\) incidence, so one wave suffices.
2. **\(D'\subset\overline D\) at small \(k\), every \(d\).** In 3D this is
   [low-frequency.md](low-frequency.md). The 2D case is proved below.

Hence \(D\subset D'\subset\overline D\). A \(C^2\) open set satisfies
\(\operatorname{int}\overline{D}=D\), so \(D'=D\).

## The planar low-frequency estimate

Take \(\overline D\subset B_b(0)\) and
\(\Phi_k(x,y)=\tfrac i4H^{(1)}_0(k|x-y|)\). For \(t\le1\),
\[
 \Phi_k=-\tfrac1{2\pi}\ln|x-y|+c_k+\rho_k(|x-y|),\qquad
 c_k=\tfrac i4-\tfrac1{2\pi}\bigl(\ln\tfrac k2+\gamma\bigr),
\]
with \(|\rho_k(r)|\le Ck^2r^2(1+|\ln kr|)\) and
\(|\rho_k'(r)|\le Ck^2r(1+|\ln kr|)\). The constant \(c_k\sim\ln k\) is
the only 2D difficulty, and it multiplies only the **mean** of the density.

* **Operators.** \(\partial^+_\nu S_k=-\tfrac12I+K_k'\). The normal
  derivative kills \(c_k\), so \(\|K'_k-K'_0\|_{C\to C}=O(k^2|\ln k|)\).
  \(K'_0\) is compact on a \(C^2\) curve (bounded kernel).
* **\(-\tfrac12+K'_0\) is invertible.** Let \(\varphi\) be a null density
  and \(v=S_0\varphi\). Then \(v\) is harmonic outside with
  \(\partial^+_\nu v=0\), and
  \(v=-\tfrac1{2\pi}(\int\varphi)\ln|x|+O(|x|^{-1})\). The flux of \(v\)
  through \(\partial D\) is zero, while through a large circle it equals
  \(-\int\varphi\), so \(\int\varphi=0\). Then
  \(\nabla v=O(|x|^{-2})\), and Green's identity gives \(v\equiv0\)
  outside. By continuity and interior Dirichlet uniqueness \(v\equiv0\)
  inside, and the jump relation gives \(\varphi=0\). Fredholm completes
  the argument.
* **The density.** With \(g=-\partial_\nu e^{ikx\cdot d}\), \(\|g\|_\infty\le k\),
  solve \(\varphi=(-\tfrac12+K'_k)^{-1}g\). Then \(\|\varphi\|_\infty\le C_Dk\)
  for \(k<k_1(D)\). Gauss gives \(\int_{\partial D}\partial_{\nu_x}\Phi_0(x,y)\,ds_x=-\tfrac12\)
  for \(y\in\partial D\), so \(\int(-\tfrac12+K'_0)\varphi=-\int\varphi\). Also
  \(\int g=-\int_D\Delta e^{ikx\cdot d}=k^2\int_De^{ikx\cdot d}\). Hence
  \[
     \Bigl|\int_{\partial D}\varphi\Bigr|\le k^2|D|+Ck^3|\ln k| .
  \]
* **The scattered field \(s=S_k\varphi\) on \(E_D\).**
  For \(|x|\ge1/(2k)\) we have \(k|x-y|\ge1/4\), so \(|\Phi_k|\le C\) and
  \(|s|\le C\|\varphi\|_1\). For smaller \(|x|\), write \(s\) as
  \(-\tfrac1{2\pi}\ln|x|\int\varphi\), plus
  \(-\tfrac1{2\pi}\int\ln(|x-y|/|x|)\varphi\), plus
  \(c_k\int\varphi+\int\rho_k\varphi\). The first and third terms are
  \(O(k^2|\ln k|)\). The second is \(O(k)\): for \(|x|\ge2b\) its
  logarithm is at most \(1\) in modulus, and closer in use
  \(\sup_x\int_{\partial D}|\ln|x-y||\,ds_y<\infty\). The last is
  \(O(\|\varphi\|_1)\). Altogether
  \[
     \sup_{E_D}|s|\le C_Dk,\qquad
     \sup_{|x|\ge1/k}|\nabla s|\le Ck\,\|\varphi\|_1\le C_Dk^2 ,
  \]
  using \(\nabla\Phi_k=-\tfrac i4kH_1^{(1)}(k|x-y|)\nabla|x-y|\) with
  \(k|x-y|\ge1/2\) there.

**Containment.** These are exactly the two bounds used in
[low-frequency.md](low-frequency.md). The tilted supporting lines
\(e=\pm d\) of [hard-support.md](hard-support.md) (dimension-free) put
every rival in the slab \(|kx\cdot d|\le1\). There
\(\Re u\ge\cos1-C_Dk>0\) on \(E_D\). A protruding rival would create a
bounded comparison component in \(E_D\) on which \(\int u=0\), by testing
the Neumann problem with \(1\). This is impossible, so \(D'\subset\overline D\).
Consistency check: for the disk, `disk_equator_probe.py` gives
\(C_{\rm out}/ka\approx1.1\) at \(ka=0.05,0.1\), so the \(O(k)\) rate is
attained. That is floating point, not part of the proof.

## Beyond "no analytic patch": the one-wave seeding reduction in 2D

If \(\partial D\) has analytic arcs, step 1 fails, but step 2 still holds.
Then in 2D one wave reduces uniqueness to a **seeding** problem. Let
\(Z=\{p\in\partial D:\partial_su(p)=0\}\) be the zeros of the *complex*
tangential derivative. On \(\partial D\setminus Z\) some real combination
of \(\nabla\Re u,\nabla\Im u\) is a nonzero tangent field. This is the
\(N=2\) case of the spanning condition in [hard-components.md](hard-components.md)
§2, which there needs \(N\) waves but on a curve needs only one. Its flows
preserve every compatible hard wall. So the contact set
\(\partial D\cap\partial D'\) is relatively open and closed in
\(\partial D\setminus Z\). Hence:

> In 2D, if \(u\) satisfies step 2 (for example at small \(k\)) and every
> component of \(\partial D\setminus Z\) contains a point lying on the
> boundary of every inward rival (a *seed*), then one wave identifies
> \(D\) among hard obstacles.

Seeds come from two sources:

* **Nonanalytic points.** For a conull residual set of \(d\), every
  nonanalytic boundary point is one, by [incidence-continuation.md](incidence-continuation.md).
* **Blow-up paths.** These are endpoints of control paths inside \(D\)
  that run into a singularity of the continued field, as in the
  [disk](disk-equator.md) and [ball](hard-sphere-equator.md) proofs.

\(Z\) is a genuine obstruction. For the disk, \(u\) is even in \(\theta\),
so \(Z\) consists of exactly the two poles, and each semicircle needed
its own seed. That is why the disk proof uses both ends of the
perpendicular segment. For reflection-symmetric obstacles with \(d\)
along the axis, \(Z\) always contains the axis points. Generically one
expects \(Z=\emptyset\), since vanishing of a complex function is two real
conditions on a curve. In that case one nonanalytic point per component
suffices at low frequency, for instance an analytic curve with a single
\(C^\infty\) flat bump. The dimension count in hard-components §1 gives
only \(\dim_HZ\le0\) for almost every \(d\). That does not exclude a
finite \(Z\) that cuts a component into several arcs, and proving
\(Z=\emptyset\) for a given shape needs a computation.

## What worked and what failed

**Worked:** two one-sided results already in the notes (orientation from
non-analyticity, and outer containment at low frequency) combine into
two-sided uniqueness for a whole explicit class, with a single
prescribed wave. The planar estimate needed only the observation that
the \(\ln k\) constant multiplies the \(O(k^2)\) density mean.

**What failed / limits:** \(k_0(D)\) is not uniform over the class, so
this is not small-\(k\) uniqueness for "rough obstacles of diameter
\(\le b\)". A rival depending on \(k\) is allowed only because \(D\) is
fixed first. A globally analytic reference (an ellipse, say) gets
nothing from step 1. For it the seeding reduction needs blow-up seeds on
every arc of \(\partial D\setminus Z\), which we have only for disks and
balls. In 3D the seeding reduction fails: a single wave gives two real
tangent fields on a surface, which can lose rank on curves that
separate it.
