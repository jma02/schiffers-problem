# Distinct circular soft walls crossing at sixty degrees distinguish a single traveling wave

At any fixed positive frequency, suppose two candidate planar sound-soft obstacles have real circular boundary arcs crossing transversely at an acute angle of \(\pi/3\) (equivalently the complementary angle is \(2\pi/3\)). If the local common exterior sector is in the unbounded common exterior, their fields for a single prescribed traveling plane wave cannot agree. The radii may be equal and the other boundary components arbitrary. This adds all genuine circular crossings of denominator three to [the orthogonal test](orthogonal-crossings.md). It excludes disk-array coincidences with even one such exposed crossing, including cases where a crescent overlaps other array members elsewhere.

## 1. Reduce the only potentially compatible orientation by symmetry

Equal far fields give equality in the unbounded common exterior. The analytic continuation of the first physical total field across its regular real-analytic true circle arc then has zero trace also on the second arc, by the open common sector. Both traces hold as analytic germs on both sides of their crossing. Translate its crossing to zero and send the other intersection of the supporting circles to infinity by a Möbius chart. Its inverse has the form \(F(w)=p+Aw/(1-bw)\), with \(A,b\ne0\), and we take the two unoriented tangent lines as rays \(0,\pi/3\). The transformed Helmholtz germ satisfies \(\Delta U+k^2|A|^2|1-bw|^{-4}U=0\) on these straight rays. Write a nonzero real projection's order as \(n\in3\mathbb N\) from the leading harmonic polynomial and the two zeros.

The first degree-\(n+3\) compatibility condition on exactly straight rays is \(\Im(be^{i\pi/3})=-\Im b\). For example the degree-\(n+1\) term is zero; at \(n+3\) the only inhomogeneous forcing is \(-4k^2|A|^2\Re(be^{i\theta})\sin(n\theta)\), whose particular solution on a ray \(\gamma=0,\pi/3\) has value \(-k^2|A|^2 n\cos(n\gamma)\Im(be^{i\gamma})/[4(n+1)(n+2)]\). Eliminating the free homogeneous cosine gives the condition. This is also [the first lens test](planar-lenses.md), with zero angular deformation at every order in this Möbius chart. It forces \(\arg b=-\pi/6\pmod\pi\). Rotate and rescale the chart (reversing both rays if needed) to take \(w\leftarrow bw\), with the two rays at \(\theta=\pm\beta\), \(\beta=\pi/6\), and potential

\[
    V=t|1-w|^{-4},\qquad t=k^2|A/b|^2>0.
\]

The reflection \(w\mapsto\bar w\) preserves this equation and interchanges the two rays. The leading harmonic polynomial of any real solution has a definite parity under this reflection. Project that solution to the corresponding even or odd part. Its two traces still vanish, and its leading order and coefficient are preserved. Hence one can test each possible \(n\) in its forced parity class. Importantly the two real components of the *physical* plane-wave total field are independent: a linear relation on the germ continues to the physical connected exterior and contradicts the phases of the traveling plane wave at infinity. The two-dimensional real span contains fields of distinct orders, since the leading harmonic space at each \(n\) is one dimensional. Parity projection may be carried out separately on each one.

## 2. The next resonance fixes the order uniquely

At degree \(n+j\) use the real angular basis \(T_l(\theta)=\sin((n+l)\theta-n\beta)\). Because \(n\beta\) is an integer multiple of \(\pi/2\), all basis elements have the required common parity. They have upper-ray values \(T_l(\beta)=\sin(l\beta)\), independent of \(n\). Multiplication by \(2\cos(h\theta)\) sends a basis vector to its two shifts by \(\pm h\). The normalized initial coefficient at \(j=0,l=0\) is one. A forcing coefficient at offset \(l\) is divided by \((j-l)(2n+j+l)\) for a particular solution. For \(1\le j\le5\) an additional homogeneous coefficient at offset \(j\) cancels the upper boundary value since \(\sin(j\beta)\ne0\). The lower zero then follows from parity. At \(j=6\) this homogeneous coefficient drops out of that trace and the forcing supplies a compatibility condition. The basis remains usable even if two explicitly written frequencies coincide up to sign for small \(n\): linearity of the polar differential operator and the shift identities applies before like terms are collected.

Write \(c_{j,l}\) for the complete row after cancellation. The entries used in the \(j=6\) upper-ray equation are

\[
\begin{aligned}
c_{2,0}&=-t/[4(n+1)],\\
c_{3,1}&=-t/[2(n+2)],& c_{3,-1}&=-t/[4(n+1)],&
c_{3,3}&=tn/[8(n+1)(n+2)],\\
c_{4,2}&=-3t/[4(n+3)],&c_{4,-2}&=-t/[4(n+1)],&
c_{4,4}&=tn/[2(n+1)(n+3)].
\end{aligned}
\]

Indeed the angular potential rows divided by \(t\) at degrees 0, 1, 2, and 4 are respectively \(1\), \(4\cos\theta\), \(4+6\cos(2\theta)\), and \(9+16\cos(2\theta)+10\cos(4\theta)\). Degree 3 multiplies the vanishing degree-\(n+1\) coefficient in the last equation. Forcing at relative degree six, after the minus sign of the potential, has its relevant entries

\[
\begin{aligned}
a_{4}&=-5t-2tc_{3,3}-tc_{4,4},&a_{-4}&=-5t,\\
a_{2}&=-8t-3tc_{2,0}-2t(c_{3,1}+c_{3,3})-tc_{4,2},&
a_{-2}&=-8t-3tc_{2,0}-2tc_{3,-1}-tc_{4,-2}.
\end{aligned}
\]

Since \(\sin(2\beta)=\sin(4\beta)\ne0\), the upper-ray obstruction after dividing by this sine is exactly

\[
 \frac{a_4}{4(n+5)}-\frac{a_{-4}}{20(n+1)}+
 \frac{a_2}{8(n+4)}-\frac{a_{-2}}{16(n+2)}
 =\frac{t n(n+3)\{t-6(n^2+6n+7)\}}
 {4\prod_{h=1}^5(n+h)}.
\]

Thus a nonzero real germ in the previously surviving geometry must have \(t=6(n^2+6n+7)\). This is strictly increasing for positive \(n\). At a fixed \(t\) the space of all real analytic two-circle Dirichlet germs therefore has dimension at most one: two independent solutions would, by leading-order cancellation, produce two different positive orders. This contradicts the two real projections required by the traveling wave. The formula is a *necessary* local condition for a real germ; it does not construct one at an exceptional value.

**What worked.** The pole-bisector reflection in the geometry surviving at relative degree three moves the next parity-preserving resonance to relative degree six. The geometric wave parameter then selects at most one order. **Where it stops.** This proof does not rule out a single real analytic germ at the listed discrete parameters, unexposed crossings, other oblique rational angles, or nested obstacles without an exposed intersection.
