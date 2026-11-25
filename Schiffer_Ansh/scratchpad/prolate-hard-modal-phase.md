# Two one-wave receivers determine a confocal prolate radius and its boundary condition

Fix the true focal segment in three dimensions and prescribe \(k>0,d\). Two angular spheroidal coefficients of the measured column determine the radius of a single confocal prolate spheroid **and whether its boundary is sound-soft or sound-hard**, over all semimajor axes larger than the focal half-distance. Each individual receiver admits infinitely many aliases as the radius grows. At \(kf=1,d_z=1/2\), the physical \((n,m)=(1,1)\) hard coefficient separates \(ka=4\) from \(ka=5\) by more than \(1/(3k)\). The proof combines the [soft radial modulus calculation](prolate-two-mode-radius.md) with an exact count of the zeros of the radial shell field. A separate five-mode argument for known hard walls appears at the end.

Retain \(c=kf,\ z=ka,\ p=z^2-c^2\), and the conventions of the [soft note](prolate-two-mode-radius.md). For a radial outgoing solution write \(R=R_{nm}^{(3)}(z/c)\) and \(H=|\sqrt pR|^2\). A known nonzero incident angular coefficient gives the physical hard eigenphase
\[
 E^H_{nm}=1-\frac{2kF_{nm}}{4\pi i\overline{\Phi_{nm}(d)}}=-\frac{\bar R'}{R'}.
\]
Here and below a prime denotes \(z\)-differentiation. The Neumann condition on a level is \(R'=0\) for the total radial solution. The outgoing \(R,R'\) never vanish by the Wronskian. The separated projection formula is the Neumann version of the [physical plane-wave expansion](https://users.umiacs.umd.edu/~ramanid/pubs/Adelman_Gumerov_Duraiswami_JASA_2014.pdf).

## 1. Why simultaneous hard returns require a relative phase span of at least \(\pi\)

Put \(\phi_j=\arg R_j,\ D_j=\arg R'_j\) for the two channels, with lifts chosen so \(\delta_j=D_j-\phi_j\in(0,\pi)\). This is possible globally since \(\Im(R'_j/R_j)=1/H_j>0\). If one eigenphase returns between \(z_1<z_2\), then \(D_j(z_2)-D_j(z_1)=s_j\pi\) for an integer \(s_j\). The nonzero real solution
\[
 y_j(z)=\Im\!\left[e^{-iD_j(z_1)}R_j(z)\right]
\]
has Neumann conditions at both ends. Since \(\phi_j'=1/H_j>0\) and
\(\phi_j(z_i)=D_j(z_i)-\delta_j(z_i)\), its internal zeros are precisely the \(s_j\) intermediate phase levels \(D_j(z_1)+\ell\pi\). This gives \(s_j\ge0\), even if \(D_j\) itself turns within this interval.

The shell problem is the ordinary one-dimensional self-adjoint Neumann equation
\[
 -(p y')'+(m_j^2 c^2/p-z^2)y=-\lambda_j y .
\]
Its eigenfunction with \(s_j\) interior zeros has index \(s_j+1\). Choose \(m_{\rm high}\ge m_{\rm low}\) and \(\lambda_{\rm high}>\lambda_{\rm low}\). The high-order Sturm operator is greater than or equal to the low one by its quadratic form, whereas its proposed eigenvalue \(-\lambda_{\rm high}\) is strictly smaller. The two indices cannot agree if both channels return. Hence \(G_H=D_{\rm low}-D_{\rm high}\) must change by a **nonzero integer multiple of \(\pi\)** between any pair of putative matching radii. It suffices to place the true global \(G_H\) in an open interval of length \(\pi\).

## 2. Nonaxial incidence, including transverse incidence

Choose two angular *ground* modes with \((n,m)=(M,M),(M+1,M+1)\) and \(M\) large enough that \(M(M+1)\ge c^2,\ 2(M+1)>c^2,\ M\ge1\). Both are excited for every nonaxial incident direction, since their polar angular factors have no interior zeros. Both coefficients in the Laplace density
\[
 v_j=(\lambda_j-c^2)w_c+(m_j^2-1)c^2(w_c*w_c),\qquad w_c(s)=\sinh(cs)/c
\]
are ordered and nonnegative, with the first coefficient strictly increasing between modes by min–max. The positive Volterra representation (4) of the soft note then shows that \(H_{\rm high}-H_{\rm low}\) is strictly positive and completely monotone. Its Laplace density is nonnegative and positive for \(s>0\), so the difference of its negatives of derivatives is strictly positive as well.

The soft phase gap \(G=\phi_{\rm low}-\phi_{\rm high}\) has a lift with \(0<G<\pi/2\) at every finite \(z>c\). Indeed it increases strictly by the modulus ordering. Both outgoing phases have the same endpoint value modulo \(\pi\), and their infinity values differ by \(\pi/2\) modulo \(\pi\) from their adjacent *total degrees*. The homotopy to \(c=0\) in §3 of the soft note fixes the total increase to exactly \(\pi/2\); its proof required monotone ordering of the two densities along the homotopy, which holds here for the two different \(m\)'s. A relative lift starting at zero is available because the separate arguments may be shifted by multiples of \(\pi\) without changing any measured eigenphase or node count.

Write \(g=z/p\). From the logarithmic derivative of \(R=u/\sqrt p\),
\[
 \frac{R'}{R}=\frac{-X+i}{H},\qquad X=gH-\tfrac12H',\qquad
 \delta=\frac\pi2+\arctan X .
\]
The separate positive Laplace representations and their ordered difference give \(0<X_{\rm low}<X_{\rm high}\). Hence \(0<\delta_{\rm high}-\delta_{\rm low}<\pi/2\). This places \(G_H=G+\delta_{\rm low}-\delta_{\rm high}\) strictly between \(-\pi/2\) and \(\pi/2\), and §1 excludes a double Neumann return. The same two consecutive ground modes also simplify the soft selection on the equator by supplying a half-turn ratio.

## 3. Exactly axial incidence

Use the two large consecutive degrees \(n=N,N+1\), both with \(m=0\), in the [all-focal axial soft comparison](prolate-two-axial-modes-all-focal-parameters.md). Its compact-core radius is \(b=100(1+c)\). The following estimates are properties of the *normalized outgoing radial solutions*, independent of the physical boundary type.

* On \(z\ge b\), \(H_{\rm high}>H_{\rm low}\ge1/2\) and the soft phase gap \(G\) is increasing to \(\pi/2\). On \(c<z\le b\), continuous soft lifts have \(|G|\le\epsilon_N\), with \(\epsilon_N=O(e^{-\gamma N\log N})\). On \(z\ge N/2\), \(G>0\).
* In the signed Laplace integral for \(H\), the density and its high-minus-low difference are positive through \(T_N=N^2/[2(1+c)]\). Through this interval they are bounded below by \(2v_n/(s^2+4)\) and \(2(\lambda_{\rm high}-\lambda_{\rm low})w_c/(s^2+4)\), respectively. Near \(s=0\) the first lower bound is at least a fixed positive multiple of \(N^2s\), uniformly for \(s\le1/b\).
* The same tail estimate proves \(-H'_{\rm high}>-H'_{\rm low}>0\) on \(z\ge b\). Indeed insert an extra factor \(s\) in the Laplace integrals. For \(s\ge T_N\) the factor \(s e^{-(z-b/2)s}\) is decreasing, and the positive-majorant argument in the axial proof bounds the absolute derivative tail by \(T_N e^{-zT_N/4}\). The signed difference costs at most twice that. On \(0<s<1/z\) the corresponding positive integrals dominate fixed multiples of \(N^2/z^3\) and \((\lambda_{\rm high}-\lambda_{\rm low})/z^3\), respectively. These dominate the tails uniformly.

Thus \(X_{\rm high}>X_{\rm low}\ge 1/(2z)\) on the tail. On \(b\le z\le N/2\) we have \(G\ge-\epsilon_N\), while \(\arctan X_{\rm low}\ge\arctan(1/N)>\epsilon_N\). On \(z\ge N/2\) we have \(G>0\). Using \(G<\pi/2\) throughout this tail gives \(-\pi/2<G_H<\pi/2\) there.

On the core, use \(S=|R|^2=H/p\). The exact radial equation gives
\[
 (p S')'=2p|R'|^2+2(\lambda_n-z^2)S>0,\qquad -pS'/2=X .
\]
The last equality uses \(p'=2z\). Thus \(X(z)\ge X(b)\ge 1/(2b)\) for all \(c<z\le b\). In particular both \(\arctan X\) lie in \([\arctan(1/(2b)),\pi/2)\), so their difference is smaller in modulus than \(\pi/2-\arctan(1/(2b))\). Taking \(N\) large enough also to satisfy \(\epsilon_N<\arctan(1/(2b))\) yields \(-\pi/2<G_H<\pi/2\) on the entire core in the very same lifts. The nodal-index argument now applies globally. Both \(m=0\) receiver couplings are nonzero at the incident pole.

## 4. The same two receivers distinguish soft and hard walls

Suppose the soft radius \(z_D\) and the hard radius \(z_N\) have matching readings in both channels. The same physical conversion from measured \(F\) to eigenphase \(E\) is used for either type. Thus
\[
  D_j(z_N)-\phi_j(z_D)=\ell_j\pi,\qquad
 (\ell_{\rm low}-\ell_{\rm high})\pi=G_H(z_N)-G(z_D).
\]
Use common phase lifts for each channel, as above. In the nonaxial case \(0<G<\pi/2\) everywhere. In the axial case \(-\epsilon_N<G<\pi/2\) everywhere for sufficiently large \(N\), and \(\epsilon_N<\pi/2\). Combined with \(-\pi/2<G_H<\pi/2\), this forces \(\ell_{\rm low}=\ell_{\rm high}\). At the same radius a match in even one channel would contradict \(\delta_j\in(0,\pi)\). Otherwise the real solution \(\Im[e^{-i\phi_j(z_D)}R_j]\) satisfies the same mixed Dirichlet/Neumann endpoint conditions in the two modes. Its zeros occur exactly at \(\phi_j(z_D)+s\pi\). If \(z_D<z_N\), its number of interior zeros is \(\ell_j-1\). If \(z_N<z_D\), that number is \(-\ell_j\). Both counts follow by \(\phi'_j>0\) and \(\phi_j(z_N)=\phi_j(z_D)+\ell_j\pi-\delta_j(z_N)\). Equal integers would give equal mixed-boundary Sturm indices, again impossible by the comparison in §1. Together with the separate soft and hard comparisons, this proves both radius and type recovery.

## 5. A physical hard-wall margin

At \(c=1,m=n=1,d_z=1/2\), the normalized physical angular coupling exceeds \(1/6\) by the angular calculation in §4 of the soft note. Set \(B=1-(\lambda-c^2)/p-m^2c^2/p^2\), and \(D=p|R'|^2=|u'-gu|^2\). The radial equation gives \((\arg R')'=B/D\). Algebra in the equation for \(u\) gives
\[
 D=BH+\tfrac12H''-(gH)'.
\]
On \(4\le z\le5\), \(B\ge1-2/15-1/225=194/225>0\). The complete monotonicity of \(H\) and \(g>0,\ g'<0\) give \(D\ge BH\ge B\). Also \(V\le2/(z^2-1)\); the elementary outgoing Jost integral and its differentiated form give \(|u|,|u'|\le\exp(\int_z^\infty V)\le5/3\). Thus \(D\le(1+4/15)^2(5/3)^2=361/81\). The hard phase increment from 4 to 5 belongs to \([194\cdot81/(225\cdot361),1]\). Hence in this one mode
\[
 |F_{11}^{H}(5)-F_{11}^{H}(4)|
 \ge \frac{2\pi}{3k}\sin\!\left(\frac{194\cdot81}{225\cdot361}\right)>\frac1{3k}.
\]

**What worked.** Although individual hard radial phases can move backward, an exact return counts a Sturm nodal index. The two ordered angular potentials require different indices, which the globally bounded relative phase forbids.

**What failed.** The strictly increasing soft ratio cannot simply be differentiated to obtain a monotone hard ratio. The two complex measurements are used together. The focal geometry is prescribed; the uniform boundary type on the spheroid can be unknown.

## An alternative five-mode proof

### Two receivers distinguish all sufficiently large radii

Select any two excited modes at fixed azimuthal order and different degrees. At axial incidence use \((n,m)=(0,0),(1,0)\). Away from the axis use \((1,1),(2,1)\) when \(d_z\ne0\) or \((1,1),(3,1)\) on the equator. The angular nodal-count arguments in the soft note give nonzero input factors. For each selected mode the signed version of its physical \(H\)-Volterra formula gives
\[
 H=1+\frac{\lambda-c^2}{2z^2}+O(z^{-4}).
\]
Each differentiated remainder gains the corresponding inverse powers by differentiating its Laplace integral. With \(\phi=\arg R\) continuous, \(\phi'=1/H\) and
\[
 \frac{R'}R=\frac{H'}{2H}-\frac{z}{z^2-c^2}+\frac{i}{H}.
\tag{1}
\]
Hence \(\arg(R'/R)=\pi/2+1/z+O(z^{-3})\) with differentiated remainder at infinity. In the difference between the two hard phases \(\arg R'_{\rm low}-\arg R'_{\rm high}\) the leading correction \(-1/z^2\) to the derivative of each soft phase cancels. The remaining difference derivative is \((\lambda_{\rm high}-\lambda_{\rm low})/(2z^2)+O(z^{-4})>0\) eventually. Choose a fixed \(Z\) so the sign is positive and the total remaining integral is below \(\pi\). The ratio of these two measured hard eigenphases is injective for \(z\ge Z\).

### Two opposite-parity modes distinguish the bounded core from infinity

For nonaxial incidence, take \(m=n\) and \(m=n+1\) in their respective ground angular modes, for a large \(n\). Both are nonzero at any \(|d_z|<1\). They have opposite **total-degree** parity, which determines their relative outgoing phase at infinity. Both have \(m\ge1\), \(m(m+1)>c^2\), so the positive representation in (4) of the soft note applies. On \(c<z\le Z\),
\[
 H\ge 1+\frac{\lambda-c^2}{2Z^2+3},\qquad H'\le0 .
\]
The lower bound follows by keeping the first Volterra term and applying the weighted Cauchy–Schwarz estimate from the soft note to \(v\ge(\lambda-c^2)s\). Thus \(\phi(z)\) varies by \(O_Z(n^{-2})\) from its endpoint, where it is \(\pi/2\) modulo \(\pi\). In (1) the real part is negative of magnitude at least \(z/p\ge1/z\), and the imaginary part is \(1/H\). Consequently \(|\arg(R'/R)-\pi|\le z/H=O_Z(n^{-2})\). Both hard eigenphases converge to \(1\) uniformly on the core.

At axial incidence take instead adjacent large degrees of order \(m=0\). The physical far patterns have uniformly bounded \(L^2\) norms throughout \(c<z\le Z\). On every closed parameter interval away from \(c\) this is continuity of scattering on smooth boundary deformations. Near \(c\), the convex solid collapses onto a bounded line segment and its surface area tends to zero. The fixed-frequency convex Neumann compactness and trace estimate for collapse onto a polar carrier bounds the scattered field in a fixed free collar and hence the far amplitudes uniformly there. See the [thin convex hard-carrier proof, §§1–3](thin-convex-hard-carriers.md). The lower growth \(|\Phi_{n0}(\pm1)|\asymp\sqrt n\) from §5 of the soft note then implies \(\sup_{c<z\le Z}|E^H_{n0}-1|\to0\).

In either incidence case choose the two high modes with each \(|E^H-1|<1/4\) on the core, making their ratio within \(1/2\) of \(1\). Their hard ratio tends to \(-1\) at infinity since their total degrees have opposite parity. Choose \(Z'>Z\) so this ratio lies within \(1/2\) of \(-1\) throughout \(z\ge Z'\).

### One additional receiver covers the middle

Choose a high degree \(b\) with \(b(b+1)>(Z')^2\), with \(m=0\) in the axial case or \(m=b\) otherwise, ensuring excitation. If its hard readings at two different levels \(c<z_1<z_2\le Z'\) agree, the cross determinant of the derivatives of the real radial solutions vanishes. A nonzero real radial solution would have homogeneous Neumann conditions at both ends. Multiplying the radial equation by that solution eliminates the boundary contribution and gives
\[
 0=\int_{\xi_1}^{\xi_2}
 (\xi^2-1)|R'_\xi|^2+
 [\lambda_b +m^2/(\xi^2-1)-c^2\xi^2]|R|^2\,d\xi,
\]
which is impossible. Every two radii are both in the large-radius regime, both in the last bounded regime, or on opposite sides of the compact-core/tail gap. This gives the asserted finite count for the unbounded family.

**What worked.** Differentiation changes the radial phase by a universal far-tail term. A positive modulus estimate on the bounded core still applies to the angular ground modes when the data contain a nonzero azimuthal component. Together with a one-mode Neumann barrier these estimates remove all radius aliases.

**What failed.** An individual derivative phase need not be monotone globally. In fact its derivative has the sign of \(c^2\xi^2-\lambda-m^2/(\xi^2-1)\) by the original radial equation and Wronskian. At high order this is negative near the focal endpoint and positive in the far radial tail. This five-mode proof uses more measurements than the nodal-index proof.
