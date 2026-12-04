# Can two similar soft walls have proportional native pressures?

Let \(K_1,K_2\) be nonempty bounded planar sound-soft solids, with \(C^3\) boundaries and connected exteriors. The incident wave is \(I=e^{ikd\cdot x}\), and the two native far fields for this one incidence coincide. Use
\[
 U=I+r^{-1/2}e^{ikr}F(\omega)+O(r^{-3/2}),\quad
 q=\partial_\nu U,\qquad \gamma=e^{i\pi/4}/\sqrt{8\pi k}.
\]
Normals point out of the solids. An unknown rival can have a different pressure even though it produces the identical column \(F\).

**Result.** Suppose \(K_2=T K_1\), where \(T x=sOx+b\), \(s>0\), \(O\in O(2)\). If \(q_2(Tx)=c q_1(x)\) or \(c\overline{q_1(x)}\) on the whole wall with one complex constant \(c\), then \(s=1\) and \(|c|=1\). In particular, distinct strictly nested similar solids cannot have either relation. If the similarity preserves orientation, literal complex proportionality forces \(K_1=K_2\), and conjugated proportionality is impossible. The proof applies to the native scattered fields at any prescribed \(k,d\).

## Experiment 1. What the complex translation parameter measures

Fix a real \(v\) and translate the total field with its incident phase corrected,
\[
 U_t(x)=e^{-ikt(v\cdot d)}U(x+tv),\quad
 \Xi_v(t)=\int_{\mathbb S^1}e^{ikt v\cdot(\omega-d)}|F(\omega)|^2\,d\omega.
\]
The measured function \(\Xi_v\) is entire. Use the Green pairing
\(\mathcal Q(A,B)=(2i)^{-1}\int(\bar A\partial_\nu B-B\partial_\nu\bar A)\).
On a circle enclosing the solid and its small translates, for real \(t\),
\[
                \mathcal Q(U,U_t)=k(\Xi_v(t)-\Xi_v(0)).
\]
Indeed \(U_t-U\) is outgoing, with far field \((e^{ikt v\cdot(\omega-d)}-1)F\). Its pairing against the incident wave vanishes by its zero forward value, and \(\mathcal Q(U,U)=0\) on the native wall. This establishes the identity on a real interval and its analytic continuation. Only the derivative at zero is taken to the actual wall, so no translated obstacle is assumed physically free there.

Write \(G_v=ik v\cdot(\omega-d) F\) for the far field of \(W_v=(D_v-ik v\cdot d)U\). The derivative at zero and the outgoing flux \(\mathcal Q(W_v,W_v)=k\|G_v\|^2\) give
\[
 P=\int_\Gamma\nu |q|^2 ds=2k^2\int(\omega-d)|F|^2,\qquad
 M=\operatorname{sym}\int_\Gamma \nu\otimes\tau\,\Im(\bar q\partial_\tau q)ds
   =k^3\int(\omega\omega^t-dd^t)|F|^2.
\]
For the second identity, the trace of \(W_v\) is \((v\cdot\nu)q\), and \(\partial_\nu W_v=(v\cdot\tau)\partial_\tau q-(v\cdot\nu)\kappa q-ik(v\cdot d)q\), with \(\kappa=\operatorname{div}_\Gamma\nu\). Thus \(v^tMv=k\|G_v\|^2+k(v\cdot d)(v\cdot P)\). Every tangent orientation gives the same tensor. Rellich uniqueness and the nonvanishing incident wave give \(F\not\equiv0\). In particular \(P\cdot d<0\) and \(v^tMv>0\) for every nonzero transverse \(v\). The displayed momentum identities are already proved in the [archived wall momentum calculation](../scratchpad/plane-wave-wall-momentum-tensors.md). The force interpretation also occurs in [Quadratic quantities in acoustics](https://www.sciencedirect.com/science/article/pii/S0165212518305390).

**What worked.** The two moments have different scaling weights at a wall. Both are measured even when the solid generating the data is unknown.

## Experiment 2. One complex proportionality constant

Under \(q_2(Tx)=c q_1(x)\) or \(c\bar q_1(x)\), respectively,
\[
 P_2=s|c|^2OP_1,\qquad M_2=\pm |c|^2 OM_1 O^t .
\]
The tangent derivative contributes the inverse factor \(s^{-1}\) to the second integral. Equal columns give common \(P,M\). Norm invariance gives \(|c|^2=1\) from \(M\ne0\), then \(s=1\) from \(P\ne0\). Proper strict nesting of smooth filled solids would strictly change area. Also \(OP=P\), so a proper rotation is the identity in dimension two. In this case the conjugated sign would give \(M=-M\). In the literal case the far-field representation
\(F(\omega)=-\gamma\int_\Gamma e^{-ik\omega\cdot x}q(x)ds\)
gives \(F=c e^{-ik\omega\cdot b}F\). The nonzero analytic column and the variation of \(\omega\) force \(b=0,\ c=1\).

In the orientation-reversing literal case the only possible nonidentity map is reflection across a line parallel to the incident wave and the measured force. Indeed applying the far-field formula twice gives \(b+Ob=0\) and \(c^2=1\). The outgoing single-layer formula then gives \(U_2^s(Tx)=cU_1^s(x)\) in the exterior and on its wall. The two total Dirichlet traces require \(e^{ikd\cdot Tx}=c e^{ikd\cdot x}\) there. A whole closed Jordan component cannot lie in one level line of \((O^td-d)\cdot x\), so \(Od=d\) and \(c=e^{ikd\cdot b}=1\).

**What worked.** Proportionality constrains the actual original frequency, without a smallness assumption on the walls or the product of frequency and diameter. **Where it stops.** A two-dimensional shell eigenspace need not give proportional conormals on its distinct boundary components.

## Experiment 3. An arbitrary real-linear relation between the quadratures

Put \(Q=(\Re q,\Im q)^t\) and allow \(Q_2(Tx)=A Q_1(x)\) for a fixed real \(2\times2\) matrix. Then \(M_2=(\det A)OM_1O^t\), by the alternating determinant \( \Im(\bar q \partial_\tau q)=\det[Q,\partial_\tau Q]\). Hence \(|\det A|=1\).

The symmetric pencil \(S(v)=\int_\Gamma(v\cdot\nu)QQ^t ds\) is also fixed by the one measured column. In fact, with \(B=-2ik F(-d)/\gamma\),
\[
    \int_\Gamma(v\cdot\nu)q^2ds=B(v\cdot d),\qquad
    4\det S(v)=(v\cdot P)^2-|B|^2(v\cdot d)^2 .
\]
Use bilinear Green between \(U,W_v\). The outgoing/outgoing bilinear flux is zero, and the outgoing representation on a large circle gives \(\int (W_v\partial_\nu I-I\partial_\nu W_v)=G_v(-d)/\gamma\). Thus the wall integral of \((v\cdot\nu)q^2\) equals \(G_v(-d)/\gamma\). The determinant identity follows by expressing the two squared real quadratures and their product using \(|q|^2,q^2\). See also the [archived backscatter identity](../scratchpad/nested-contact-and-pressure.md).

The similarity gives \(S(v)=s A S(O^tv)A^t\). Taking the maximum of \(|\det S(v)|\) on the unit circle forces \(s^2=1\) whenever that maximum is nonzero. The exact exception to this test is \(P=\pm |B|d\). In particular any nonzero transverse momentum transfer removes the exception. At the exception the pencil has a fixed rank-one image: after rotating the two quadratures, \(S(v)=(v\cdot d)\operatorname{diag}(P\cdot d,0)\). When \(O=I\), the nonisotropic channel scaling \(A=\operatorname{diag}(s^{-1/2},s^{1/2})\) satisfies all the displayed tensor laws for every \(s>0\). This is an algebraic obstruction to those moment laws determining \(s\) in the general real-linear case. It does not produce a physical exceptional rival.

**The exceptional data occur for a genuine plane wave.** Take the centered unit disk, \(d=(1,0)\). Up to a common nonzero complex multiple, its normalized pressure coefficients are \(c_n=i^n/H_n^{(1)}(k)\) and \(c_{-n}=c_n\) in the basis \(e^{in\theta}\). Orthogonality against \(\nu=(\cos\theta,\sin\theta)\) gives \(P\parallel d\), and \(|P|^2-|B|^2\) has the sign of
\[
   \left(\sum_{n\ge0}\Re(c_n\bar c_{n+1})\right)^2-
   \left|\sum_{n\ge0}c_nc_{n+1}\right|^2 .
\]
The [Arb checker](pressure_pencil_disk_check.py) returns \(-0.0609560655682\pm 5\cdot10^{-14}\) at \(k=1/2\), and \(0.276701162175\pm4\cdot10^{-13}\) at \(k=1\). It verifies \(Y_{50}<Y_{49}<0\) at each endpoint. For \(n\ge50\), the integer-order Bessel recurrence then gives \(|Y_{n+1}|\ge(100/k-1)|Y_n|\), so a geometric series bounds the omitted products. Continuity supplies an exceptional \(k\in(1/2,1)\). On this same disk every rotational wall moment with factor \(x^\perp\cdot\nu\) vanishes pointwise. This verifies the degeneracy of the test on actual data, without making any assertion about a second disk.

## Experiment 4. Entire Helmholtz tests and an exact alternative illumination

On a shell between two Dirichlet walls the difference of their pressure pairings with *every* entire physical Helmholtz solution \(H\) is zero by Green's formula. Varying \(H\) holomorphically brings all its parameter derivatives into the same equality. With a point kernel the pairing difference is zero if the real pole lies outside the closed shell and equals the native shell field up to sign if the pole lies in the shell. The latter value is additional unknown interior information. The standard one-wave representation with receiver kernels is discussed in [Kress, Decomposition methods in inverse obstacle scattering revisited](https://ems.press/content/serial-article-files/46098).

For a model with positive scattered power, \(k=1\), take \(m=1\) and the entire Herglotz incident field \(J_m(r)e^{im\theta}\). For the unit disk its native total is
\[
  \left[J_m(r)-\frac{J_m(1)}{H^{(1)}_m(1)}H^{(1)}_m(r)\right]e^{im\theta}.
\]
Its radial factor is a fixed nonzero complex multiple of \(Y_m(1)J_m(r)-J_m(1)Y_m(r)\). This real Bessel cylinder function has infinitely many positive simple zeros. Choose any zero \(b>1\). The fields for disks of radii \(1,b\) agree in their common exterior by outgoing uniqueness, and their complex conormals are pointwise proportional as functions of angle. The scattered power is strictly positive since \(J_1(1)\ne0\); the Herglotz illumination has the two independent real quadratures \(\cos\theta,\sin\theta\). The pressure magnitude and phase derivative density are constant on each circle, and hence \(P=M=0\). The two channels with strictly nonzero momentum for a traveling plane wave are precisely the ones this example loses. [Bessel asymptotics](https://dlmf.nist.gov/10.17)

**Outcome.** Analytic linear tests alone allow a full angular column, two independent quadratures, a positive scattering cross section and proportional pressures to coexist with nested walls for that alternative incident field. The native traveling plane supplies additional directional flux sign and inertia. The hypothesis relating the pressures geometrically remains to be derived or replaced for arbitrary strictly buried rivals.
