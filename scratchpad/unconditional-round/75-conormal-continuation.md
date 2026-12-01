# Four exterior neighborhoods determine whether a second Helmholtz field is a function of the first

Let \(U=e^{ikd\cdot x}+w\) be the physical total for a prescribed traveling plane at a nonempty bounded sound-soft obstacle in \(\mathbb R^n\), \(n\ge2\), with connected exterior, \(k>0\), and \(w\) outgoing. Fix **any** unit complex number \(z_0\), any open cone of directions, and any minimum radius. There are four points \(x_1,\ldots,x_4\) in that region with \(U(x_j)=z_0\) and the following property. Suppose \(V\) solves the same Helmholtz equation on a connected open set containing neighborhoods of the four points on which \(U\) is defined. Suppose that throughout the union of those neighborhoods

\[
           U(x)=U(y)\quad\Longrightarrow\quad V(x)=V(y).
           \tag{1}
\]

Then \(V=A U+B\overline U\) on the connected common domain, for constants \(A,B\in\mathbb C\). The neighborhoods can be arbitrarily small. No rule assigning a value of \(V\) to a value of \(U\) needs to be given. Earlier rigidity assumed a regular rule for all values realized throughout the exterior. Here the finite choice of neighborhoods follows from the geometry of the actual scattered wave. [Global rules for finite jets](12-wall-constraint.md)

## Four gradients above one exact field value

Write \(\ell=(n-1)/2,\ \omega=x/|x|,\ r=|x|\), and \(w=r^{-\ell}e^{ikr}(F(\omega)+O(r^{-1}))\). Differentiating the exterior representation to one further order gives

\[
 \nabla w-ik\omega w
   =r^{-\ell-1}e^{ikr}(\nabla_S F-\ell\omega F)+O(r^{-\ell-2}).
 \tag{2}
\]

Indeed radial differentiation differentiates the amplitude after the leading \(ik\omega w\) is subtracted, and the tangential derivative carries a factor \(1/r\). These expansions and their fixed-order derivatives hold uniformly on the sphere. Rellich's lemma and the zero wall trace imply \(F\not\equiv0\). [Exterior representation and analytic far fields](https://num.math.uni-goettingen.de/bibi/preprintserie/preprints/kress/colton-kress-2009.pdf) · [Differentiated Hankel expansions](https://dlmf.nist.gov/10.17)

Choose a direction \(\omega_*\) in the prescribed cone with \(F(\omega_*)\ne0,\ |c|<1,\ c=d\cdot\omega_*\), and

\[
       D=d\cdot\nabla_S\log|F|(\omega_*)-\ell c\ne0 .
\]

Such directions are dense. Otherwise the real-analytic function \(d\cdot\nabla_S |F|^2-2\ell(d\cdot\omega)|F|^2\) would vanish on the sphere. Along each meridian this would make \((1-c^2)^\ell |F|^2\) constant for \(-1<c<1\). Boundedness at a pole would force that constant to vanish on every meridian, contradicting \(F\not\equiv0\).

There are sequences of regular preimages with \(x/r\to\omega_*\) and \(r^\ell\Im(\bar z_0w(x))\to\sigma |F(\omega_*)|\) for **each** sign \(\sigma=\pm1\). To construct them, put \(z_0=e^{it}\), \(e=(\omega_*-cd)/\sqrt{1-c^2}\), and \(x(s,r)=s d+\sqrt{r^2-s^2}\,e\). Choose \(R_j\to\infty\) with \(e^{ikR_j-it}F(\omega_*)=i\sigma|F(\omega_*)|\) and \(s_j=cR_j+O(1)\) with \(e^{iks_j}=z_0\). For \(s=s_j+R_j^{-\ell}\alpha,\ r=R_j+\beta\), the rescaled maps

\[
 R_j^\ell\big(\bar z_0 U(x(s,r))-1\big)
 \ \longrightarrow\ ik\alpha+i\sigma|F(\omega_*)|e^{ik\beta}
\]

converge in \(C^1\) on compact parameter sets by (2) and the expansion of \(w\). The limit has a zero at \((-\sigma|F(\omega_*)|/k,0)\) with invertible real differential. Stability of a regular zero gives exact regular preimages of \(z_0\) with parameters converging to this pair.

Set \(u=\Re(\bar z_0 U), v=\Im(\bar z_0 U)\). At these points write \(\delta=\bar z_0 w=a+ib\). The incident wave has modulus one, so \(|1-\delta|=1\), \(2a=a^2+b^2\) and \(a=O(b^2)\). Define \(M\) as the symmetric \(2\times2\) Gram matrix of \(\nabla u,\nabla v\), in that order. Along either sequence,

\[
\begin{aligned}
 M_{11}&=2k^2(1-c)b^2+o(b^2),\\
 M_{12}&=k^2(1-c)b+o(|b|),\\
 P:=M_{22}-k^2+\tfrac12 M_{11}&=2kD\, b/r+o(|b|/r).             \tag{3}
\end{aligned}
\]

For the third line write the complex gradient exactly as \(ik[d+(\omega-d)\delta]+\mathcal E\), where \(\mathcal E=\bar z_0(\nabla w-ik\omega w)\). Equation (2) yields \(|\mathcal E|=O(|b|/r)\) and
\(\Im\mathcal E=(b/r)(\nabla_S\log|F|(\omega_*)-\ell\omega_*)+o(|b|/r)\). With \(\mathcal E=0\) the expression for \(P\) is exactly \(k^2(1-d\cdot\omega)a^2\), using \(2a=a^2+b^2\). This is \(o(|b|/r)\) because \(a=O(b^2)\) and \(3\ell>1\). Restoring \(\mathcal E\) contributes \(2k d\cdot\Im\mathcal E+o(|b|/r)\). The first two lines follow from the same gradient expression.

The matrices in each tail of the two sequences together affinely span all real symmetric \(2\times2\) matrices. Indeed their limit is \(\mathrm{diag}(0,k^2)\). An affine relation would therefore be a homogeneous relation among \(M_{12},M_{11},P\). The first coordinate in this list dominates in (3). Of the two that remain, \(b^2\) dominates \(|b|/r\) if \(\ell<1\), and \(|b|/r\) dominates \(b^2\) if \(\ell>1\). For \(\ell=1\), multiplying by \(r^2\) gives the same positive limit of \(r^2M_{11}\) for both signs and opposite nonzero limits of \(r^2P\). In every case all three coefficients vanish. Choose four affinely independent matrices and their points.

## What a continued chamber mode must distinguish

Rank two gives a real-analytic local section \(s_j(z)\) of \((u,v)\) through each point, on the same small disk about \(z=(1,0)\) in the rotated coordinates. By (1), \(T=V\circ s_1\) satisfies \(V=T(u,v)\) on the open neighborhoods after shrinking. The chain rule for Helmholtz gives

\[
       D^2T(z):M(x)+k^2\big(T(z)-z\cdot\nabla T(z)\big)=0 .
\]

Evaluate at the four sections at equal \(z\) and subtract the first equation from the other three. The differences of the Gram matrices are a basis at \((1,0)\) and remain so near it. Thus \(D^2T=0\) there. Substitution kills the constant term, giving \(V=AU+B\bar U\) on an open set and then everywhere on the connected common domain by unique continuation. If \(V\) itself has a unit traveling incident plane and outgoing remainder on the exterior, comparison of the nondecaying plane terms gives either the original incident direction and \(V=U\), or the opposite direction and \(V=\bar U\). For example these coefficients can be recovered by averaging against each plane on expanding balls in the far exterior. The latter possibility would make \(\bar w\) both incoming and outgoing despite \(F\not\equiv0\).

In a strictly nested collision, both native quadratures vanish on the complete chamber walls. Any independent third chamber mode which can be continued along with them to a connected domain containing the physical far end must distinguish some two points of equal physical field value in these four neighborhoods, however small they are chosen. This applies in every observation cone and at every unit target phase. It gives a test on extensions beyond the shallow collar. A second zero wall supplies neither the continuation of a third mode nor condition (1) for it. [The conormal collar estimate](71-buried-continuation.md)

## A control with the prescribed incident plane

There is an explicit way to keep the wall conormals of both quadratures and any finite number of far asymptotic orders while introducing two spurious closed zero surfaces. Take the ordinary physical field \(U\) of a three-dimensional soft ball with \(k\) times its radius sufficiently small. Its analytic complex normal derivative is everywhere nonzero, as follows from the uniform spherical expansion. In signed radial distance \(s\) across its boundary, the analytic continuation is \(U=s(q(\omega)+O(s))\), with \(\inf |q|>0\). The implicit function theorem applied to \(s|U/s|\) gives two disjoint closed analytic surfaces \(|U|=t\), one on each side, for all sufficiently small \(0<t<1\). [Soft-ball conormal calculation](44-nested.md)

For integers \(L\ge1\) and \(m\ge2\) define the real polynomial in the two coordinates of \(z\)

\[
 T(z)=z\left(1-\frac{|z|^{2L}(1-|z|^2)^m}{t^{2L}(1-t^2)^m}\right).
\]

The surrogate \(T(U)\) vanishes on all three surfaces and has the exact native spatial jets through order \(2L\) on the original wall, including the full complex conormal. In the far exterior \(T(U)-U=O(r^{-m\ell})\) with the same bound for any fixed number of derivatives, since \(1-|U|^2\) and all its positive-order derivatives are \(O(r^{-\ell})\). Hence any prescribed finite set of far expansion orders can also be preserved. The surrogate violates the free Helmholtz equation on every open continuation neighborhood. If it solved the equation on any such neighborhood, its analytic residual would vanish back to the physical exterior. The four-neighborhood theorem would make \(T\) real-linear on a target disk, contrary to its explicit polynomial. Thus exact propagation of the PDE carries information which finite-order checks at both ends miss.

The order of its PDE defect is sharp on every fixed ray with \(c=d\cdot\omega<1\) and \(F(\omega)\ne0\). Write \(p=e^{ikd\cdot x}\) and \(\theta=kr(1-c)\). Up to a fixed nonzero scalar, the leading term of \(T(U)-U\) on this ray is
\[
      r^{-m\ell}p\,\big(F(\omega)e^{i\theta}+
                        \overline{F(\omega)}e^{-i\theta}\big)^m .
\]
The differentiated expansions used in (2) justify applying \(\Delta+k^2\) here with remainder \(o(r^{-m\ell})\). Each harmonic \(p e^{ij\theta}\) picks up the factor \(k^2(1-|d+j(\omega-d)|^2)=-2k^2(1-c)j(j-1)\) to leading order, since \(\theta=k(|x|-d\cdot x)\). For \(j=m\) its coefficient is nonzero. The resulting trigonometric polynomial has positive maximum modulus and \(\theta\) runs through every phase on the ray. Thus \(\limsup_{r\to\infty}r^{m\ell}|(\Delta+k^2)T(U)(r\omega)|>0\), even when \(m\) is arbitrarily large.

For a separate control with the exact free PDE throughout the punctured space, a smooth Herglotz illumination admits precisely two compatible walls and one interior multipole singularity, with independent quadratures and nonzero outgoing far field. Its incident angular density differs from the prescribed point mass. Even access to all real depths up to an isolated source does not by itself supply a third wall. Unconditional exclusion of the second complete zero wall for a traveling plane remains open. [Physical two-wall example](../../Schiffer_Ansh/scratchpad/two-wall-model.md)
