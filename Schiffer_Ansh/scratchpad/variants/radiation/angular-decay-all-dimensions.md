# Two-factorial angular decay characterizes the sound-soft ball in every dimension

For all \(n\ge2\), any fixed \(k>0\) and one incident traveling plane wave, a nonempty admissible sound-soft obstacle has

\[
 |F_{\ell m}|\le C^{\ell+1}/(\ell!)^2
\]

in coordinates centered at \(c\) if and only if it is a ball about \(c\). For \(n=2\) degree \(\ell>0\) comprises both Fourier coefficients of weights \(\pm\ell\). No rotational symmetry of the data is assumed. The following explains the upgrade of [the odd-dimensional data criterion](../../angular-decay-characterizes-ball.md); its radial polynomial bound is replaced here by the [all-dimensional angular-fiber theorem](../../soft-disk-angular-fibers.md).

Scale and translate to \(k=1,c=0\). Restrict any meridian through \(d\) to directions \(\omega=bd+uv\), where \(v\perp d\) is a fixed unit vector and \(b^2+u^2=1\). The restricted harmonics have absolute value at most \(C^{\ell+1}(1+|b|)^\ell\) on either angular sheet by the finite Fourier series on a great circle, as proved in the odd-dimensional note. For \(n=2\) this is immediate from the Laurent form in \(\zeta=b+iu,\ |\zeta|^{\pm1}\le2(1+|b|)\). The odd-dimensional proof's estimates for polynomials in reciprocal radius are unnecessary.

Write \(\lambda=\log r\) and \(p=(n-1)/2\). For \(\lambda\) in any compact subset of its complex plane, the Hankel recurrence from the fixed starting orders \(\nu=(n-2)/2,\nu+1\) bounds \(H_{\ell+\nu}^{(1)}(e^\lambda)\) and its incoming counterpart by \(C_K^{\ell+1}\ell!\). Summing against the assumed degree coefficients on the conic gives normal convergence, with \(\log^+|U|\le C_K(1+|b|)\). On a far strip \(\Re\lambda>X,\ |\Im\lambda|<\pi/4\), the same recurrence keeps the first- or second-kind leading bound \(r^{-1/2}e^{\mp\Im r}\), uniformly for all degrees at the \(\ell!\) cost. Thus on either angular sheet

\[
 e^{-ir}U=e^{i r(b-1)}+e^{-p\lambda}A_+,\qquad
 e^{ir}U^\#=e^{-i r(b-1)}+e^{-p\lambda}A_-,
 \qquad |A_\pm|\le C e^{C(1+|b|)}.
\]

Define entire functions of \((\lambda,b)\) by taking the product of each of \(e^{-ir}U\) and \(e^{ir}U^\#\) over its two angular sheets separately. The products descend holomorphically through \(b=\pm1\) by invariance under \(u\mapsto-u\). The first product \(H\) at \(b=1\) tends to one uniformly on the far strip. Its compact angular growth bound is unchanged up to constants. At a common zero each signed exponential identity holds on at least one sheet, possibly on different sheets, which is sufficient for the same bound on \(|\Im(r(b-1))|\) and all angular Jensen counts. Therefore Experiments 2–3 of the all-dimensional angular-fiber proof apply verbatim to these products: every one-dimensional common-zero component has constant \(\lambda\). No assumption on radial logarithmic monodromy is required.

On the real meridian the physical field extends to \(r>0\), by the radial series and real elliptic regularity, and agrees with the true field everywhere in the true punctured exterior. Every true-wall zero arc in this meridian therefore has constant radius locally. Each such arc analytically continues around its entire meridian circle at fixed radius, so that radius is a zero of \(r\mapsto U(rd)\). Its positive radii form a closed discrete set. In \(n=2\) the wall lies in the one meridian plane and this gives local constancy directly. For \(n\ge3\), at wall points with a transverse meridian-plane intersection there is a \(C^2\) zero arc. Those points are dense off the axis: if all relevant meridian planes were tangent throughout an open wall patch, the flows of \(d\) and the transverse radial direction would give an open zero disk in a fixed meridian plane, contradicting continuation to its infinity. Continuity now restricts every wall radius to the common discrete set or to zero. Connected boundary components must be full centered spheres; connected exterior permits only one. The inference from a real zero arc to locally constant radius here can use the local irreducible components of the two complex product equations directly, since all are either points or parts of constant-radius lines.

Conversely the coefficient ratio \(J_{\ell+\nu}(ka)/H^{(1)}_{\ell+\nu}(ka)\) of a centered ball of radius \(a\) has two-factorial decay in every dimension by fixed-argument large-degree Bessel asymptotics. Its remaining degree normalization is polynomially bounded, and each sufficiently large degree is nonzero.

**What worked.** The integral-order Hankel logarithm in even dimensions is absorbed by the radial log variable. Products over two meridian sheets transfer the angular trace calculation to fully nonzonal data.

**Where it stops.** The growth estimate needs two factorials. The weaker-decay proof for special axial meridians uses the half-integral Hankel polynomials and does not follow from this all-dimensional extension.
