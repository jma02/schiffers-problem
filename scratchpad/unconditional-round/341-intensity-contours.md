# The shapes of the near-field intensity contours determine the full far field

In an open region of fluid, imagine knowing which nearby points have the same total intensity, with no intensity numbers attached to the contours. For a unit incident plane and nonzero scattering, these data determine the complex far-field pattern. They even determine the incident direction and positive wavenumber if these were initially unknown. The result is about exact observations on a spatially open patch accessible from infinity. The proof below gives uniqueness; it gives no stability estimate for noisy contours.

More precisely let \(G\subset\mathbb R^n\), \(n\ge2\), be connected, open, and contain the exterior of a ball. For \(j=1,2\), let
\[
 U_j=e^{ik_jd_j\cdot x}+w_j,\qquad I_j=|U_j|^2,\qquad k_j>0,\quad |d_j|=1,
\]
where \(w_j\) is a nonzero outgoing Helmholtz solution in \(G\) at \(k_j\). The standard incident phase has been fixed. If the map \(x\mapsto (I_1(x),I_2(x))\) has rank at most one on any open patch in \(G\), then \(k_1=k_2\), \(d_1=d_2\), and \(U_1=U_2\) throughout \(G\). Equivalently, distinct such experiments have a point of rank two in *every* open patch of their common exterior connected to infinity. Rank two is then open and dense there. A pure plane with no scattering has constant intensity and illustrates why nonzero scattering matters. Every nonempty sound-soft obstacle in the finite-list class scatters, since a unit plane cannot vanish on its wall.

Knowing the same unlabelled local level sets implies the rank hypothesis. Indeed, near a regular point of \(I_1\) its level sets are smooth hypersurfaces, and \(I_2\) is constant along them. This also covers two different unknown injective detector responses applied uniformly on the observation patch, with no smoothness assumption on those responses. At a critical point of \(I_1\) the rank condition holds automatically. Real analyticity carries \(dI_1\wedge dI_2=0\) from the patch to all of \(G\).

## Recovering the illumination

Write \(p=(n-1)/2\) and \(F_j(\xi)\) for the scattered far field in the convention \(w_j(r\xi)=r^{-p}e^{ik_jr}(F_j(\xi)+O(r^{-1}))\). Its angular amplitude is real analytic and nonzero on a dense open subset. With the outgoing exponential removed the expansion is differentiable in the radial and angular variables, by the outgoing layer representation on an enclosing sphere. On a ray with \(\xi\ne d_j\),
\[
 \nabla I_j(r\xi)=-2 k_j r^{-p}\Im\!\left(e^{ik_jr(1-d_j\cdot\xi)}F_j(\xi)\right)(\xi-d_j)+o(r^{-p}).
\]
If \(d_1\ne d_2\), choose \(\xi\) distinct from both, with both amplitudes nonzero. The vectors \(\xi-d_1,\xi-d_2\) are independent since a line meets the unit sphere in at most two points. Vanishing of the wedge would force the product of two nontrivial real sinusoids in \(r\) to tend to zero. Such a product is a nonzero finite trigonometric sum and has strictly positive limiting mean square. Thus both directions equal one \(d\).

Away from the forward direction use coordinates
\[
 \tau=k_1r(1-d\cdot\xi),\qquad G_j(\xi)=[k_1(1-d\cdot\xi)]^p F_j(\xi),\qquad h=k_2/k_1.
\]
On compact caps away from \(d\), the leading terms of \(I_j-1\) are \(2\tau^{-p}\Re(e^{i h_j\tau}G_j)\), with \(h_1=1,h_2=h\). The remainders are \(O(\tau^{-p-1}+\tau^{-2p})\), also after one \(\tau\)-derivative or an angular derivative **at fixed \(\tau\)**. In particular differentiating the leading angular amplitudes in these coordinates introduces no large phase derivative. In the \(\tau\)-angular part of the wedge, multiply by \(\tau^{2p}/4\) and average each distinct radial frequency to isolate its coefficient. If \(h\ne1\), the frequencies \(\pm(1+h),\pm(1-h)\) are distinct. The two positive-exponential products, using respectively \(G_2\) and \(\bar G_2\), give
\[
 G_1\,d_\xi G_2=hG_2\,d_\xi G_1,\qquad
 G_1\,d_\xi\bar G_2=-h\bar G_2\,d_\xi G_1.
\]
Conjugating the first and comparing with the second on a cap where both amplitudes are nonzero yields \(d_\xi |G_1|^2=0\). But \(|G_1|^2=[k_1(1-d\cdot\xi)]^{n-1}|F_1(\xi)|^2\) is real analytic on the entire connected sphere, vanishes at \(d\), and is positive on this cap. The contradiction proves \(h=1\).

## Recovering the complex outgoing field

Write \(k=k_1=k_2\). In the same wedge take \(\tau=2\pi m+t\) and let \(m\to\infty\). For every \(t\) the two leading oscillations satisfy
\[
 \Im(e^{it}G_1)\,d_\xi\Re(e^{it}G_2)
       -\Im(e^{it}G_2)\,d_\xi\Re(e^{it}G_1)=0.
\]
If \(G_2/G_1\) were nonreal somewhere, it would be nonreal on a cap. Evaluate this identity pointwise at \(t=-\arg G_1\), taking the displayed derivatives at fixed \(t\). The first multiplier vanishes and the second is nonzero, hence \(d_\xi |G_1|=0\) on that cap. Forward vanishing gives the same contradiction as above. Write \(G_2=c(\xi)G_1\) with \(c\) real on a nonzero cap. Substitution at a phase where both the sine and cosine of the first amplitude are nonzero gives \(d_\xi c=0\). Real analyticity now implies \(F_2=c F_1\) on the whole sphere for one nonzero real constant \(c\). Rellich uniqueness gives \(w_2=cw_1\) in \(G\).

Since the plane amplitude is one, we have the exact identity
\[
           I_2=1+c(I_1-1)+(c^2-c)|w_1|^2 .
\]
If \(c\ne1\), the initial hypothesis forces \(dI_1\wedge d|w_1|^2=0\). Now \(|w_1|^2=\tau^{-2p}(|G_1|^2+O(\tau^{-1}))\) has no fast radial oscillation. Its \(\tau\)-derivative is \(O(\tau^{-2p-1})\), while its angular derivative is \(\tau^{-2p}(d_\xi|G_1|^2+O(\tau^{-1}))\). The same subsequence in the wedge at order \(\tau^{-3p}\) gives \(\Im(e^{it}G_1)\,d_\xi|G_1|^2=0\) for every \(t\). This again contradicts forward vanishing. Hence \(c=1\) and the fields agree. For sound-soft obstacles alone the optical theorem also fixes this last constant, since forward extinction scales by \(c\) and the integrated scattered power scales by \(c^2\).

## Which obstacle list does this give?

For any class of candidate obstacles with the observation patch in their known common exterior connected to infinity, this determines exactly the finite list from the full complex far field, for the same class. Conversely, equal full patterns give equal totals there by Rellich uniqueness. One way to guarantee this observation geometry is to specify a common free path from the observation patch out past the candidates; pairwise membership in the unbounded common exterior suffices. The patch occupies an open set in physical space. The data are the contours of the interfering **total near field**, a different measurement from the angular magnitude of the scattered far field alone. An actual two-candidate ambiguity would give identical contours throughout the unbounded common exterior. The theorem therefore strengthens the measurement hypothesis of the finite-list result and leaves its last-pair obstruction intact. [One-wave list](../../finite_list_short.tex#L165) · [Intensity on a trapped continuation](341-pair.md)

In the calibrated holographic problem, Novikov proved recovery on a ray from total-intensity values on a ray interval in three dimensions, and Nair and Novikov proved exterior recovery from calibrated values on a line interval under a transversality assumption in two dimensions. The contour test above uses a spatially open set and discards the intensity values. [Novikov, *A holographic uniqueness theorem*](https://arxiv.org/abs/2310.11127) · [Nair and Novikov, *A holographic uniqueness theorem for the two-dimensional Helmholtz equation*](https://arxiv.org/abs/2408.08326)
