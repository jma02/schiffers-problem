# The illuminated Fock profile has no real zero

For the normalized Fock surface current \(\Psi\) used by Melrose and Taylor and in (5.3) of Domínguez, Graham and Smyshlyaev,
\[
                         \Psi(\tau)\ne0\quad\text{for every }\tau\ge0 .
\]
Consequently the measured physical wave of a fixed analytic positively curved planar soft obstacle has a zero-free inward collar of depth \(B\log k/k\) along the **entire closed illuminated side**, for every fixed \(B>0\) and all sufficiently large \(k\). It continues into the shadow by an arclength \(c k^{-1/3}\) beyond both tangencies. The same exclusion of rival material holds for any fixed smooth positively curved host and any strictly buried matching competitor. The host and incident direction are fixed. [Transition theorem](fock-transition-inward-clearance.md) · [Intermediate illuminated parameters](intermediate-illuminated-fock-clearance.md) · [Fixed illuminated patches](inner-clearance-on-an-illuminated-analytic-arc.md)

## A monotone change of phase

Write \(\omega=e^{2\pi i/3}\). Up to the unit factor \(e^{-i\tau^3/3}\), the defining integral is
\[
                   \int_{\mathbb R}\frac{e^{-ix\tau}}{\operatorname{Ai}(\omega x)}\,dx .
\]
The negative real end is an improper oscillatory integral. To obtain it from the absolutely convergent tilted contour in (5.3), rotate the incoming ray from angle \(\pi-\theta_0\) to \(\pi\). The rotated Airy argument on the connecting arc is \(R e^{-i(\pi/3+\theta)}\), \(0\le\theta\le\theta_0\). Uniform Airy asymptotics there give an inverse modulus bounded by \(C R^{1/4}\exp(-cR^{3/2}\theta)\). The extra exponential costs at most \(\exp(|\tau|R\theta)\), so the whole arc integral is \(O_\tau(R^{-1/4})\). No pole lies in the deformation sector. The positive real end is already absolutely convergent. [Original normalization and Figure 2](https://api.newton.ac.uk/website/v0/events/preprints/NI07004#page=16) · [Sector expansion](https://dlmf.nist.gov/9.7.E5)

Let \(A=\operatorname{Ai}\), \(B_1=\operatorname{Bi}\), and choose a continuous real argument \(\phi(x)\) of \(A(x)+iB_1(x)\). The connection formula and Wronskian give
\[
 \frac1{A(\omega x)}=2\sqrt\pi e^{-i\pi/3}
                   \sqrt{\lambda(x)}\,e^{i\phi(x)},\qquad
 \phi'(x)=\lambda(x)=\frac{1}{\pi(A(x)^2+B_1(x)^2)}.
\]
The positive integral
\[
 A(x)^2+B_1(x)^2=\pi^{-3/2}\int_0^\infty e^{xt-t^3/12}\,t^{-1/2}\,dt
\]
shows that \(\lambda'(x)<0\) everywhere. As \(x\) increases from \(-\infty\) to \(+\infty\), \(\lambda(x)\) decreases from \(+\infty\) to zero. In fact \(\lambda(x)\sim\sqrt{-x}\) at the negative end, and it decays exponentially in \(x^{3/2}\) at the positive end. [Connection formula](https://dlmf.nist.gov/9.2.E11) · [Wronskian](https://dlmf.nist.gov/9.2.E7) · [Muldoon's positive integral](https://dlmf.nist.gov/9.11.E4)

For \(\tau>0\) let \(x_0\) be the unique solution of \(\lambda(x_0)=\tau\). The phase \(f(x)=\phi(x)-\tau x\) has a strict nondegenerate maximum at \(x_0\), and tends to \(-\infty\) at both ends. On each side change variable to \(u=f(x_0)-f(x)\). Denote by \(\lambda_L(u)\) and \(\lambda_R(u)\) the values of \(\lambda\) on the left and right branches. The complex integral divided by a nonzero factor is now
\[
   \int_0^\infty e^{-iu}H(u)\,du,\qquad
   H(u)=\frac{\sqrt{\lambda_L(u)}}{\lambda_L(u)-\tau}
          +\frac{\sqrt{\lambda_R(u)}}{\tau-\lambda_R(u)} .
\]
As \(u\) increases, \(\lambda_L\) increases from \(\tau\) to infinity and \(\lambda_R\) decreases from \(\tau\) to zero. The first displayed fraction decreases strictly as a function of \(\lambda_L>\tau\), and the second increases strictly as a function of \(0<\lambda_R<\tau\). Thus \(H\) is positive, strictly decreasing to zero and \(O(u^{-1/2})\) near zero by nondegeneracy of the maximum. Its oscillatory integral converges by Dirichlet's test. Its negative imaginary part is strictly positive, since each adjacent pair of half-periods gives
\[
 \int_{2j\pi}^{(2j+1)\pi}\sin u\,[H(u)-H(u+\pi)]\,du>0 .
\]
This proves the assertion at every positive argument without any numerical cutoff.

For example the argument gives the strictly positive, directly evaluable bound
\[
        |\Psi(\tau)|\ \ge\ \sqrt{2\pi}\,[H(\pi/2)-H(5\pi/4)] .
\]
Indeed keep only \(j=0\) and its integration subinterval \([\pi/4,\pi/2]\). Determining the two \(H\) values uses monotone scalar inversions on either side of \(x_0\). Together with the known large-positive asymptotic \(\Psi(\tau)\sim a_0\tau\), \(|a_0|>0\), and the zero-parameter result below, this proves \(|\Psi(\tau)|\ge c(1+\tau)\) throughout \(\tau\ge0\) for some \(c>0\).

At \(\tau=0\) the same argument works with a single branch. The phase \(\phi\) increases to a finite limit at \(+\infty\), since \(\lambda\) decays there exponentially. Setting \(u=\phi(+\infty)-\phi(x)\) gives \(H(u)=1/\sqrt{\lambda(x(u))}\), again strictly decreasing to zero. It is integrable at \(u=0\) because \(H\,|du|=\sqrt{\lambda(x)}\,dx\) on the positive tail. Pairing the sine half-periods proves nonvanishing. An independent explicit positive bound is available from the [Airy residue series](fock-zero-parameter-residues.md).

**Material consequence.** A sequence of shallow inward contacts on the illuminated side would have either a foot at a positive distance from grazing, a scaled transition parameter in a bounded set, or a positive parameter escaping to infinity while approaching grazing. The three physical continuation results linked above exclude these alternatives. Any first contact would give a zero of the continued native wave on the corresponding normal. The two-sided grazing result also protects the stated shadow-side extension. For a merely smooth host, any one strictly buried planar match makes the whole outer wall analytic: at any point it lies in the zero set of a nonzero real-analytic Helmholtz field that extends across it. The local nodal arcs have distinct tangent lines at a critical zero, and a smooth embedded wall follows a single analytic arc. Equivalently, use the fixed illuminated and grazing results' separate local regularity reductions.

The [negative-axis residue proof](fock-shadow-no-zeros.md) also gives a nonzero profile everywhere in shadow, with the explicit first-residue decay rate. Consequently the [logarithmic shadow collar](logarithmic-shadow-transition-clearance.md) reaches arclength \(A k^{-1/3}\log k\) into the shadow for any fixed \(A>0\). A component deeper in the host, or a fixed distance into the shadow, remains outside these exclusions.
