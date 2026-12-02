# Counting connected rivals by the walls seen from the true disk

Let a bounded planar sound-soft obstacle with connected exterior and one-sided \(C^{1,\mathrm{Dini}}\) walls be contained in a disk of radius \(R\). Its exact complex far field is given at one prescribed incident direction and wavenumber \(k\). Put \(A=\max(1,kR)\). The number \(L_c\) of **connected** members of its full list satisfies
\[
                        L_c\le C A^2\log(2+A)
\]
for an absolute constant. The true obstacle may be disconnected. Each counted rival has arbitrary size and location. The earlier connected-member estimate was \(O(A^4\log(2+A))\). Its proof charged an entire bounded native chamber for each protruding candidate. Here we count distinct wall germs on a set of curves extending from a circle to infinity. [Earlier connected-member count](193-ray-count.md)

## A circle and a path that every large connected rival has to meet

Scale to \(k=1\), center the true disk at the origin, and write \(U=p+w\) for the native total, incident plane and outgoing wave. Fix \(b>A\) and a guard \(G>b\) beyond all solids. Choose any piecewise analytic path from a point on \(|x|=b\) to a point outside the guard, staying in \(|x|\ge b\). The following three possibilities cover every connected candidate \(K\), regarded as closed material.

* If \(K\subset\overline B_b\), the connected-candidate deletion argument applied to just these candidates gives at most \(1+C b^2\) of them. All chambers charged along its deletion path are in \(B_b\). Equivalently their three trials per chamber fit into the Dirichlet spectral count of a square containing that disk. [Counting connected candidates](../../finite_list_short.tex)
* If its wall reaches beyond \(b\) and meets \(\overline B_b\), follow the wall from a farthest point until its first contact with the circle of radius \(b\). A connected planar candidate has a single Jordan wall, since its exterior is connected. The outward radial ray from the farthest point lies beyond both solids. The exterior collar along the wall path stays outside the native disk, and continuation through the collar gives equality with \(U\) up to and about the circle contact. Thus an open arc of that wall through the contact is a zero arc of the native total.
* In the remaining case the whole wall is outside \(\overline B_b\). The solid must meet the closed native disk. Otherwise the closed disk and \(K\) are disjoint Jordan solids with connected common exterior. The scattered fields agree there and glue to an entire outgoing wave, which would be zero, contrary to the zero boundary value of a total field with incident plane alone. Thus \(B_b\subset K\) by connectedness of the disk and absence of a wall there. Now the native obstacle lies inside \(K\), so both fields agree throughout \(E_K\). Every point of the wall has a native zero arc about it. This wall meets the chosen path.

At a native zero \(z\), let \(q\) be the smaller vanishing order of its real and imaginary parts, disregarding an identically zero part. A real Helmholtz solution of order \(q\) has leading term a homogeneous harmonic polynomial. On the circle of directions it has \(2q\) simple zeros. Dividing by the radial factor and using the analytic implicit function theorem at those directions gives exactly \(q\) local smooth nodal lines. Each smooth wall germ through \(z\) follows one of them on both sides, because its tangent determines the two opposite directions. Allow two choices of fluid side. At most \(2q\) different connected candidates can use these oriented germs. Indeed two users of the same oriented germ have the same field on a local common fluid patch, since both agree there with \(U\). The shared-wall continuation lemma applies to the component of the joint fluid containing this patch. Its proof uses equality in that component and a connected local epigraph at each limit point. It works also when this component is bounded. Equality of the whole Jordan wall determines the connected solid. [Shared-wall continuation](../../finite_list_short.tex)

On a real analytic test curve, a zero of \(U\) counts at least \(q\) times in its complex trace. It also counts at least \(q\) times in the trace of \(h=|w|^2-1\), since \(h=-2\Re(\bar p U)+|U|^2\) on the real plane. On each piece we can therefore count zeros of either trace, with multiplicities, as long as that trace is not identically zero. If \(Z\) denotes the total such count on the initial circle and the chosen path, the measured-data bound is \(L_c\le 1+C b^2+2Z\). Including whole intervening circles in place of their connecting arcs only increases \(Z\).

## Estimating the number of wall traces

There is also a measured version. In the scaled coordinates let
\[
 B(s)=1+\left(\frac1{2\pi}\int|w(s,\theta)|^2\,d\theta\right)^{1/2}.
\]
For example, one can take any \(s\) between \(2A\) and \(2048A\) and obtain
\[
                   L_c\le C\{A^2+\log B(s)\}.                    \tag{1}
\]
The constant is absolute for this interval. Thus a sequence with more than a constant times \(A^2\) connected candidates would require a correspondingly large scattered pressure on every such circle. By Parseval and Nicholson's integral, \(B(s)\) is nonincreasing. Indeed \(J_n^2+Y_n^2\) is a positive integral of the decreasing function \(K_0(2s\sinh t)\) against \(\cosh(2nt)\,dt\). [Nicholson's integral](https://dlmf.nist.gov/10.9.E30)

## Choosing the circles and radial segments

We give uniform estimates with the earlier coefficient normalization \(c=64A\), \(m=64\lceil c^2\rceil\) and guard \(G=64(m+1)^2\). The native expansion is \(w=\sum b_n H^{(1)}_{|n|}(r)e^{in\theta}\), with \(\sum|b_n|^2\le C m\). For \(n\ge m+1\), the bound on \(|b_{\pm n}|\) is \((1+\|b\|_2)D c^n/n!\), with \(Dc^{m+1}/(m+1)!<1/8\). Set \(T_0=2s\) and \(T_j=2^jT_0\) through the first radius beyond \(G\). We first treat large \(A\); the earlier size-only bound handles any bounded range by an absolute constant. [Uniform coefficients and guard](191-all-size-planar-list.md)

For \(T=T_j\) in the near range, choose a reporting circle of radius \(r_j\in[T,T+2\pi]\). For the annulus from \(r_j\) to \(r_{j+1}\) choose a radial segment at an angle depending on the data. The intervening circles connect these segments into one path. In the far range we will use a single ray for all the annuli.

**Starting values in the near range.** In every interval \([t,t+2\pi]\) used here there is an \(r\) such that
\[
  \left|\frac1{2\pi}\int U(r,\theta)\,d\theta\right|
       =|J_0(r)+b_0H^{(1)}_0(r)|\ge c_1/\sqrt r.
\]
Indeed choose two points whose phases \(r-\pi/4\) are a multiple of \(\pi\) and an odd multiple of \(\pi/2\), respectively. The two ratios \(J_0/H_0^{(1)}\) differ by at least \(1/2\) at large radius, and \(|H_0^{(1)}(r)|\ge c_2/\sqrt r\). One ratio has distance at least \(1/4\) from \(-b_0\). At the selected radius there is an angle with this lower bound on the total pressure. If \(r\le2T\) and \(B(2T)\ge4\), the triangle inequality already gives the stronger bound \(\|U(r)\|_2\ge B(2T)-2\ge B(2T)/2\). Consequently we may choose a point where \(|U|\ge c_3 B(2T)/\sqrt T\). Use \(t=T\) to select \(r_j\) and an angular starting value. Use \(t=3T/2\) to select a radius \(r_*\) and angle \(\theta_*\) for the radial segment. [Zeroth-order asymptotics](https://dlmf.nist.gov/10.17)

**Counting near zeros and summing over radii.** On each circle and radial segment the number of trace zeros of \(U\), counted with multiplicity, is at most
\[
        C\left(T+\log B(T/2)-\log B(2T)\right).                 \tag{2}
\]
For the analytic upper bound, the harmonic lift \(e^v U(x)\) in three real variables has squared integral at most \(C T^3e^{CT}B(T/2)^2\) on balls of radius \(T/8\) about points \((x,0)\) with \(0.8T\le|x|\le2.3T\). This follows by integrating the circular means first. Interior harmonic derivative estimates on smaller concentric balls give order-\(n\) derivatives of \(U\) bounded by \(n!(C/T)^n e^{CT} B(T/2)\). These estimates also follow by differentiating the ball Poisson kernel after the interior mean-value bound. The Taylor series therefore extend \(U\) to complex spatial polydisks of radius \(\epsilon T\) with the same supremum bound up to an absolute factor. On overlaps the extensions agree by analyticity.

For the angular trace this gives \(\sup|U|\le C e^{CT}B(T/2)\) on the rectangle centered at its starting angle with real half-width \(\pi+1\) and imaginary half-width a small absolute \(\epsilon'\). Complex-angle parametrization changes the spatial coordinates by at most \(C r_j\epsilon'\) from the real circle. For the radial trace use the variable \(z=(r-r_*)/T\) on a rectangle centered at zero of real half-width \(0.65\) and the same small imaginary half-width. The desired segment lies in \(|z|\le0.55\). In either fixed rectangle a conformal map to the disk taking the starting point to zero puts the compact real target in a subdisk of fixed radius less than one. Jensen's formula bounds its total zero order by an absolute constant times the logarithm of the supremum divided by the starting modulus. The extra \(O(\log T)\) from the starting value is absorbed in \(CT\). This proves (2).

Use these tests for all \(T_j<C_4m\), with a large fixed \(C_4\), plus the joining circle at the first \(T_j\ge C_4m\). The sum of the \(T_j\)'s is \(O(m)\). The sum of the log differences telescopes, since \(T/2\) and \(2T\) are the preceding and following dyadic scales. Its upper bound is \(2\log B(T_0/2)\) by monotonicity and \(B\ge1\). Circles and segments together thus cost \(O(m+\log B(s))\).

**One ray for all the far annuli.** Parseval and the real-radius coefficient estimates give mean \(|w|^2\le C m/r\) for \(r\ge 2(m+1)\). On each far shell choose \(r_{*,j}=3T_j/2\). The normalized angular measure on which \(|w(r_{*,j},\theta)|>1/2\) is at most \(C'm/T_j\). The sum over these dyadic radii is strictly less than one for \(C_4\) large enough. Choose a single angle outside the union. The ray at that angle joins the last near circle and continues through the guard. At every far starting radius the analytic radial trace of \(h=|w|^2-1\) satisfies \(|h|\ge3/4\).

On the complex disk \(|z-r_{*,j}|\le0.85T_j\) write the two factors in \(h+1\) as the outgoing Hankel series and its conjugate continued with incoming Hankel functions. The exponentials \(e^{iz}\) and \(e^{-iz}\) cancel. At orders through \(m+1\) the normalized Hankel bound is
\[
    |\sqrt z\,e^{\mp iz} H_n^{(1,2)}(z)|\le C\exp(C(n^2+1)/|z|).
\]
Here \(\Re z>0\). It follows directly by integrating the normalized Bessel equation along the horizontal ray to infinity. Beyond \(m+1\) the factorial-times-Hankel majorants from the adjacent-order recurrence have successive ratio at most \(c/(n+1)+2c/|z|<1/2\). Applying the coefficient bound and summing gives \(\log^+|h|\le C(\log(2+m)+m^2/T_j)\). The root count on \([T_j,2T_j]\), including endpoints, has the same bound by Jensen. These intervals cover the whole far ray in the guard, also when the joining circle was chosen in \([T_j,T_j+2\pi]\). Their total cost is \(O(m+\log^2(2+m))=O(m)\). [Radial modulus and the Volterra estimate](193-ray-count.md)

Taking \(b=r_0\) gives \(b^2=O(A^2)\) and proves (1). For the uniform estimate take \(s=2048A\). On the positive radius \(s\), the first two normalized Hankel orders are absolutely bounded. The recurrence bounds each through \(m+1\) by \(C(1+2(m+1)/s)^{m+1}\). The low-order coefficient sum is \(O(m)\). For each higher order use the factorial coefficient bound and the same adjacent-order majorant, whose ratio is at most \(c/(n+1)+2c/s<1/2\). Thus \(\log B(2048A)\le C m\log(2+A)\). With \(m=O(A^2)\) this proves the claimed connected-member bound. [Hankel recurrence](https://dlmf.nist.gov/10.6)

The argument counts connected members even when other members of the same list have arbitrarily many material components. For a disconnected rival, identifying one exposed wall determines only one material component. Another component can lie behind the first one and the native disk, or have a closed wall in one annulus that surrounds neither disk nor test path. A bound on all connected candidates still permits a second connected candidate at one prescribed incidence.

## A quadratic bound for connected candidates that miss true material

At most \(C A^2\) connected matching solids fail to contain the entire true obstacle. Consequently at most \(1+C A^2\) inclusion-minimal members of the full list are connected. The exception in this deduction is the true solid itself when connected. The quadratic bound also applies to all connected candidates outside the surrounding case above, even if some of them contain the true material.

Only the first reporting circle is needed for this statement. Choose \(b\in[2048A,2048A+2\pi]\) by the zeroth-order test so that at some angle \(|U(b,\theta)|\ge c B(b)/\sqrt b\). We show
\[
     \sup_{|\Im\theta|\le1}|U(b,\theta)|\le e^{C A^2}B(b).       \tag{3}
\]
This estimate is relative to the field on this very circle. A large low-order mode can increase both sides without increasing the number of possible wall germs.

To prove (3), retain the forcing estimate of the native Fourier argument before replacing every low Hankel order by the largest one. In its notation \(c=64A\), \(M=\lceil c^2\rceil\), \(N=16M\), \(E=\|g\|_2\). Absorption gives \(E\le2\|g_{\rm low}\|_2\), where the forcing uses only the incident plane and the first \(N\) orders of \(w\) and their first radial derivatives in \(2A\le r\le3A\). For \(1\le n\le N\), Nicholson monotonicity in order and the recurrence give \(|H_n'(r)|\le (1+n/r)|H_n(r)|\). Integration of this logarithmic derivative bound gives
\[
     \frac{|H_n(r)|}{|H_n(b)|}
            \le e^{b-r}(b/r)^n\le e^{C N}.
\]
Order zero and its derivative satisfy the same coarse bound by the fixed-order real asymptotics and positivity of \(|H_0(b)|\). On the reporting circle each \(|b_j H_{|j|}(b)|\le B(b)\) by Parseval. The cutoff and collar volume factors are polynomial in \(A,N\), as are the number of low orders and the derivative multiplier there. Thus \(E\le e^{C N}B(b)\). [Cutoff, absorption and conormal bounds (1)–(3)](191-all-size-planar-list.md)

For \(|j|=n\) above \(16\lceil b^2\rceil\), the alternating Bessel series gives \(J_n(c)/J_n(b)\le 2(c/b)^n\). The same adjacent-order Wronskian estimate used at \(c\), now at \(b\) and these larger orders, gives \(|H_n(b)J_n(b)|\le 2/n\). The conormal bound \(|q_{\pm n}|\le 2^{2M+n+4}E\) and Wronskian formula \(|b_{\pm n}|=(\pi c/2)J_n(c)|q_{\pm n}|\) therefore bound the high-order trace in the unit strip by
\[
             Cc\,2^{2M}E\sum_{n>16\lceil b^2\rceil}(2 e c/b)^n/n.
\]
The ratio is below one since \(b\ge32c\). Each of the remaining \(O(b^2)\) orders costs at most \(B(b)e^{16\lceil b^2\rceil}\) there, and the incident wave costs at most \(e^{b\sinh 1}\). Since \(b^2,N=O(A^2)\), this proves (3).

The same fixed-rectangle Jensen bound now counts at most \(C A^2\) zeros on this single circle with multiplicity. Candidates inside it cost another \(O(A^2)\) by the deletion argument. Every candidate whose entire wall surrounds it contains the native solid. Omitting these surrounding candidates proves the assertion. In particular the possible extra logarithm in the full connected count can only come from candidates that contain a disk of radius at least \(2048A/k\) around the native center.

## Why the measured pressure enters the bound

The logarithm in the size-only result cannot be removed by bounding the reporting-circle pressure more sharply from just the coefficient envelope and optical identity in the proof. For integer \(A\) take \(s=2048A\) and \(N=16(64A)^2\). In the outgoing series keep just \(b_N=-i^N\). Its outgoing-to-incoming energy balance holds in each angular order, its squared coefficient norm is one and all coefficients above the low-order threshold \(N\) are zero. At radius \(s\) its modulus is \(|H_N^{(1)}(s)|\). For \(t\in[\log(N/s),\log(2N/s)]\), Nicholson's integrand has
\[
 2s\sinh t\le2N,\qquad K_0(2s\sinh t)\ge e^{-4N},\qquad
 \cosh(2Nt)\ge (N/s)^{2N}/2 .
\]
The middle bound follows by integrating the real exponential representation of \(K_0\) over \([0,1]\). Hence
\[
   \log |H_N^{(1)}(s)|\ge N\{\log(32A)-2\}
                      +\tfrac12\log(4\log 2/\pi^2).
\]
This formal field reaches the \(A^2\log A\) order in \(\log B(s)\). It produces no zero wall. The modulus of its one Hankel term is strictly decreasing in the radius, so all possible zeros of the total lie on one circle. On such a circle \(e^{ir\cos\theta}\) and a nonzero constant times \(e^{iN\theta}\) cannot agree on an arc, as their logarithmic angular derivatives differ. The example leaves open a purely quadratic bound for physical connected candidates. [Integral for the modified Bessel function](https://dlmf.nist.gov/10.32.E9)
