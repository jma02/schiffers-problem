# The same two axial receivers recover an unknown soft or hard prolate wall

The two large consecutive azimuth-zero degrees from [the arbitrary-focal-parameter axial proof](prolate-two-axial-modes-all-focal-parameters.md) suffice to identify **both** the confocal semimajor radius and an unknown homogeneous soft or hard label at either axial incident direction. The analogous off-axis proof uses the two consecutive azimuthal ground states, of orders $m,m+1$ chosen large depending on $kf$, and is discussed in §3. The selection of four fixed receivers, the two of each type, therefore covers every incident direction without changing the hardware.

## 1. Bounding the axial Neumann relative phase

Take $z=ka$, $c=kf$, $p=z^2-c^2$, $g=z/p$, $H_n=p|R_n^{(3)}|^2$, and let $\theta_n=\arg R_n^{(3)}$ be the soft phase lift of the previous proof. Then $\theta'_n=1/H_n$. Define $D_n=\arg (R_n^{(3)})'$ using the continuous lift $D_n=\theta_n+\delta_n$, where differentiation is in $z$ and

$$\delta_n=\frac\pi2+\arctan(gH_n-H'_n/2)\in(0,\pi).$$

Indeed $(R_n^{(3)})'/R_n^{(3)}=(H'_n/2-gH_n+i)/H_n$. On a confocal hard wall the positive metric factor in the normal derivative cancels, so its normalized receiver is $E_n^H=-\exp(-2iD_n)$, with the same incident weight $4\pi i\bar\Phi_{n0}(d)/k$ as for the soft reading $E_n^D=-\exp(-2i\theta_n)$. Neither outgoing complex factor or derivative vanishes, by the Wronskian. [Prolate separation](https://dlmf.nist.gov/30.13) · [radial Wronskian](https://dlmf.nist.gov/30.11)

Let $G=\theta_N-\theta_{N+1}$ and $G_H=D_N-D_{N+1}$. In the outer range $z\ge b=100(1+c)$ of the previous proof the signed Volterra argument also gives $-H_N'>0$ and $-(H_{N+1}-H_N)'>0$. For clarity, on $0<s<T_N$ the individual source is bounded below by $C N^2 s/(4+s^2)$ and the difference source by $C\Delta\lambda s/(4+s^2)$. Multiply these bounds by $s e^{-zs}$ and integrate over $(0,1/z)$ to get lower bounds respectively of order $N^2/z^3$ and $\Delta\lambda/z^3$. For the tail replace $e^{-(z-b')s}$ by $s e^{-(z-b')s}$ in the estimates of §2 there. On $s\ge T_N$ the latter factor is at most $T_N e^{-(z-b')T_N}$ for large $N$. Hence the absolute errors are at most $T_N e^{-zT_N/4}$; enlarging $N$ absorbs them uniformly on $z\ge b$. It follows there that

$$\pi/2+\arctan(1/(2z))\le \delta_N<\delta_{N+1}<\pi,$$

since $H_N\ge1/2$. In the core write $S_n=|R_n^{(3)}|^2$. The unscaled radial equation gives $(pS_n')'=2p|(R_n^{(3)})'|^2+2(\lambda_n-z^2)|R_n^{(3)}|^2>0$ for $c<z\le b$. Consequently $gH_n-H_n'/2=-pS_n'/2\ge -p(b)S_n'(b)/2\ge1/(2b)$ on that whole interval. Both shifts lie in the shorter interval $(\pi/2+\arctan(1/(2b)),\pi)$ up to a harmless non-strict lower endpoint.

The preceding soft proof gave $|G|\le\varepsilon_N=O(e^{-\gamma N\log N})$ on $(c,b]$, $G$ strictly increasing on $[b,\infty)$ to $\pi/2$, and $G(N/2)>2\varepsilon_N$. Choose $N$ sufficiently large. In the core the shorter interval for both shifts gives $-\pi/2<G_H=G+\delta_N-\delta_{N+1}<\pi/2$. Between $b$ and $N/2$, the lower bound on $\delta_N$ leaves at least $\arctan(1/N)>\varepsilon_N$ in the lower endpoint comparison, and the opposite bound follows since $\delta_N<\delta_{N+1}$. Above $N/2$ use $0<G<\pi/2$ and $0<\delta_{N+1}-\delta_N<\pi/2$. Thus in one consistent pair of lifts

$$-\pi/2<G_H(z)<\pi/2,\qquad -\varepsilon_N\le G(z)<\pi/2\quad(c<z<\infty). \tag{1}$$

## 2. Two equal normalized readings fix the shell oscillation index

For each mode, an equality at two different radii determines a nonzero real radial solution satisfying the nominated physical boundary conditions at both ends of that shell. Explicitly rotate the real and imaginary parts of $R^{(3)}$ so the chosen real solution vanishes at radial angle $\alpha$ modulo $\pi$. Its derivative vanishes at $D_n=\alpha$ modulo $\pi$ as well. Interior zeros are counted by the strictly increasing $\theta_n$ and the inequalities $\theta_n<D_n<\theta_n+\pi$.

If both ends are hard, $D_n(z_2)-D_n(z_1)=j_n\pi$ for $z_2>z_1$. The first possible zero after $z_1$ occurs at $\theta_n=D_n(z_1)$ and the last before $z_2$ occurs at $D_n(z_2)-\pi$, so there are exactly $j_n$ interior zeros when the readings agree, including the case of none. The two common hard returns would make $(j_N-j_{N+1})\pi=G_H(z_2)-G_H(z_1)$; (1) forces $j_N=j_{N+1}$.

If one end is soft and one hard, write $D_n(z_H)-\theta_n(z_D)=l_n\pi$. The two common readings yield $(l_N-l_{N+1})\pi=G_H(z_H)-G(z_D)$. By (1) and $\varepsilon_N<\pi/2$, only zero is possible. If $z_D<z_H$ the interior zero count is $l_n-1$, the lower endpoint itself being a soft zero. If $z_H<z_D$ it is $-l_n$, with the arriving soft zero excluded. Thus the two separated radial solutions again have identical interior zero counts. If $z_D=z_H$, already one mode contradicts $0<\delta_n<\pi$.

On a fixed nondegenerate shell with fixed soft or hard conditions at each end both modes at $m=0$ obey the very same regular Sturm–Liouville problem $-(pR')'-z^2 R=-\lambda_n R$. Distinct eigenvalues $-\lambda_N$ and $-\lambda_{N+1}$ cannot have eigenfunctions with the same interior zero count. Together with the preceding soft-soft theorem this excludes every collision of radius or label.

## 3. Off-axis phases and a fixed bank

For nonaxial incidence choose consecutive high azimuthal ground modes $(m,m),(m+1,m+1)$ so both angular weights are nonzero at every nonpolar direction. Take $m$ large enough that $m(m+1)>c^2$ and the separation numbers are strictly ordered, as follows already from the disjoint min–max bounds when $2(m+1)>c^2$. In [the nonnegative Laplace formula](prolate-two-mode-radius.md) both the $1/p$ and $1/p^2$ potential coefficients increase between these two modes. Thus $H_{\rm hi}>H_{\rm lo}\ge1$ and $-H_{\rm hi}'>-H_{\rm lo}'>0$ on all $z>c$. The regular/irregular focal endpoint directions are still $\pi/2$ modulo $\pi$ in each order, and the outgoing degrees differ by one. Continuation to $c=0$ now gives $0<G<\pi/2$ everywhere. The two shifts obey $\pi/2<\delta_{\rm lo}<\delta_{\rm hi}<\pi$, so again $-\pi/2<G_H<\pi/2$. The same shell zero counting applies, also for two soft ends by strict half-turn relative phase. The radial shell operators are now $-(pR')'+(m^2c^2/p-z^2)R$; the larger azimuthal order raises every ordered eigenvalue of the same fixed separated boundary problem, while the required eigenvalue $-\lambda$ strictly decreases. Equal oscillation indices are therefore impossible. This is the nonaxial comparison proposed independently by the wavefront branch. At the poles use the previous two zonal modes, whose incident weights stay nonzero by regularity. The combined four receivers can be fixed once for each known $c$.

**What worked.** The derivative of a hard scattering phase need not be monotone. Instead the Dirichlet-to-Neumann phase shift always lies strictly between zero and $\pi$, making the Neumann shell oscillation index exactly recoverable at any hypothetical return. Uniform bounds on the *relative* derivative phases forbid the two modes from choosing different indices.

**Where it stops.** One entire wall of a confocal prolate spheroid carries an unknown common label. Unknown foci, nonconfocal competitors and spatially varying boundary conditions on one wall are outside this two-mode theorem. No low angular degree or experimental noise floor is asserted at large focal parameter.
