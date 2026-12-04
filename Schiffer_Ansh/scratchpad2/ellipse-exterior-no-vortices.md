# A zero-free exterior for the 2:1 ellipse with one traveling plane wave

Let \(D=\{x^2+4y^2\le1\}\) be the filled sound-soft ellipse, let \(k=6851763375/10^9\) and illuminate along its major axis by \(e^{ikx}\). The actual outgoing exterior solution \(U\) has **no exterior zero**. With \(p(u,\theta)=(a(u)\cos\theta,b(u)\sin\theta)\), \(a=(3e^u+e^{-u})/4,\ b=(3e^u-e^{-u})/4\), the following conservative bounds hold:

| Region | Certified lower bound |
|---|---|
| \(0<u\le1\) | \(|U(p(u,\theta))|>0.12694u\) |
| \(1\le u\le 9/4\) | \(|U(p(u,\theta))|>0.17467\) |
| \(|p|\ge25/4\) | \(|U(p)|>0.010710877\) |
| True wall \(u=0\) | \(|\partial_\nu U|>0.12694\) |

Here \(b(9/4)>25/4\), so the regions cover the entire exterior. These bounds apply to one fixed actual incident direction and one moderate wavenumber near the fourth Dirichlet frequency. For comparison the verified disk example at \(kR=8\) has \(|U|>0.045\min(1,r-1)\). [Disk calculation](disk-eight-zero-free-exterior.md)

## 1. Inputs, normalization and physical transfer

Write \(T=e^{ikx}+(i/4)\sum_{j=1}^{96}g_j H_0^{(1)}(k|p-y_j|)\) for the trial with the frozen hexadecimal source positions and strengths from the [physical gradient and infinite-exterior certificate](ellipse-gradient-transfer.md). That certificate bounds \(|U-T|<9.095\,10^{-10}\) and \(|\partial_v(U-T)|<3.980\,10^{-8}\) for every real unit direction on the closed exterior. Its angular multipole calculation gives the quoted infinite-region bound for \(U\). The strengths have \(\sum|g_j|<60\) and all sources lie in the confocal ellipse of parameter \(e^u=.71\).

The finite computation bounds \(T\) on \(1\le u\le9/4\), and on \(0\le u\le1\) bounds the smooth divided function
\[
          W(u,\theta)=[T(p(u,\theta))-T(p(0,\theta))]/u,
          \qquad W(0,\theta)=\partial_u T(p(0,\theta)).
\]
Since \(U=0\) at \(u=0\), integrating the physical gradient error on the very same confocal ray shows
\[
            |U(p(u,\theta))/u-W(u,\theta)|
                      \le a(1)\,3.980\,10^{-8}\qquad(0<u\le1).
\]
At the wall \(p_u(0,\theta)=(\cos\theta/2,\sin\theta)\) is normal and has length at most one. Reflection symmetry of the *true* total about the major axis reduces the test to \(0\le\theta\le\pi\), regardless of tiny roundoff asymmetries in the frozen trial.

## 2. Analytic interpolation without tiny cells next to the wall

Use a real uniform grid of step \(h=1/128\) in \(u\), \(t=\pi/512\) in \(\theta\). Twelve-node interpolation on each cell uses the offsets \(-5,\ldots,6\) in each coordinate. All real \(u\) sampled, including padding, lie in \([-.05,2.30]\). In either pure variable allow a complex disk of radius \(d=1/8\). For \(W=\int_0^1T_u(p(su,\theta))\,ds\) allow a further \(1/100\) in \(u\) for a Cauchy derivative. We show \(|T|<10^5\) on every such complex continuation and hence \(|W|<10^7\) on the pure disks.

Put \(w=e^{u+i\theta},\ w_\#=e^{u-i\theta}\) as independent characteristic coordinates. For a physical source \(y_j\), identified with a complex number, factor its projected difference as
\[
         (3w+w^{-1})/4-y_j=(3w/4)(1-v/w)(1-v'/w).
\]
Both roots have modulus at most .71. This follows from the Joukowski map on the exterior of the circle of radius .71: its image is exactly the exterior of the enclosing confocal ellipse, and its derivative there has no zero. The second projected difference has the conjugate roots. The distance \(\rho\) is the branch of the square root of the product of these two differences equal to the positive real distance on the real section.

Around real parameters \(u_0,\theta_0\), write \(\delta=1/8+1/100,\ \beta=.71e^{.05},\ l=\beta(e^\delta-1)/(1-\beta)\). Each unit factor \(1-v/w\), and each of its three companions, changes by relative distance at most \(l<1\), since \(|v/w_0|\le\beta\). The factor from \(w w_\#\) supplies \(e^{u-u_0}\) in \(\rho/\rho_0\). The four square-root factors therefore give \(|\rho|\ge \rho_0 e^{-\delta}(1-l)^2\) and \(|\arg\rho|\le\delta+2\arcsin l<\pi/2\), uniformly on the actual branch. Here \(\rho_0\ge a(-.05)-(3\cdot.71+1/.71)/4\): the minimum support-function gap of two confocal ellipses is the difference of their major semiaxes, by writing their supports as \(\sqrt{b^2+c^2 n_x^2}\). The checker obtains \(\Re(k\rho)>.08\).

In physical complex coordinates, \(|\Im\rho|\le|\Im p|\) follows by squaring \(\rho^2=(p-y)\cdot(p-y)\) and using Cauchy–Schwarz on its real and imaginary vectors. Both projected coordinates move by at most \(a(u_0)(e^\delta-1)\), so the Euclidean complex norm of the physical displacement is at most this number by the parallelogram identity. The checker gets \(k|\Im p|<8\). For \(\Re z>0\) the order-zero real-integral representations for \(J_0,Y_0\) give
\[
              |H_0^{(1)}(z)|\le 2e^{|\Im z|}+\frac{2}{\pi\Re z}.
\]
Indeed \(J_0\) is the mean of \(\cos(z\sin s)\); the integral for \(Y_0\) has a mean of \(\sin(z\sin s)\) and \(-(2/\pi)\int_0^\infty e^{-z\sinh s}ds\). The compact strength bound proves the asserted \(T\) bound, including the incident exponential. [NIST DLMF, integral representations 10.9.1 and 10.9.7](https://dlmf.nist.gov/10.9#E7)

For the central Lagrange interpolant \(I\) on the 12 nodes, \(\|I\|<2\). If \(L\) denotes the linear chord between the two cell endpoints, \(\|(I-L)f\|<2\max_j|\Delta^2 f_j|\). Subtract the affine continuation of that chord; its difference from \(f_j\) at integer \(j\) is bounded by \(j(j-1)\max|\Delta^2 f|/2\). The checker verifies both constants by exact rational arithmetic: each cardinal weight has constant sign on the open cell, and the respective weighted sums of their absolute values are bounded in Bernstein coordinates after one subdivision. The real interpolation error for an analytic Hilbert-valued function bounded by \(M\) on the pure complex \(d\)-disks is at most \(MB (h/d)^{12}\), \(B=\prod_{j=0}^5(j+1/2)^2\). This is the real divided-difference remainder and the Cauchy derivative estimate; each paired node \(-j,1+j\) contributes at most \((j+1/2)^2\). Iterating the pure interpolants costs at most
\[
       MB\big[(h/d)^{12}+2(t/d)^{12}\big].
\]
This is below .001041 in the wall-normalized region and .00001041 in the ordinary region. For every cell, the tensor central interpolant differs from the tensor linear chord by at most \(\min(4D_u+2D_\theta,\,2D_u+4D_\theta)\), where the \(D\)'s are the largest respective pure second differences on this same 12-by-12 grid. These follow by telescoping the two interpolation operators in the two possible orders. Selecting the phase of the sum of the four corners, the least projected corner bounds every point of the tensor chord. The minimum projected margins after all interpolant errors are .1269594 and .1746902.

## 3. Nodal arithmetic and reproducibility

The checker starts from Arb enclosures at 320 bits. For each real Hankel argument, use degree-ten Taylor polynomials for \(H_0,H'_0\) on dyadic intervals of length \(1/64\), from exact interval seeds. The order-zero Bessel ODE generates the coefficients. The recurrence for derivatives and Nicholson monotonicity in order and in the real argument imply \(\sup_{z\ge1/2}|H_0^{(n)}(z)|\le |H_n^{(1)}(1/2)|\); the checker bounds both value and derivative remainder by \(10^{-12}\). Each stored binary64 seed coefficient \(c_n\) differs from the exact one by at most \(2\,10^{-14}64^n\). After summing eleven coefficients this contributes \(<2.3\,10^{-13}\) to the value and \(<8.5\,10^{-11}\) to the derivative, because differentiation multiplies the scaled coefficient errors by at most \(64n\). The sum of the absolute Taylor terms for each of \(H_0,H'_0\) is \(<3\), giving Horner roundoff below \(10^{-13}\) in the usual binary64 arithmetic (real multiply/add or a fused operation). The plane is evaluated by degree seven Taylor on the same grid with Arb-enclosed \(e^{ij/64}\) seeds. [NIST DLMF, Nicholson’s integral](https://dlmf.nist.gov/10.9#E30)

For clarity, bounds used for the binary64 geometry and the direct 96-term sums are as follows. Each stored trigonometric coordinate, semiaxis and \(k\) differs by \(<2\,10^{-15}\) from its Arb value. The semiaxes on the padded grid are \(<8\). Products for physical positions and first \(u\)-derivatives then have coordinate errors \(<2.5\,10^{-14}\). The source offsets have coordinate errors \(<3\,10^{-14}\), the real distance from squaring, summing and taking the square root has error \(<6\,10^{-14}\), and the kernel argument has error \(<10^{-12}\). Exact distances exceed .09 by the confocal support gap, and numerical arguments belong to the verified Taylor table. Here \(|H'_0|<2,\ |H''_0|<6\). The scalar radial rate \((p-y)\cdot p_u/|p-y|\) has error \(<2\,10^{-11}\) by normalized-vector perturbation, \(|p_u|<8\), and the same gap. With \(\sum|g|<60\) the point errors of \(T\) are \(<2\,10^{-10}\); direct evaluation of \(T_u\) at \(u=0\) is accurate within \(2\,10^{-7}\). In these sums even sequential real addition of the separate real and imaginary products has relative absolute-sum cost \(<5\,10^{-14}\). Dividing a difference of two \(T\) values by a nonzero mesh \(u\), \(|u|\ge1/128\), costs \(<5.2\,10^{-8}\).

The code reserves \(10^{-6}\) at every node. Thus a second difference has error at most \(4\,10^{-6}\), and the interpolant-to-chord loss plus the projected chord-point error costs at most \(25\,10^{-6}\). The subtracted \(30\,10^{-6}\) also covers binary64 error in the final comparisons. All computed grid moduli are below 100, all corner-phase sums in modulus exceed .1, and the inspected normalized inner products involve only a fixed number of operations. Run the [finite checker](ellipse-vortex-collar-check.py) with Python, NumPy and python-flint; in this checkout it also locates the bundled flint automatically. The [native-transfer and tail checkers](ellipse-gradient-transfer.md) use the same frozen trial.

## 4. Consequences and limitations

The definite-vortex count of this native generator is exactly zero. The stronger nonvanishing statement directly implies containment of every equal-column rival in \(D\): a path in the true exterior from infinity to an exterior point of a protruding rival must first meet a rival zero, contradicting the positive native modulus. This conclusion allows arbitrarily many rival components.

There is an explicit nonaxial incidence range at this same \(k\). It suffices that the angular distance \(\alpha\) to either major-axis direction be at most \(2\,10^{-7}\) radians. Here \(\alpha\ge0\), and the two major directions are equivalent by a half-turn. Let \(v=U_\alpha-U_0-(I_\alpha-I_0)\), the outgoing scattered-field difference. Its wall trace is \(-(I_\alpha-I_0)\). Differentiating the plane in its incidence angle and up to twice in the wall parameter gives \(F_0\le7\alpha,\ F_1\le56\alpha,\ F_2\le497\alpha\), since \(|p|,|p'|,|p''|\le1,\ k<7\). In the notation of the [native error estimate](ellipse-gradient-transfer.md), direct substitution gives \(P<2047\alpha,\ M_0<5438\alpha,\ A<232590\alpha\), hence \(|v|<5460\alpha\) globally and \(|\partial_e v|<238526\alpha\) for every real unit direction. For \(u\le1\), \(|p_u|\le a(1)<2.14\) and \(|\partial_e(I_\alpha-I_0)|\le7(1+7\cdot2.14)\alpha\); integrating from the zero wall gives \(|U_\alpha-U_0|<511000\alpha u\). On \(1\le u\le9/4\) the total difference is below \((5460+51)\alpha\) by the plane's amplitude estimate on this bounded region. At infinity use the scattered-field gap directly: for \(|x|\ge25/4\), \(|(U_\alpha)^s|\le|(U_0)^s|+M_0<0.989289123+5438\alpha<1\). All three margins stay strictly positive at the stated endpoints. This proof uses the single actual traveling wave at whichever one of these directions was chosen.

These conclusions persist in a common neighborhood of this wavenumber, direction and shape in the smooth topology. In a compact wall collar the pulled-back physical fields converge in \(C^1\) under small \(C^{2,\alpha}\) diffeomorphic perturbations, by exterior elliptic stability. The lower conormal bound and uniform \(C^1\) convergence give a common zero-free thin collar by integrating along the perturbed normals and projecting on the baseline conormal phase. On the remaining fixed compact exterior use the positive field lower bound; at infinity use the uniform outgoing decay for nearby shapes and waves (a fixed outer-sphere trace representation suffices). Thus nonsymmetric nonanalytic perturbations with one marked nonanalytic wall germ give full uniqueness there. Indeed a strictly buried rival extends analytically across the true wall, so a \(C^2\) true zero arc there would itself be analytic. Proper nested contact is excluded by the standard contact theorem. [Catalogue and contact deductions](vortex-budget-for-the-wall-catalogue.md)

## 5. An explicit rectangle in incidence and frequency

For the *unmodified* ellipse the entire exterior is zero-free for each physical wave with
\[
       |\kappa-6.851763375|\le5\,10^{-9},
       \qquad \operatorname{dist}(\arg d,\{0,\pi\})\le10^{-7}.
\]
Set \(\xi=|\kappa-k|\), \(\alpha=\operatorname{dist}(\arg d,\{0,\pi\})\). For incidences near the negative major axis first rotate coordinates by \(\pi\), which preserves the ellipse. In these coordinates keep the same 96 coefficients and positions but evaluate the trial at the actual \(\kappa,d\). For every \(6.8<\kappa<7\), all physical-error bounds of the baseline proof hold with the same linear upper bounds in \(F_0,F_1,F_2\); they use only \(\kappa<7,\ \kappa/32>.2\), and the unchanged ellipse.

On the physical wall, \(r=|p-y_j|\) satisfies \(.09<r<2,\ |r'|\le1,\ |r''|\le13\). For \(H=H_0^{(1)}\) and \(\kappa r>1/2\), the energy and Bessel ODE give \(|H|,|H'|<2,\ |H''|\le6,\ |H'''|\le22\). The \(\kappa\)-derivative of the outgoing kernel is \(rH'(\kappa r)\). Its first two wall derivatives are bounded by 86 and \(13\cdot86+2\cdot7\cdot6+2\cdot49\cdot22=3358\), from the product rule. The incident frequency derivative is \(i(p\cdot d)e^{i\kappa p\cdot d}\), with its first two wall derivatives bounded by 8 and 71. Consequently the residual costs, in addition to the fixed-baseline errors, are at most \((62,1300,51000)\xi+(7,56,497)\alpha\) in orders zero, one and two. Substituting these frequency coefficients in the same transfer formulas adds \(M_0<102862\xi\), global field error \(<103505\xi\) and global directional derivative error \(<4526662\xi\).

For \(0\le u\le1\), the spatial gradient of the *trial's* frequency derivative has norm in any real unit direction at most 2100: use \(|p|\le2.14,\ r\le3.14\) in \(|H'+\kappa r H''|\) and \(\sum|g|/4<15\). Only the incident plane varies with angle. The baseline wall-normalized projection loses at most \(511000\alpha+9700000\xi\), and the axial baseline physical-gradient transfer costs less than \(10^{-7}\) after integration on the ray. This leaves positive modulus even at the stated endpoints. On \(1\le u\le9/4\) the trial frequency derivative has magnitude below \(8+15\cdot9\cdot2<280\), using \(|p|<8\); the total losses are below \(5511\alpha+104000\xi+10^{-9}\). For \(25/4\le |p|\le25\), the frozen trial scattered modulus is at most \(0.989289122\); its frequency derivative costs at most \(15\cdot26\cdot2\,\xi\). Beyond 25 the raw source triangle is at most \(15\sqrt{2/(\pi\,6.8\cdot24)}<.938\), by order monotonicity up to the elementary order-\(1/2\) Hankel modulus. Add \(5438\alpha+102862\xi+10^{-9}\) for the new physical scattered error throughout the far region. Both bounds stay below the incident amplitude one. This verifies all radii on the stated rectangle without a second source solve.

**What worked.** Keeping the single native column, subtracting the small trial wall residual before dividing by the confocal distance parameter retained a positive margin all the way to the wall. The high-order interpolation uses only pure complex derivatives and treats cancellations between actual source coefficients directly.

**What failed.** A coarsely sampled phase winding at large radius produced apparent vortices when the incident plane traversed more than \(\pi\) between neighboring angular samples. The outgoing angular tail bound proves that those cells are zero-free. The ellipse calculation by itself establishes containment; strict burial of a general analytic host requires a separate obstruction. The neighborhood of shapes and waves obtained from stability has no numerical radius here.
