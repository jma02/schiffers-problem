# Can a superposition cancel the scattering of two plane waves?

Fix $k>0$ in $\mathbb R^N$, $N\ge2$. For an integrable density $g$ on the unit sphere let
$$
        H_g(x)=\int_{S^{N-1}} e^{ik\theta\cdot x}g(\theta)\,dS(\theta),
             \qquad e_d(x)=e^{ikd\cdot x}.
$$
Let $D$ be any nonempty bounded sound-soft obstacle with $C^2$ boundary and connected exterior. We allow disconnected material and any interior eigenvalues. Write $F_Dg$ for the far field for $H_g$, and $F_D\delta_d$ for the far field for $e_d$.

**Theorem.** For distinct directions $a,b$ and constants $A,B$ not both zero, consider
$$
               A F_D\delta_a+B F_D\delta_b+F_Dg=0 .               \tag{1}
$$

* If $|A|\ne|B|$, (1) is impossible for every integrable density $g$. This includes one plane wave and includes unequal weights on opposite directions.
* If $|A|=|B|$ and $b\ne-a$, (1) is impossible for every real analytic density $g$, complex values allowed.
* For equal absolute weights on opposite directions there are examples of (1) with a constant density and a strictly convex analytic obstacle.

For example **a column of the far-field kernel never belongs to the range of the far-field operator on $L^2$**, even at Dirichlet eigenvalues. Any two nonopposite columns are independent modulo the range on real analytic densities. The assertion concerns exact equality. It gives no separation from the closure of the range.

Equation (1) concerns one obstacle and a cancelling incident wave. Equality of two columns *between different obstacles* does not by itself give (1). The point for the two-wave problem is that even iterating the far-field operator will never put a measured column in a finite-dimensional invariant space. We make that consequence precise below.

## 1. Projection along a plane wave

Put $u=A e_a+B e_b+H_g$. By Rellich's lemma and the boundary condition, (1) is equivalent to $u=0$ on $\partial D$. Interchange the labels if necessary so $A\ne0$. Choose a unit vector $\ell$ perpendicular to $a-b$ and linearly independent of $a$. In the nonopposite case take $\ell=(a+b)/|a+b|$. Write
$$
                 \sigma=a\cdot\ell=b\cdot\ell,\qquad c=a\cdot b<1 .
$$
In the nonopposite case $0<\sigma<1$. For a single wave use any auxiliary $b\ne a$.

If the trace were zero, we could choose $x_0\in\partial D$ so the normal has nonzero dot product with $a$ and $(A e_a+B e_b)(x_0)\ne0$. To justify this only the case of equal absolute weights needs attention. The zeros of the plane sum are then parallel hyperplanes perpendicular to $a-b$. On a connected boundary component the open set of normals not perpendicular to $a$ is nonempty by maximizing $a\cdot x$, and is not the whole component by maximizing $\ell_0\cdot x$ for a unit $\ell_0\perp a$. Were this open set contained in the hyperplanes, on it the absolute normal dot product with $a$ would be the same positive constant $|(a-b)\cdot a|/|a-b|$. By continuity the set would also be closed, a contradiction.

In the complex variables $s,t$ put
$$
 \begin{aligned}
      U(s,t)&=u(x_0+s\ell+t a)
               = e^{ik\sigma s}P(t)+h(s,t),\\
      P(t)&=\alpha e^{ikt}+\beta e^{ikct},\qquad
      \alpha=A e_a(x_0),\quad\beta=B e_b(x_0),\\
      h(s,t)&=H_g(x_0+s\ell+t a),\qquad
      U^\#(s,t)=\overline{U(\bar s,\bar t)} .
 \end{aligned}                                                      \tag{2}
$$
The functions are entire by compactness of the sphere. At each real $s$ near zero there is a real $t$ near zero giving a common zero of $U,U^\#$ by the graph property of the wall. We will use their **complex** common zeros at real $s$ far from this initial interval.

For all real $s$ every common zero lies in $|\Im t|<M$ for a fixed $M$. Indeed for $\Im t=-T$ with $T>0$, divide by $e^{kT}$. The absolute value of the first term is $|\alpha|>0$, the second is $|\beta|e^{-k(1-c)T}$, and the remaining term is bounded by
$$
              \int |g(\theta)|e^{-kT(1-a\cdot\theta)}\,dS(\theta)
                                      \longrightarrow0 .           \tag{3}
$$
The singleton $\{a\}$ has surface measure zero. In the opposite half use $U^\#$. This also proves that neither function is identically zero in $t$ for any real $s$.

Inside that strip, $h$ and $h^\#$ tend to zero uniformly as $|s|+|\Re t|\to\infty$ with real $s$. In fact $s\ell+(\Re t)a$ then goes to infinity. The Fourier transform of an integrable spherical density goes to zero there: approximate in $L^1$ by polynomials on the sphere, rotate a real frequency to the polar axis, and apply the one-dimensional Riemann–Lebesgue lemma to each monomial. Only finitely many monomials of bounded degree occur after rotation, with bounded coefficients. Bounded imaginary displacement multiplies the density by a member of a compact family of continuous functions, so a finite-net argument gives uniformity. The same proof applies to $h_t$.

Here is the elementary continuation principle we will use. Suppose in a fixed bounded rectangle in the $t$ plane there is no common zero on the boundary for any real $s$, for two holomorphic functions as above. If there is a common zero inside for all $s$ in a real interval, then there is one for **every** real $s$. The parameter set is closed by compactness. Near a parameter with a common zero, put disjoint small disks about its finitely many common zeros, with the first function nonzero on each disk boundary. All common zeros in the rectangle for nearby real parameters are in these disks. On each disk the product of the second function over the roots of the first, with multiplicity, is holomorphic in the parameter near the given one. For instance its power sums are contour integrals of powers of the second function times the logarithmic derivative of the first, so Newton's identities give the product. The product over all disks vanishes exactly when there is a common zero nearby. Therefore every accumulation point of the set belongs to its interior by holomorphic uniqueness. The nonempty interior is both open and closed in $\mathbb R$, as asserted. No graph of a root beyond the initial arc is assumed.

For $|A|\ne|B|$ the two functions $P(t)$ and $\overline{P(\bar t)}$ cannot vanish together. Indeed equality of the two term magnitudes in both equations would require $|\alpha|=|\beta|$. On the closed strip the sum of the two moduli is uniformly bounded below: it is periodic in $\Re t$ with period $2\pi/(k(1-c))$ and the imaginary part is bounded. The factors in $s$ in (2) have modulus one for real $s$. By decay the common zeros must therefore have $|s|+|\Re t|$ bounded. A sufficiently large rectangle and the continuation principle contradict this bound on $s$. This proves the first assertion.

## 2. Equal amplitudes in nonopposite directions

Now the zeros $t_j$ of $P$ are real, simple, equally spaced and independent of $s$. Take vertical sides $\Re t=T_\pm$ at midpoints of successive zeros, chosen sufficiently far in each direction. On these sides within the strip $|P|$ has a positive lower bound independent of which midpoint was used, and the errors are small for every real $s$. With horizontal sides $\Im t=\pm M$ as above we obtain a rectangle containing zero without any common zeros on its boundary.

If some $h(s,t_j)$ vanish identically in $s$ for zeros in this rectangle, divide both $U,U^\#$ by the product of the corresponding $t-t_j$. These divisions are holomorphic and affect no boundary point. The original common zeros near $(0,0)$ persist because $P(0)\ne0$. The divided functions therefore have a common zero in the rectangle for every real $s$.

As $s\to+\infty$, (2) and uniform decay put every original common zero in small disjoint disks about the $t_j$. On each such disk $U$ has just one root, with multiplicity, by Rouché's theorem. A divided-out root is consequently absent after division. At a remaining common root, conjugation gives another root of $U$ in the same disk, so the root is real. We show this is impossible along the whole positive tail.

For a remaining index $j$ the analytic density gives, for some $\mu_j>0$,
$$
       h(s,t_j)=s^{-\mu_j}
              \big(c_{j,+}e^{iks}+c_{j,-}e^{-iks}+o(1)\big),
                            \qquad s\to+\infty ,                 \tag{4}
$$
with the coefficients not both zero. Here is a proof including why a leading order exists. Slice the sphere by $v=\theta\cdot\ell$. The integral becomes
$$
           \int_{-1}^1 e^{iksv}(1-v^2)^{(N-3)/2} b_j(v)\,dv ,
$$
where $b_j(v)$ integrates $g(\theta)e^{ik\theta\cdot(x_0+t_j a)}$ at $\theta=v\ell+\sqrt{1-v^2}\,\eta$ over unit $\eta\perp\ell$ with sphere measure, a sum over two signs when $N=2$. This function is real analytic even at the endpoints. In tangential coordinates there, termwise integration of a convergent power series kills odd total degrees by $\eta\mapsto-\eta$. Since $h(s,t_j)$ was not identically zero, $b_j$ is nonzero as a function, hence has finite vanishing orders $m_\pm$ at the two ends. The leading powers are $s^{-\mu_\pm}$ with $\mu_\pm=(N-1)/2+m_\pm$. Keep the smaller exponent in (4), or both terms for a tie.

For detail, in inward distance $v'$ from an endpoint, the amplitude starts with $C\,(v')^{\mu-1}$, $C\ne0$. Insert a smooth cutoff equal to one near zero. Subtract $(v')^{\mu-1}e^{-v'}$ times a polynomial agreeing through sufficiently many Taylor coefficients of the analytic factor, with constant term $C$. On the half-line the remainder has arbitrarily many prescribed integrable derivatives with zero lower boundary terms by matching sufficiently many coefficients. Integration by parts thus gives smaller order. The subtracted terms integrate explicitly to multiples of $\Gamma(\mu+l)(1\pm iks)^{-\mu-l}$, giving a nonzero leading coefficient. The interior cutoff is estimated by repeated integration by parts. This proves (4).

For every common root retained near $t_j$ we have
$$
       t-t_j=-e^{-ik\sigma s}h(s,t_j)/P'(t_j)+o(s^{-\mu_j}).
                                                                    \tag{5}
$$
Indeed the left side tends to zero, $h_t=o(1)$ uniformly there and $P'(t_j)\ne0$. The equation first gives $|t-t_j|=O(|h(s,t_j)|)$ and then (5). The remainder is uniform for the finitely many possible indices. Reality of the root forces
$$
    R_j(s)=\Im\left(
       \frac{c_{j,+}e^{ik(1-\sigma)s}
                 +c_{j,-}e^{-ik(1+\sigma)s}}{P'(t_j)}\right)=o(1)
                                                                    \tag{6}
$$
whenever this index supplies a common root. Since $0<\sigma<1$, the indicated frequencies are nonzero with distinct absolute values. Thus $R_j$ is a nonzero real trigonometric sum. If no indices remain the contradiction is immediate. Otherwise the product of the finitely many $R_j$ is a nonzero real analytic trigonometric sum. At every sufficiently large $s$ at least one factor is small as in (6), and all others are bounded. The product would tend to zero. A nonzero finite exponential sum cannot do this, as averaging its squared modulus gives the sum of squared moduli of the collected coefficients. This proves the second assertion.

## 3. Opposite directions and iteration of the far-field operator

The exception is necessary. Let $g_0$ be the constant probability density on the unit sphere. Then $H_{g_0}$ is real, radial and equal to one at zero. Its positive zeros are simple by the radial equation, and there is a first one $R$ by oscillation, or by the formula in terms of $r^{1-N/2}J_{N/2-1}(kr)$. The real entire field
$$
                  H_{g_0}(x)+\epsilon\cos(ka\cdot x+\phi)
$$
has for sufficiently small real $\epsilon\ne0$ a closed analytic radial zero graph near radius $R$. Indeed the radial derivative there stays nonzero and the implicit functions on angular patches agree. The graphs converge in $C^2$ to the sphere and enclose strictly convex solids with connected exterior. The field gives zero scattering on this obstacle, with equal absolute weights for the two opposite directions. A constant complex factor and choice of phase give arbitrary nonzero weights of equal modulus after adjusting the constant density. This is **cancellation in one incident superposition**. It does not give equality of two separately measured patterns.

For completeness use the far-field convention $w(r\theta)=r^{-(N-1)/2} e^{ikr}(F_Dg(\theta)+O(r^{-1}))$ and set
$$
 c_k=(k/(2\pi))^{(N-1)/2}e^{i\pi(N-1)/4},\qquad
                 S_D=I+c_k F_D,\qquad (Jg)(\theta)=\overline{g(-\theta)} .
$$
The following elementary properties specify the normalization used below. The kernel is smooth in both variables by the exterior solution operator applied to the incident traces and the far-field representation on an enclosing sphere. The range of $F_D$ consists of real analytic densities by that representation, an integral of exponentials and their normal derivatives over a compact surface. For smooth inputs the outgoing and incoming angular coefficients of $H_g$ at infinity are respectively $c_k^{-1}g(\theta)$ and $\bar c_k^{-1}g(-\theta)$. These follow by the two endpoint calculation in (4) with exponent $(N-1)/2$ and the sphere area $|S^{N-2}|=2\pi^{(N-1)/2}/\Gamma((N-1)/2)$, with error smaller by one power of $r$. Smoothness suffices for the finite expansion, uniformly in the axis by rotation. The radial derivatives have leading factors $ik$ and $-ik$ by applying the calculation to the differentiated kernel. Thus the outgoing coefficient of the total field is $c_k^{-1} S_D g$. Green's identity and the zero trace give equal norms of the outgoing and incoming coefficients by the imaginary flux at infinity. Hence $S_D$ is isometric. Conjugating the total field gives the total field for $J S_Dg$, with outgoing coefficient $c_k^{-1}Jg$, by radiation and uniqueness. Thus $S_D J S_D=J$. By density,
$$
                      S_D^{-1}=S_D^*=J S_D J .                   \tag{7}
$$
In particular $F_D$ is normal. Identities of smoothing kernels hold on delta distributions too, by approximation, with $J\delta_d=\delta_{-d}$.

**Corollary.** For any two nonopposite distinct directions the infinite list
$$
                 F_D^l\delta_a,\ F_D^l\delta_b,\qquad l=1,2,\ldots \tag{8}
$$
is complex linearly independent. This is true also for the list of just one direction. In particular no measured plane-wave column lies in a finite-dimensional invariant subspace of $F_D$ or $S_D$.

Indeed take a finite relation and factor off the smallest power $l\ge1$ occurring. The result is
$$
                   F_D^{l-1} F_D(A\delta_a+B\delta_b+g)=0
$$
with $g$ a real analytic density and at least one nonzero coefficient at the smallest power. The rightmost application of $F_D$ gives an $L^2$ function. For a bounded normal operator its kernel equals the kernel of its adjoint, hence its range intersects its kernel only in zero. Cancel the first $l-1$ powers one at a time. Equation (1) follows, impossible by the theorem.

**What worked.** Projection along one of the plane waves makes the common zeros of an entire incident field and its reflected conjugate stay in a fixed strip. For equal amplitudes finitely many persistent roots must be tested inside a chosen rectangle. Their leading errors oscillate with different absolute frequencies, so switching from one root to another cannot keep the zero set over every real parameter.

**What remains.** For equal weights in nonopposite directions the endpoint test uses analyticity of the density. For an arbitrary scattering match at two obstacles the fields need only agree outside the obstacles. An entire incident sum with zero scattering on either obstacle is a further requirement.

[Checks](check_plane_plus_density.py) test the strip estimates, frequency separation, and an explicit standing-wave example in three dimensions.
