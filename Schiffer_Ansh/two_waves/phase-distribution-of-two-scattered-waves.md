# The distribution of the phase difference of two scattered waves

Let $D\subset\mathbb R^n$, $n\ge2$, be a bounded nonempty sound-soft obstacle with $C^2$ boundary and connected exterior $E$. The normal $\nu$ points into $E$. Fix $k>0$ and distinct unit vectors $a,b$. Write
$$
       U_j(x)=e^{ikj\cdot x}+w_j(x),\qquad
       w_j(r\theta)=r^{-(n-1)/2}e^{ikr}(F_j(\theta)+O(r^{-1}))
       \qquad (j=a,b).
$$
The $w_j$ are the outgoing scattered waves. Put $l=k(b-a)$. Arc length on the unit circle is measured in radians.

**Theorem 1.** Suppose the two scattered waves obey
$$
                       |w_a|=|w_b|                                      \tag{1}
$$
on a nonempty exterior open set. Put $R=F_b/F_a$ where defined. On **each** connected component $V$ of $\{F_a\ne0\}$, the image of $R$ is the entire unit circle. More precisely, writing $\nabla_S$ for the gradient on the observation sphere, for every Borel set $I$ on the unit circle,
$$
 \begin{aligned}
 \int_{V\cap\{R\in I\}} |F_a|^2|\nabla_S R|^2\,dS
      &=\frac{|I|}{2\pi}\int_V |F_a|^2|\nabla_S R|^2\,dS,\\
 \int_{V\cap\{R\in I\}} |F_a|^2\,dS &\ge c_V |I|
 \end{aligned}                                                         \tag{2}
$$
with $c_V>0$. For every such $I$,
$$
 \int_{\{x\in\partial D:\ \exp(i l\cdot x)\in I\}}
        \frac12\operatorname{Im}
         (\overline w_a\,\partial_\nu w_a+
          \overline w_b\,\partial_\nu w_b)\,dS
       = k\int_{\{F_a\ne0,\ R\in I\}} |F_a|^2\,dS.                    \tag{3}
$$
Thus the left side dominates $kc_V |I|$ without any assumption on the pointwise sign of its integrand.

In particular $\exp(i l\cdot x)$ on $\partial D$ must cover the whole circle. For the connected boundary components $\Gamma$ and $v=l/|l|$, this requires
$$
 k|b-a|\sum_\Gamma
 \left(\max_\Gamma v\cdot x-\min_\Gamma v\cdot x\right)\ge 2\pi.         \tag{4}
$$
The same inequality holds using the length of the union of the projected intervals in place of the sum. Testing coverage after reduction modulo $2\pi$ can be stronger still. In dimension $n\ge3$ the patterns must have common zeros. More precisely, on each $V$ there is a closed path along which $R$ has nonzero winding.

**Consequence for two prescribed waves.** In every even dimension, if the wall phases miss even one value, the four real and imaginary parts of $U_a,U_b$ are algebraically independent over the fraction field of all finite plane-wave sums. In particular this holds for
$$
                    k\,|b-a|\,\operatorname{diam}D < 2\pi.             \tag{5}
$$
The obstacle may be arbitrarily large in directions orthogonal to $b-a$ if its projected width meets the corresponding bound. For $n\ge3$ one can instead exclude (1) by a single pattern with no zeros. In even dimensions either exclusion gives the same independence conclusion.

Indeed a polynomial relation over that field in even dimension implies (1) by [Sections 1–3 of the polynomial argument](all-plane-wave-coefficients-in-the-plane.md). Thus if a different obstacle has the same two patterns, on any region of disagreement in [Theorem 2 here](polynomials-of-the-four-real-fields.md) the products of at most $M$ real Dirichlet basis functions at $k^2$, including the empty product, have rank at least $\binom{M+4}{4}$ over this field, under the stated exclusions. In the case of multiplicity four, one polynomial dependence in the basis rules out the match. This uses no size or connectedness bound on the competitor's material.

## 1. Angular identities

Analyticity extends (1) to $E$, including equality of the leading moduli $|F_a|=|F_b|$. The patterns are linearly independent. In fact a dependence would give a zero outgoing combination by Rellich's lemma. Its boundary values would force $\exp(i l\cdot x)$ to be constant on each connected wall. No compact boundary hypersurface can lie in an affine hyperplane. Neither individual pattern vanishes identically by the same argument with its nonzero boundary values.

Write $\sigma=(n-1)/2$ and use the next coefficient
$$
 w_j=r^{-\sigma}e^{ikr}\left(F_j+r^{-1}G_j+O(r^{-2})\right),
 \qquad 2ikG_j=(\Delta_S+\sigma(1-\sigma))F_j.                         \tag{6}
$$
Here the expansion with differentiated remainders follows from the outgoing kernel on the compact wall, and substitution in the polar Helmholtz equation gives the displayed coefficient. Equating the terms of order $r^{-1}$ in the squared moduli after removing $r^{-2\sigma}$ yields
$$
 \operatorname{div}_S J=0,\qquad
 J=\operatorname{Im}(\overline F_b\nabla_S F_b-
                      \overline F_a\nabla_S F_a).
$$
On $V$, choose any local real angle $t$ with $R=e^{it}$. Then $J=|F_a|^2\nabla_S t$ and $|\nabla_S R|=|\nabla_S t|$. In particular $J=O(|F_a|)$ and
$$
          |F_a|^2|\nabla_S t|^2\le
            (|\nabla_S F_b|+|\nabla_S F_a|)^2.
$$
These bounds are uniform even on approach to zeros.

For any smooth periodic $h$, integrate the divergence of $h(t)J$ over $V$, using a smooth cutoff in $|F_a|/\epsilon$ that vanishes below 1 and is one above 2. The cutoff makes the vector field supported in a compact subset of $V$. The error from its derivative is bounded by a constant times the area in $V$ where $\epsilon\le |F_a|\le 2\epsilon$, which tends to zero. We obtain
$$
          \int_V h'(t)|F_a|^2|\nabla_S t|^2\,dS=0.
$$
Every smooth function of mean zero on the circle has a smooth periodic primitive. This proves the measure equality in (2), first against smooth functions and hence for Borel sets. The total mass is strictly positive since a constant ratio on $V$ contradicts independence by analyticity.

There cannot even be a single-valued real angle $t$ on $V$, bounded or unbounded. Otherwise repeat the cutoff calculation with $h(t)=\arctan t$. The boundedness of $h$ controls the same error, whereas $h'(t)>0$ forces zero mass. A missing circle value would give such a lift. Also if every closed path had zero winding one could define the lift by following angles from a base point independently of the path. For $n\ge3$ the observation sphere is simply connected, proving the assertion about zeros.

To prove the lower bound in (2), take any circle value and a point of $V$ above it. In a small coordinate ball with compact closure in $V$, take a local lift with range of length less than $2\pi$. It solves $\operatorname{div}_S(|F_a|^2\nabla_S t)=0$. The strong maximum principle and nonconstancy give points on both sides of the chosen value. Join them by a straight segment in coordinates. A thin cylinder of parallel segments inside the ball has end values straddling the same open interval about the chosen angle. Along each segment the lift has a uniform finite Lipschitz constant $L>0$. The preimage of a Borel subset of that interval has length at least its length divided by $L$, by the Lipschitz bound on lengths of images. Integrate across the cylinder, using the positive lower bounds for the surface density and $|F_a|^2$. In sphere dimension one the segment alone suffices. A finite cover of the circle, partitioning a Borel set among the intervals, gives $c_V>0$.

## 2. Transfer to the physical boundary

Put
$$
      j=\tfrac12\operatorname{Im}
                (\overline w_a\nabla w_a+\overline w_b\nabla w_b).
$$
It is divergence free by the Helmholtz equations. Locally away from zeros write $w_a=\rho e^{i\phi_a}$ and $w_b=\rho e^{i\phi_b}$ with common $\rho>0$. The real parts of the two equations give
$$
 |\nabla\phi_a|^2=|\nabla\phi_b|^2=k^2+\Delta\rho/\rho,\qquad
       j\cdot\nabla(\phi_b-\phi_a)=0 .
$$
Thus $h(\phi_b-\phi_a)j$ has zero divergence for every smooth periodic $h$. Integrate between the wall and a large sphere, cutting off where $|w_a|\le\epsilon$ as above. On this fixed bounded region $j=O(|w_a|)$ and the gradients of both waves are bounded. The same error estimate removes the cutoff, assigning zero current at zeros. The wall angle is $l\cdot x$ modulo $2\pi$ since $w_j=-e^{ikj\cdot x}$ there.

On the outer sphere $r^{n-1}j\cdot\theta\to k|F_a|^2$ uniformly. The phase factor converges where $F_a\ne0$, and its boundedness suffices elsewhere. Dominated convergence, then equality of finite measures on the circle, gives (3). Compactness of the wall and the positive lower bound in (2) prove coverage, hence (4).

**What worked.** The second far-field coefficient controls the distribution weighted by angular derivatives. A different conserved current moves the distribution weighted by intensity from the far field to the wall. Both arguments work across zeros without assuming a global phase.

**What remains.** The circle can be covered by the union of several short wall projections. Also a matching pair need not satisfy (1). The application to arbitrary plane-wave coefficients uses the even-dimensional implication. The distribution theorem itself holds in every dimension.

[Checks](check_phase_distribution.py) verify the coefficient and current calculations and test (2)–(3) on outgoing modes with common zeros, using the actual trace ratio on a sphere for the flux test.
