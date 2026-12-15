# One plane wave at every transverse crossing of two circular arcs

Consider two bounded planar sound-soft obstacles with $C^2$ boundaries and connected exteriors. Let the wavenumber be $k>0$. Suppose their walls cross transversely at a point of the boundary of the unbounded common exterior, and near this point both walls are circular arcs of finite positive radii.

**Theorem 1.** For **every** unit direction $d$ the two full complex far fields are different. In particular any two distinct incident waves chosen in advance distinguish the obstacles. There is no condition on the radii, crossing angle or other parts of either obstacle.

The same conclusion holds for a straight segment and a circular arc if the crossing is not orthogonal. The proof uses only one crossing. The second intersection of the full circles need not lie on either wall.

The [local arithmetic calculation](arithmetic-of-two-circular-arcs.md) leaves algebraic choices at large denominators. Here we use the plane wave at infinity. Following the two zero conditions around a finite sequence of coordinate changes returns to the initial trace. The exponential factor gained on the way must be one. The modulus of its exponent is a nonzero algebraic number, which is impossible.

Section 5 gives a further result for noncircular arcs represented by a common rational map. The integral estimate is given with one extra term for that purpose.

## 1. The cycle of zero conditions

Move the crossing to zero and rotate the tangent lines to angles $0$ and $\theta$. When one wall is straight, take it first. Suppose a wave gives the same pattern. The common total field $U$ in the unbounded common exterior extends analytically through zero and vanishes on both arcs. Indeed the individual fields extend through their respective analytic Dirichlet walls near zero, and their germs coincide by exterior equality. This also follows from [continuation at a transverse crossing](../scratchpad2/transverse-crossing-descent.md).

The leading harmonic term gives $\theta=p\pi/q$ in lowest terms with $q\ge2$. For two circles $q=2$ was [excluded locally](circular-arcs-at-a-crossing.md). Thus take $q\ge3$. Write $L$ for the distance to the other intersection of the two circles or of the line and the circle, and write that point as $-1/c$ in complex coordinates. We use the following precise conclusion of [the arithmetic theorem, Sections 1–3](arithmetic-of-two-circular-arcs.md):
$$
                 kL\ \text{and }\ \eta=c/\bar c\ \text{are algebraic}.        \tag{1}
$$
Its hypothesis of two distinct real leading orders follows already from one matching wave. The real and imaginary parts are independent since a real relation would persist to infinity and make a nonzero sinusoid decay. Eliminate one leading term to get the other order. In the notation of that proof $x=\eta$, $s=-(kL)^2/4$. The two polynomials in (3) there, divided by the common symmetry factor, have nonzero resultant at $s=0$. At a root of that factor one uses the second test (10) there.

Use $z=x_1+i x_2$, $w=x_1-i x_2$ as independent complex coordinates. The local equation becomes $U_{zw}=-\kappa U$, $\kappa=k^2/4$. Set
$$
       f(t)=\frac{t}{1-ct},\qquad f^\#(t)=\overline{f(\bar t)},\qquad
                        \omega=e^{-2i\theta}.
$$
The two lines through zero in the parameter plane map to the two arcs since the map preserves the tangents and sends infinity to the other intersection. With indices modulo $q$, set
$$
       X_j=f(\omega^j t),\qquad Y_j=f^\#(\omega^j t).
$$
On the two lines the conjugate parameter equals $t$ and $\omega t$, respectively. Complexifying gives
$$
             U(X_j,Y_j)=U(X_j,Y_{j+1})=0 .                                  \tag{2}
$$
We will traverse the edges in the order
$$
               X_0,\ Y_0,\ X_{-1},\ Y_{-1},\ \ldots,\ X_1,\ Y_1,\ X_0 .       \tag{3}
$$
In particular the neighbors of $X_0$ are $Y_0$ and $Y_1$. The indexing of the second line matters.

## 2. Transport of a characteristic trace

Let $J(v)=\sum_{l\ge0}(-\kappa v)^l/(l!)^2$. For a coordinate $X$ from the first list use the differential $U_z(X,0)\,dX$, and for one $Y$ from the second list use $U_w(0,Y)\,dY$. Denote their densities in the running parameter by $A_X,A_Y$. Since $U(0,0)=0$, the equation $U(X,Y)=0$ on any edge reads
$$
  0=\int_0^s J((X(s)-X(u))Y(s))A_X(u)\,du
       +\int_0^s J(X(s)(Y(s)-Y(u)))A_Y(u)\,du .                             \tag{4}
$$
Here $s$ denotes the running parameter, initially $t$. The formula for $U$ on the right follows by checking the two traces on the axes and differentiating in the independent coordinates. In particular it uses derivatives of the axis traces. The integrals can be reparametrized along any path under consideration.

Differentiating (4) gives
$$
                \mathcal L_{X,Y} A_X+\mathcal L_{Y,X} A_Y=0,\qquad
 \mathcal L_{X,Y} A(s)=A(s)+
 \int_0^s\partial_s J((X(s)-X(u))Y(s)) A(u)\,du .                           \tag{5}
$$
Knowing either trace along a path avoiding the coordinate poles determines the other by a Volterra equation of the second kind. On a compact segment the differentiated kernel is bounded and successive integrations have a factorial bound. Local holomorphic solvability follows by retaining the previous integrals as analytic functions of the endpoint and solving on a short final disk. Thus one can continue the traces successively around (3) starting with the continuation of $A_{X_0}$. The last equation back to $X_0$ holds by continuation of the initial identity. In particular we need no assumption that the individual coordinate paths remain in the physical fluid. No trace is chosen on a new branch at the end.

**The initial trace.** Suppress a constant nonzero phase due to the translation of the crossing. Write $d=d_x+i d_y$, $\alpha=ik\bar d/2$, $\beta=ikd/2$, so $\alpha\beta=-\kappa$. Set
$$
              \lambda=k/2,\qquad \xi=\lambda/\alpha,\qquad |\xi|=1 .
$$
Choose a path for $z=X_0$ from zero into the first physical exterior and out to the ray $z=\xi s$, $s$ positive and large. We can avoid any finite list of other points, in particular the images of all finite parameter obstructions. Pull back by $t=f^{-1}(z)$. On the terminal ray one has
$$
          A_{X_0}(s)=\lambda e^{\lambda s}+O(\exp(C\sqrt{s})).               \tag{6}
$$
To verify this, move a short portion of the first obstacle's source contour near zero slightly inside, using the analytic extension there. This can be done by a smooth inward displacement of the boundary supported inside the extension chart. Apply the outgoing Green representation of the scattered field on the resulting contours. Zero is now strictly in the enlarged fluid. At $w=0$ the squared distance to a source $a$ factors as $(z-a)(-\bar a)$. Thus the kernels continue on the chosen path, and their arguments on the ray have size $O(\sqrt{s})$. The logarithms on the compact prefix have bounded increments, uniformly in the source. The [Hankel power series](https://dlmf.nist.gov/10.8) gives the bound in (6), also after the source and trace derivatives, since fixed polynomial and logarithmic factors can be absorbed. The incident trace is exactly the stated first term. This is where access to infinity from a physical obstacle is used.

## 3. The multiplier on an edge

For a trace on the final ray write its two coefficients as $(A,B)$ if
$$
                e^{-\lambda s} A_X(s)=A+B s^{-\tau}+o(s^{-\tau}),
                             \qquad 0<\tau\le1.                            \tag{7}
$$
For the circles one can take $\tau=1$ and only $A$ will be needed. We give the rule for a coordinate $X=a s$ and a bounded neighbor
$$
         Y=b+h s^{-\tau}+o(s^{-\tau}),\qquad
         Y'=-\tau h s^{-1-\tau}+o(s^{-1-\tau}).                              \tag{8}
$$
At a step from $X$ to $Y$, the output coefficients are
$$
      -\exp(-\kappa ab/\lambda)
                \left(A,\ B-(1+\tau)\frac{\kappa a h}{\lambda}A\right).       \tag{9}
$$
The step in the other direction is the inverse map. If both coordinates are bounded as in (8), transfer simply negates both coefficients. A straight edge $X=Y$ also gives exact negation, by (5).

Here are the estimates including inversion, which is needed when the unknown coordinate is unbounded. In (5) the integrals over the fixed prefix ending at a sufficiently large $S$ contribute $O(\exp(C_S\sqrt{s}))$ before the exponential weighting if at most one coordinate is unbounded. This follows from the series for $J$ and $J'$ since their arguments are $O_S(s)$. For $S\le u\le s$ put $v=s-u$. After weighting, the kernel has the factor $e^{-\lambda v}$. In the $X,Y$ order in (8) the remaining kernel is
$$
             a\big(Y(s)+vY'(s)\big) J'(avY(s)).
$$
It tends at fixed $v$ to $abJ'(abv)$. In the other order it is
$$
        a\big(Y(s)-Y(u)+sY'(s)\big) J'(as(Y(s)-Y(u))).
$$
It tends to zero. Indeed $s|Y(s)-Y(u)|\le C v$ by (8), splitting at $u=s/2$. Both unweighted kernels are bounded by $C(1+v)^2\exp(C\sqrt v)$, and the same is true after multiplying their differences from the limits by $s^\tau$ with a possibly larger polynomial factor. For $u\ge s/2$ this uses the derivative bound in (8), and for $u<s/2$ one has $s\le2v$. The series gives the same growth for $J''$. With two bounded coordinates the kernels are $O(s^{-1-\tau})$.

Consequently on tails, on functions with norm $\sup_{s\ge S}e^{-\lambda s}s^\sigma |A_X(s)|$ for $\sigma=0$ or $\tau$, the operators are small norm perturbations of the identity or of the identity plus convolution by $K_b(v)=abJ'(abv)$. Indeed the extra polynomial weight ratio is at most $(1+v/S)^\sigma$ and the preceding bounds are integrable after weighting. The latter convolution operator including the identity has inverse identity plus convolution with $K_{-b}$. This follows by multiplying the series under convolution, or by the transform
$$
                  1+\int_0^\infty e^{-lv}K_b(v)\,dv
                                   =\exp(-\kappa ab/l),\qquad l>0 .
$$
Both inverses are bounded uniformly as $S$ increases and preserve the subspace where the weighted function tends to zero. The actual inverses have these properties too by the convergent geometric series on a sufficiently late tail. Uniqueness on every finite segment identifies the resulting solution with (5).

For clarity, on a trace of type (7) the first operator in (5) gives the coefficients
$$
    e^{-\kappa ab/\lambda}
            \left(A,\ B-\frac{\kappa a h}{\lambda} A\right).
$$
At order $s^{-\tau}$ the change in the kernel is $h$ times its limiting derivative in $b$, since the $vY'(s)$ term is smaller. In the reverse order the coefficients are
$$
                      \left(A,\ B+\frac{\kappa\tau a h}{\lambda} A\right)
$$
by $J'(0)=-\kappa$. These limits follow under the exponentially weighted integral by the preceding bounds. Substitution into (5) proves (9) in either direction, because after subtracting the predicted two terms the residual is in the vanishing subspace for $\sigma=\tau$. This proves the transfer rule.

## 4. Returning to the incident trace

Put $z=X_0$. The coordinate functions in (3) are
$$
     X_j=\frac{\omega^j z}{1+c(1-\omega^j)z},\qquad
     Y_j=\frac{\omega^j z}{1+(c-\bar c\,\omega^j)z}.                        \tag{10}
$$
For two genuine circles the limits
$$
              b_0=\frac{1}{c-\bar c},\qquad
              b_1=\frac{\omega}{c-\bar c\,\omega}
$$
of $Y_0,Y_1$ are finite. They are different since $c\ne0$ and $\omega\ne1$. In the cycle (3), only $X_0$ is unbounded among the $X_j$. Its outgoing and returning steps contribute in product the exponential of $\beta(b_0-b_1)$ by (9), since $-\kappa\xi/\lambda=\beta$. There is a minus sign on each step and the total number of steps is even.

If $\eta$ is not a power of $\omega$, there are no further unbounded coordinates. Otherwise take $m$ with $\omega^m=\eta$. We have $m\ne0,1$ modulo $q$ since both arcs are curved. Then $Y_m=\eta z$ exactly, and its neighbors in traversal order are $X_m$ before it and $X_{m-1}$ after it. Their limits are
$$
                 l_m=-b_0,\qquad l_{m-1}=-b_1/\omega .
$$
The additional exponent is $\beta\eta(l_{m-1}-l_m)$. It **adds** the first exponent a second time, since
$$
       \eta(b_0-b_1/\omega)=b_0-b_1
$$
by $(\eta-1)b_0=(\eta/\omega-1)b_1=1/\bar c$. Thus the nonzero leading coefficient in (6) must come back multiplied by
$$
  e^{\beta\Delta}=1,\qquad
  \Delta=
  \begin{cases}
     b_0-b_1,&\eta\notin\langle\omega\rangle,\\
     2(b_0-b_1),&\eta\in\langle\omega\rangle .
  \end{cases}                                                              \tag{11}
$$
The equality to one follows because the returning characteristic trace is the initial one. Here $\langle\omega\rangle$ is the finite set of powers of $\omega$.

For the straight first arc, $c$ is real, $\eta=1$, and $X_0=Y_0=z$. The first step is exact negation. The next, going out of $Y_0$, and the last, returning to $X_0$, give (11) with
$$
                 \Delta=l_{-1}-b_1=-(1+\omega^{-1})b_1 .
$$
This is nonzero since $q\ge3$. The omitted orthogonal case would give zero here.

In each case $|\beta\Delta|=k|\Delta|/2$ is nonzero and algebraic. Indeed $\bar c\Delta$ is rational in $\eta,\omega$ with rational coefficients, and $k/|c|=kL$ is algebraic by (1). But (11) requires $|\beta\Delta|=2\pi |j|$ for a nonzero integer $j$, impossible by the [transcendence of $\pi$](https://mathworld.wolfram.com/TranscendentalNumber.html). This proves Theorem 1.

## 5. A test for two arcs in a common rational coordinate

Suppose the two local wall arcs through zero are the images of the real line and the line of argument $\theta=p\pi/q$ under a rational function $f$, with $f(0)=0$, $f'(0)\ne0$ and $q\ge2$. Keep $\omega=e^{-2i\theta}$. The formula (2) and the cycle (3) hold unchanged. Define
$$
                B(t)=f^\#(t)-f^\#(\omega t).
$$
Call a pole $t_*$ of $f$ isolated in the following specific sense:
$$
 \text{all }f(\omega^j t_*)\ (1\le j<q)
       \ \text{and all } f^\#(\omega^j t_*)\ (0\le j<q)
                              \text{ are finite}.                           \tag{12}
$$
Such a pole is finite and nonzero. For instance (12) holds at all poles if $f$ is finite at infinity and the sets of poles and their conjugates have mutually disjoint orbits under these rotations, counting each original and each conjugate pole separately.

**Theorem 2.** Assume (12) at every pole of $f$. Equality for one plane wave forces, at **some** pole $t_*$,
$$
                 B'(t_*)=0,\qquad \exp(\beta B(t_*))=1.                      \tag{13}
$$
If two distinct plane waves match, the same pole can be used for both. In particular for two nonopposite directions $B$ must have a zero of order at least two at some pole of $f$. If $B'$ is nonzero at every pole, each single wave distinguishes the obstacles. No restriction is placed on the orders of the poles.

**Proof.** Lift the starting path for $X_0=z$ by the local inverse of $f$ at zero. Avoid the finitely many critical values after leaving zero, $f(\infty)$, and the finite images under $f$ of any poles of the other coordinates. The path can start in the regular inverse chart even if zero is a critical value on another sheet. At sufficiently large radius the lift approaches one pole $t_*$. To treat several directions use the same initial path to a large circle, then travel along that circle to the different terminal rays. The preimage of the exterior of a sufficiently large circle lies in disjoint neighborhoods of the poles and each such neighborhood contains only one pole. Thus the same pole works in every direction.

For a pole of order $M$ the lifted parameter has
$$
               t=t_*+c_*s^{-1/M}+O(s^{-2/M}),\qquad c_*\ne0 ,
$$
by inversion of the local power series, with a convergent expansion in $s^{-1/M}$. Now $X_0=\xi s$ is the only unbounded coordinate by (12). All others have (8) with $\tau=1/M$. The leading coefficient in (9) around the cycle gives $\exp(\beta B(t_*))=1$. The ratio of the second to first coefficient in (7) changes over the whole cycle by
$$
                      (1+1/M)\beta c_* B'(t_*) .
$$
Indeed only the outgoing and returning edges at $X_0$ affect the ratio. Its return to the initial value gives the first condition of (13). Finally $\beta=ikd/2$. For a nonzero complex $B(t_*)$ the requirement that $d B(t_*)$ be real determines the direction up to sign. This proves the assertion for nonopposite waves.

For example take $f(t)=t/(1-ct)+\epsilon t/(1-et)$ where $c,e$ are nonzero with different moduli, neither $c/\bar c$ nor $e/\bar e$ a power of $\omega$, and $\epsilon$ real and small. Assume $(c/\bar c)^2\ne\omega$ as well. At $\epsilon=0$,
$$
          B'(t)=\frac{1}{(1-\bar c t)^2}
                         -\frac{\omega}{(1-\bar c\omega t)^2}.
$$
This is nonzero at $t=1/c$ because $(c/\bar c)^2\ne\omega$ is sufficient, and it is nonzero at $1/e$ after avoiding at most two further values of $e$. For sufficiently small nonzero $\epsilon$ both derivative tests persist, and the two poles meet (12).

**What worked.** A single physical characteristic trace suffices. The finite sequence of zero conditions transports it through the other coordinates by integral equations. At infinity the two adjacent steps give an exact constraint on the incident exponential. With circular walls the arithmetic of the local crossing excludes even the possible integral multiples of a full period.

**Where this stops.** The argument requires a transverse crossing with the stated local geometry. The line and circle at right angles are exceptional for this calculation. For general rational parametrizations simultaneous poles can enter additional edges, and the test in Theorem 2 does not cover those configurations. Strictly nested obstacles have no crossing to which these results apply.

[Checks](check_circular_cycle.py) verify the indexing, the additional pole, the straight edge, the convolution inverse and the next coefficient of the transport.
