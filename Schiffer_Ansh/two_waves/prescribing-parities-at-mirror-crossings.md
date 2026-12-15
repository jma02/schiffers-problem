# Sharp counts and prescribed parities at two mirror crossings

Fix $k>0$, $0<p<q$ coprime and $\alpha=p\pi/q$. Put
$$
       \mu=\begin{cases}q,&p\text{ even},\\2q,&p\text{ odd},\end{cases}
                  \qquad L=\lfloor(\mu-1)/2\rfloor .
$$
Thus $\mu$ is the order of $e^{i\alpha}$. Choose $1\le h<L$ distinct positive multiples $n_1<\cdots<n_h$ of $q$.

**Theorem.** Two real analytic strictly convex Jordan walls can be chosen so that they are exchanged by a reflection and intersect at exactly two points, with the common exterior angle $\alpha$ at both. At either crossing the space of real analytic solutions of $(\Delta+k^2)u=0$ vanishing on both arcs has dimension exactly $h$. A basis has the prescribed orders and the corresponding signs under that reflection,
$$
                    n_j,\qquad -(-1)^{p n_j/q}\quad(1\le j\le h).
$$
The walls also have a common reflection interchanging the two crossing points.

**Application to the prescribed waves.** At every odd numerator $p$ with $q\ge6$ take $n_j=q,2q,3q,5q$. There are three even and one odd solutions at each crossing. By [the reflection test](reflected-directions-at-an-exposed-crossing.md), **every two distinct incident plane waves distinguish these two sound-soft obstacles** at the prescribed $k$, including opposite directions. In particular the example at $\pi/6$ has orders $6,12,18,30$. The count of four solutions alone would not distinguish them. At even numerators and $q\ge11$ we can have exactly four local solutions, all odd, and the clear exterior bisector already precludes a single matching wave.

The construction also permits two even and two odd solutions, for instance orders $q,2q,3q,4q$ when $p$ is odd and $q\ge6$. The local test then requires any matching pair to consist of two off-axis reflections of one another. Section 3 sharpens both examples using the second reflection.

## 1. Which equations remain in a symmetric chart?

We adapt [the prescribed-order construction](prescribing-the-local-orders-at-both-crossings.md), giving the changes that permit $q=6$ instead of the general sufficient bound $q\ge11$ for four solutions. Put $S(w)=e^{i\alpha}\bar w$ and use a chart
$$
      F(w)=w+\epsilon H(w),\qquad
      H(w)=\sum_{d\ge1}h_d e^{-id\alpha/2}w^{d+1},\quad h_d\in\mathbb R .
$$
It satisfies $F(Sw)=S(F(w))$. The lines are the real line and $e^{i\alpha}\mathbb R$. In the chart the equation is $\Delta U+k^2|F'|^2 U=0$ and commutes with reflection. Every local solution vanishing on both lines splits into even and odd solutions.

For a starting order $n$ divisible by $q$ normalize the leading term to $r^n\sin(n\theta)$, of sign $\sigma=-\cos(n\alpha)$. In the recurrence (1) of the prescribed-order proof keep this parity throughout. At total degree $N>n$ the mixed terms have the correct parity, since the differential equation preserves reflection and taking the mixed part commutes with it. There is one pure harmonic of sign $\sigma$, spanned by
$$
    r^N\cos(N(\theta-\alpha/2))\quad(\sigma=1),\qquad
    r^N\sin(N(\theta-\alpha/2))\quad(\sigma=-1).
$$
Unless $N-n$ is divisible by $\mu$, the harmonic is nonzero on the first ray. Indeed its vanishing would require $e^{iN\alpha}=-\sigma=e^{in\alpha}$. Use it to cancel the trace on the first ray, which cancels the other as well. At $N=n+m$ with $\mu\mid m$ set the free harmonic to zero. Use as residual $E_m(n)$ the second ray coefficient minus $\cos(N\alpha)$ times the first. This is twice the second ray coefficient because that coefficient is $\sigma$ times the first and $\cos(N\alpha)=-\sigma$.

Thus each sign gives the triangular system of the prescribed-order proof with spacing $\mu$. For odd $p$ the two sequences of possible leading orders start at $q$ and $2q$, respectively, and each has spacing $2q$. For even $p$ only the odd sign is possible and the spacing is $q$. In detail, in either sequence and at an order $r$ belonging to it, the equation at degree $r+\mu$ is
$$
                 \sum_{n\le r} E_{r+\mu-n}(n)c_n=0,                 \tag{1}
$$
where $n$ ranges over the same sequence. The nonzero harmonic trace factors in the recursion are bounded away from zero since the angles take only finitely many values modulo $2\pi$. Consequently the absolute estimate $|E_m(n)|\le C D^m/(n+1)$ and the common series bound of Section 1 of that proof apply without change except for constants. Here the first integration contributes $1/(n+1)$ and subsequent integrations give a convergent geometric majorant at a sufficiently small radius.

## 2. Choosing the coefficients

At the identity chart take a variation $e^{-id\alpha/2}w^{d+1}$ with $d=m-2i$, $1\le i\le L$, $\mu\mid m$. Thus $m-\mu<d<m$. The derivative of the residual in this direction is
$$
  2n\cos(n\alpha)\sin(d\alpha/2)\,
     \frac{(-k^2/4)^i(d)_i}
           {i!\prod_{l=1}^i(n(n+m)+l(m-l))},                       \tag{2}
$$
where $(d)_i$ is the rising factorial. Indeed the two ray displacements in angle have opposite signs, with coefficients $-\sin(d\alpha/2),\sin(d\alpha/2)$. The trace difference at degree $n+m$ subtracts the first times $\cos((n+m)\alpha)=\cos(n\alpha)$. This gives the factor two by the radial basis computation (5) of the prescribed-order proof. More explicitly, the physical solution variation is a sum of regular modes, and its term in the radial basis at order $n+m$ cancels in this difference since the sine has zero trace there. The displacement contributes the expansion of $r^d R_n(r)$ there. Earlier degrees have zero trace to first order: at earlier steps of the same parity the variation has not yet entered, and the intermediate degrees have both traces canceled by construction. Thus the coefficient in the radial basis agrees with the ordinary residual.

The sine in (2) is nonzero since $e^{im\alpha}=1$ and $q\nmid i$. At a fixed $m$, any $b\le L$ distinct orders $n$ from **either or both** sequences give an invertible matrix on columns $i=1,\ldots,b$. Clear the first $b$ denominator factors in $X=n(n+m)$ on each row. The columns are polynomials of successive degrees $b-1$ down to zero, up to nonzero row and column factors.

We include the parameter selection to account for the fact that the two signs use the same chart. Divide all entries of (1) by $\epsilon$ and take their analytic extension at zero. By (2), at $m=\mu$ we can set the divided diagonal at zero to
$$
        \lambda\,n\cos(n\alpha)
          \frac{(X+1)^{L-1-h}\prod_{j=1}^h(X-n_j(n_j+\mu))}
                   {\prod_{l=1}^L(X+l(\mu-l))},
             \qquad X=n(n+\mu),\quad\lambda\ne0 .                   \tag{3}
$$
This uses all $L$ coefficients in (2). If $\mu$ is even the coefficient $h_1$ has no first-order effect here because radial shifts are even. Set $h_1=1$. If $\mu$ is odd then $d=1$ at $i=L$ and $h_1\ne0$ because the rational function in (3) has a pole at $X=-L(\mu-L)$ and only that column has the pole. Choose the sign of $\lambda$ to give $h_1>0$.

In each sequence eliminate every nonselected diagonal through its last selected order, skipping the sequence if it has no selected order. Each entry remaining at row $r$, column $n\le r$ is the original divided entry plus terms from strictly smaller offsets than $m=r+\mu-n$, since any correction goes through a strictly intermediate order. Require all these remaining entries to vanish. For each $m>\mu$ group entries **from both signs** with that offset. There are at most $h$ of them with distinct starting orders since $r$ is fixed by $n,m$. Use the first as many columns of (2) as there are entries. These coefficients have no effect on smaller offsets and can solve all the current equations at $\epsilon=0$ by invertibility. Only finitely many coefficients are used. Set unused ones to zero except for $h_1$ chosen above.

The derivative matrix for the remaining equations in the selected columns is block lower triangular with invertible diagonal blocks, using the first $h$ columns at $m=\mu$. The real analytic implicit function theorem gives $H=H_\epsilon$ with all those entries zero at small positive $\epsilon$ and $h_1>0$. The diagonal bound off the selected indices is $|E_\mu(n)|\ge c_\epsilon/(n+1)$, since the modulus of (3) times $n+1$ is bounded below there and the divided entries have uniform error $O(\epsilon/(n+1))$ by the finite recurrence. The equations therefore have precisely the selected free coefficients. In each tail, division by this bound and the exponential offset bound gives at most geometric growth of $|c_n|/(n+1)$ as in Section 3 of the prescribed-order proof. This proves convergence, including when one sign has no solutions. Only data through a finite jet are used to determine the dimension, for example through degree $n_h+\mu+1$.


## 3. Closing the walls and using both reflections

Use the closing procedure of Section 4 of [the prescribed-order proof](prescribing-the-local-orders-at-both-crossings.md), now with
$$
       N=n_h+\mu+1,\qquad c=\epsilon h_1 e^{-i\alpha/2},\qquad
       F_0(w)=\frac{w}{1-cw}.
$$
Both $0$ and $-1/c$ lie on the axis of $S$. Choose $M>2N+2$ divisible by $2q$, let $A$ be the Taylor polynomial of $F-F_0$ through degree $N$, and put
$$
 \begin{aligned}
     T(w)&=1/(|c|^2\bar w), & J(z)&=-1/c-(\bar c/c)\bar z,\\
     B_\delta(w)&=\frac{A(w)}{1+(w/\delta)^M},&
     \mathcal F(w)&=F_0(w)+B_\delta(w)-(\bar c/c)\overline{B_\delta(T(w))}.
 \end{aligned}                                                     \tag{4}
$$
Here $A$ starts in degree three. Since $e^{iM\alpha}=1$, the first correction commutes with $S$. So does the second since $\bar c/c=e^{i\alpha}$ and $T$ commutes with $S$. The rational function $\mathcal F$ agrees with $F$ through degree $N$ at zero, and satisfies
$$
       \mathcal F\circ S=S\circ\mathcal F,\qquad
       \mathcal F\circ T=J\circ\mathcal F .
$$
The images of the two compactified lines under $F_0$ are genuine circles. In (4) both corrections tend to zero in $C^2$ on the lines as $\delta$ decreases to zero. For a degree $j\ge3$ term in $A$, along $w=r$ or $w=r e^{i\alpha}$ the derivatives of orders $l=0,1,2$ are bounded by a constant times $\delta^{j-l}$ by setting $r=\delta t$. Near infinity in $1/r$ the bounds are $O(\delta^M)$. The second correction uses the fixed smooth change of parameter $T$. Thus strict convexity and embedding persist. Transversality near the two marked intersections and compactness away from them exclude any additional intersection.

At $0$ the signed curvatures for increasing $r$ are $2\Im c<0$ and $2\Im(c e^{i\alpha})>0$. Hence the first interior is on the right, the second on the left of its oriented tangent. The sector between the positive rays really is the common exterior sector. The reflection $S$ exchanges the walls, whereas $J$ preserves each and exchanges the crossing points. Since $S$ and $J$ commute, $J$ transports both signs, with their orders, to the other crossing. This proves the construction.

In the example with three even solutions and one odd solution, **one wave already distinguishes the constructed solids, whatever its direction**. A matching off-axis wave by itself would give two odd solutions by the proof of the reflection test. An on-axis matching wave at $d$ would give a second matching wave at $-d$ by applying $J$ to both scattering problems. Indeed its linear part is $-S$, and the translation contributes the same constant incident phase to both fields. The two on-axis waves would require four even solutions. With two even and two odd solutions, applying $S$ and $J$ likewise leaves only incidence perpendicular to the axis of $S$ as a possibility. Neither argument asserts a match in any remaining case.

For examples to which only the local symmetry argument is being applied, keep the walls fixed near both intersections and make a small smooth normal change on one arc away from them. Strict convexity and the two crossings persist, and the two local spaces are unchanged. The reflection table still distinguishes every pair in the three-even, one-odd example. The change may destroy both global reflections.

**What worked.** Separating the signs gives a longer spacing between equations when $p$ is odd. One set of real coefficients controls the equations of both signs together. Global reflection gives a further restriction on actual measurements.

**Where this stops.** The construction realizes local solutions. It does not extend them to scattering solutions with particular incident terms at infinity. In particular it does not give a nonunique pair of obstacles.

[Exact checks](check_reflected_directions.py) compare (2) with a direct mixed-term recursion, test invertibility, and count reflected directions in six examples.
