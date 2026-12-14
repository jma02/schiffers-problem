# Two prescribed nonparallel waves distinguish every regular Cassini level

**Theorem.** Let $b_1\ne b_2$ be two points of the plane, written as complex numbers. Suppose $R>0$ and $R\ne|b_1-b_2|/2$ and let

$$
           D=\{z: |z-b_1|\,|z-b_2|\le R^2\}.
$$

For every $k>0$ and every pair of incident directions $d_1\ne\pm d_2$, the two full complex sound-soft far-field patterns determine $D$ against every admissible planar competitor with $C^2$ boundary and connected exterior. The competitor need not be connected or have an algebraic boundary. This includes nonconvex ovals and the levels with two disjoint components.

By translation, rotation and scaling we take $R=1$, $b_1=-c$, $b_2=c$, $c>0$, $c\ne1$. Put $P(z)=z^2-c^2$. For $c<1$ the level $|P(z)|=1$ is a single regular analytic Jordan curve. Indeed on a ray of angle $\theta$ its squared radius is the unique positive root of $x^2-2c^2 x\cos(2\theta)+c^4-1=0$. In that case the exterior map $\sqrt{z^2+c^2}$ with the branch asymptotic to $z$ is algebraic and has branch points inside the unit disk. For $c>1$ the two branches of $\sqrt{w+c^2}$ on the closed unit disk have disjoint images giving the two components, each containing one focus. The [rational exterior map theorem](rational-exterior-degree-two.md) does not apply.

The proof follows the growth comparison in [the two-disk argument](two-disks-against-arbitrary-competitors.md) with a different continuation surface. A path can change square roots arbitrarily often. We retain the resulting integer in the leading exponential coefficient and prove an estimate uniform in the number of changes. The next coefficient then forces the two paths to differ by exactly one step.

## 1. Continuation through the boundary

In the independent physical coordinates $z=x_1+i x_2,w=x_1-i x_2$ the two total fields and their physical conjugates satisfy $U_{zw}=-pU$, $p=k^2/4$. Their incident terms are $e^{\alpha z+\beta w}$ with

$$
   (\alpha,\beta)=\pm(ik\bar d/2,ikd/2),\qquad \alpha\beta=-p .
$$

The sign is common and $d$ ranges over the two complex directions of unit modulus. The use of the physical conjugates requires no further measurements.

Use the surface

$$
          \Sigma=\{(z,w): P(z)P(w)=1\}
$$

in the product of two spheres. It is smooth and connected. In the finite plane the only possible simultaneous critical point is $(0,0)$, which does not satisfy the equation. In the projection to $z$, $w^2=c^2+1/(z^2-c^2)$ has two simple zeros and two simple poles, all distinct, giving a connected double cover. At infinity use the reciprocal variable on the infinite side. There are four distinct punctures, $(\infty,\pm c)$ and $(\pm c,\infty)$. Remove them and call the resulting surface $X$. The curves $|P(z)|=1$ on $X$ have $w=\bar z$ or $w=-\bar z$. We call their connected components the seams. The two coordinate functions on $X$ will be used independently, the first from a point $x$ and the second from a point $y$. The physical coordinate pair is then $(z(x),w(y))$. A real path can be taken with $y=(\overline{w(x)},\overline{z(x)})$.

Fix a large positive real physical base $b$. Take a lift $x_0$ with $z(x_0)=b$ and $y_0$ its exchanged conjugate. For one field put $F(z)=U(z,b)$, $G(w)=U(b,w)$ and

$$
 J(u,v)=\sum_{\nu\ge0}\frac{(-puv)^\nu}{(\nu!)^2}.
$$

Using the paths of the two coordinate functions, the formula

$$
 \begin{aligned}
 U(z,w)={}&F(z)+G(w)-U(b,b)J(z-b,w-b)\\
 &+\int_b^z J_u(z-s,w-b)F(s)\,ds+
       \int_b^w J_v(z-b,w-s)G(s)\,ds
 \end{aligned}
 \tag{1}
$$

follows by differentiation and the two traces. It works in the surface parameters by pulling back the differentials, including at critical points. We have $|J|\le e^{2\sqrt{p|uv|}}$ and the same bound times $p|v|,p|u|$ for the two partials.

**Path reduction.** The trace $F(z(x))$ continues to the universal cover of $X$ from $x_0$, and $G(w(y))$ likewise from $y_0$. Suppose the first trace follows a path starting with $|P(z)|>1$. It is available up to and just across the first seam by the native exterior Green formula, using a contour slightly inside the analytic physical wall. Follow the exchanged conjugate initial path for the opposite trace, so its physical coordinate is $\bar z$. At the crossing choose the sign $\sigma$ for which $\sigma w=\bar z$. For the rest of the path use $(\sigma z,\sigma w)$ on $X$ for the opposite trace. This joins continuously to the initial path because $(\bar w,\bar z)=(\sigma z,\sigma w)$ at the crossing. The opposite coordinate is $\sigma w$. The opposite path stays on its exterior side at this first contact, and has one fewer seam crossing. The pair of actual coordinates $(z,\sigma w)$ satisfies the physical complexified boundary equation. Starting at the crossing, the left side of (1) vanishes by analytic continuation of the Dirichlet identity. With the opposite trace known, (1) therefore determines the requested trace by a Volterra equation of the second kind with leading coefficient one. The same procedure works with coordinates interchanged.

Compact-path iterates have the ordered-integral factorial bound and supply holomorphic germs on successive final charts. This proves continuation by induction on the crossings, using the analytic collar at contacts with no crossing. One may work in finitely many charts along each compact path, replacing pieces locally by transverse pieces, since the two sides and the seam charts give compatible germs all the way to the seam. Thus (1) gives the continuation on the product of the two covers. Crucially no zero condition was imposed on the seam $w=-\bar z$ on the original determination.

## 2. Reaching a puncture with controlled path length

Suppose there is a regular real common zero arc of the two fields on a reached physical continuation in $X$, off the original wall. We may take it away from the finite critical values of the projections. Complexify, normalize the irreducible joint curve component through an ordinary point and take its universal cover, a disk. Both coordinate projections $x,y$ are nonconstant, and $X$ is hyperbolic as a punctured compact surface of negative Euler characteristic (the double cover in Section 1 has genus one).

Near any puncture use the **large** coordinate, up to a sign, for the end parameter. The other coordinate is one of the two values

$$
        \pm g(T),\qquad
        g(T)=\sqrt{c^2+\frac1{T^2-c^2}}
            =c+\frac{q}{T^2}+O(T^{-4}),\qquad q=\frac1{2c}.
 \tag{2}
$$

The branch is fixed by $g(\infty)=c$. In particular $g$ is even. In each variable choose an access path consisting of a compact prefix followed, if necessary, by a radial segment in the large coordinate starting at fixed large radius $t_0$. We will use a sequence of points on the common curve with the following properties. At least one **actual** coordinate is bounded on a specified end, the maximum $R$ of the two large-coordinate moduli tends to infinity, and for the sum $\ell$ of the compact prefix lengths and the total crossing count $N$,

$$
                        (2+\ell+N)^m=o(R)
                         \quad\text{for each fixed }m .
 \tag{3}
$$

Use bounded sizes on compact portions.

Here are the details of this selection. On the first surface select one puncture $(c,\infty)$ where the actual first coordinate is bounded, and on the other one select $(\infty,c)$. Apply the argument of [Section 1 of the two-disk proof](two-disks-against-arbitrary-competitors.md) to the two copies of $X$. Indeed it uses only the finite-area hyperbolic surface, a selected puncture on each copy, and finitely many disjoint compact seam collars. To recall the proof, use a function with hyperbolic Laplacian one on $X$ bounded above except at the selected puncture, where it is bounded above by $C+C\log|T|$. Take $-\log\log(1/|\zeta|)$ on the standard cusp ends, adding $(\operatorname{area}(X)/2\pi)\log(1/|\zeta|)$ on the selected one and solving the remaining smooth mean-zero Poisson equation on the filled surface. In the universal disk its difference from $\log(1/(1-|v|^2))$ is harmonic, with $v$ the disk coordinate. The summed circle means of the two distances in the covers diverge on the parameter disk. Otherwise one contradicts the fact that almost every radius has at least one noninterior projection limit, by local properness and finite fibers of the normalization as in the cited proof.

A projected radial geodesic of length $d$ can be replaced in the same class by a path with $O(1+d)$ seam crossings and compact prefix length bounded by $C(1+d)$ times the exponential of its maximal cusp penetration. The penetration is bounded by $C+C\log(2+d)$ plus a positive harmonic function on the cover. Indeed at most $Ce^m$ disjoint cusp horoballs have initial distance in $[m,m+1)$ and each casts an angular interval of size at most $Ce^{-m-s}$ for penetration $s$. The supremum of the positive excess over $3\log(2+m)$ is integrable, and the Poisson extension bounds penetration along radial segments up to the stated errors. Use compact collars to count crossings and radial projection in cusp charts to shorten excursions. Hence the mean logarithm of $2+\ell+N$ is bounded above by a constant plus a constant times the logarithm of one plus the summed mean distances. The mean selected-end heights dominate those distances up to fixed factors and additive constants. Taking points where their ratio to the logarithmic cost becomes arbitrarily large gives (3).
## 3. The four possible terminal coordinates

For a terminal path with $N_1$ crossings apply the reduction in Section 1 until the final trace is in its original exterior. Number the steps now in reverse order, so that we start with this original trace and determine the requested one. Denote its original large coordinate by $T=t e^{i\theta}$. The sign of $T$ is fixed by this convention. Every terminal coordinate in the successive steps is among

$$
                         T,\quad g(T),\quad -T,\quad -g(T).
$$

Consecutive ones alternate between the large and bounded types. A reduction changes the signs of the two functions by at most a common sign at each stage, so on the final ray each neighboring pair has precisely this form. For a fixed field let $A,B$ denote the coefficients in the order of the original large variable and its opposite. Thus $(A,B)$ is $(\alpha,\beta)$ or $(\beta,\alpha)$ and $AB=-p$. We use a real base $b$ in both variables.

### Bounds and removal of retraced steps

For brevity let $M=2+\ell+N$ for the two paths at a selected point. A factor $e^{C M^C}$ below has constants depending on the fixed geometry, frequency and any stated angular margin. The trace bounds on all compact prefixes are at most this large. Indeed the original trace uses a contour slightly within the oval, with the regular and logarithmic terms of the [Hankel series](https://dlmf.nist.gov/10.8). The period counts are bounded by $C(1+\ell)$ by the fixed contour clearance. The compact coordinate lengths at every step are bounded by $C(1+\ell)$ since the only changes on the surface are conjugation, exchange and signs and one may use an invariant metric on the compact part. Bounded kernels and Gronwall cost at most $C(1+\ell)e^{C(1+\ell)}$ per step. On the original ray the scattered trace has bound $C(1+\ell)e^{C\sqrt t}$.

For neighboring functions $x(t),y(t)$ of the terminal radius, and their traces $f_x,f_y$, the circle calculation is replaced by the exact oval relation

$$
 \begin{aligned}
 L_{xy}f_x+L_{yx}f_y&=H(t),\qquad |H(t)|\le e^{C M^C+C\sqrt t},\\
 L_{xy}f(t)&=f(t)+\int_{t_0}^t
      J_u(x(t)-x(s),y(t)-b)x'(s) f(s)\,ds .
 \end{aligned}
 \tag{4}
$$

This follows from (1) with zero left side. Only the bounded histories and the base term enter $H$, and at most one of the two terminal coordinates is large. Each occurrence of a coordinate initially has its own history.

For any fixed $\epsilon>0$ sufficiently small, all the operators and their inverses are bounded independently of terminal radius and angle in the norms $\sup_{t\ge t_0} e^{-\gamma t}|f(t)|$ on finite intervals, $\epsilon\le\gamma\le k/2$. Indeed for bounded $x$ the integral kernel is bounded by

$$
               C t s^{-3} e^{C\sqrt{(t-s)/s}}
$$

by (2), so its weighted integral is $O_\epsilon(t^{-2})$. For large $x=\eta T$, $\eta=\pm1$, replace $y(t)-b$ by $y(\infty)-b=h$. This gives exactly $\exp(-p h\eta e^{i\theta}\mathcal I)$, where $\mathcal I$ is integration from $t_0$ on the ray parameter. Its inverse is the same expression with $-h$. The kernel error has bound $C t^{-2}(1+t-s)^C e^{C\sqrt{t-s}}$. The series and the exponential weight give the uniform inverse bound by taking $t_0$ large. The same bounds apply with any larger lower endpoint.

It follows that the actual answer on a ray differs from the following calculation by at most $e^{C M^C+\epsilon t}$. Start with $e^{A T+B b}$ and at each step apply the homogeneous transfer $-L_{yx}^{-1}L_{xy}$. Indeed all the terms omitted in doing so have the $\epsilon$-weighted bound, with at most $C_\epsilon^N$ amplification. Two successive steps going back along the same edge give inverse operators exactly, even if their original compact histories differed. Cancel such steps repeatedly. The remaining walk on the four-cycle is described by an integer $n$, positive for the indicated order $T,g,-T,-g,T,\dots$ and negative in the reverse order. Its length is $|n|\le N_1$. In particular the terminal coordinate is

$$
 x_n(T)=
 \begin{cases}
       (-1)^{n/2} T & n\text{ even},\\
       (-1)^{(n-1)/2}g(T) & n\text{ odd}.
 \end{cases}
 \tag{5}
$$

For any angle the crude bound for the full trace is

$$
             e^{C M^C+\max(\epsilon,\Re(Ae^{i\theta}))t}.
 \tag{6}
$$

### A relative estimate independent of the word length

On a sector with $\Re(A T)\ge\delta t$, $\delta>0$, the leading trace at $x_n(T)$ is

$$
                     (-1)^n e^{A T+B h_n},\qquad
 h_n=\begin{cases}
         n c+(-1)^{n/2}b& n\text{ even},\\
         n c& n\text{ odd}.
      \end{cases}
 \tag{7}
$$

More precisely the relative error is $O_\delta((1+N)^2/t)$ whenever $t\ge C_\delta M^{C_\delta}$, with the exponent taken sufficiently large. We prove this estimate because multiplying a fixed relative error bound by a constant at every crossing would not be justified by (3).

For the homogeneous calculation the traces are holomorphic on a sector about the final ray beyond the cutoff. To specify the lower endpoints, start on the original cutoff ray and continue along the cutoff arc to each evaluation ray. The homogeneous calculation on a single ray with those fixed starting points is given by (4) with no histories. Equivalently it is a sequence of holomorphic Volterra equations in the large variable with integration from a fixed $T_0$ of modulus $t_0$. The kernels are holomorphic for $|T|\ge t_0$. On a bounded angular continuation the compact arcs cost at most $e^{C M^C}$ by the compact estimates. On the new rays their history terms are bounded by $e^{C M^C+C\sqrt t}$. Formula (6) therefore holds also for all these holomorphic intermediate functions. This use of a common starting point permits Cauchy estimates in the angle variable.

Fix an evaluation point of modulus $t$ and take an initial complex disk about it of radius $\kappa t$ so small that the margin of real growth is still at least $\delta/2$ times the modulus. Decrease the disk radius by $4h$ per transfer, where $h=\kappa t/(8(1+N))$. Choose $\epsilon<\delta/8$. After normalization by $e^{A T}$ and the appropriate constant in (7), all intermediate traces are bounded by $e^{C M^C}$ also along the earlier part of each ray in this disk of angles. We give the one-step estimate in detail.

On the input disk let $f$ be the input trace normalized by its proposed leading term. Suppose $\sup |f|\le K$, $K\ge1$. Take an output point $T'$ in the smaller disk of radius reduced by $4h$, with $t'=|T'|$. On the last radial interval $[t'-h,t']$ the input differs from its value $f(T')$ by at most $C K(t'-s)/h$ by Cauchy's estimate. In the normalized version of (4), the integral kernels have an extra factor $e^{-\mu(v-s)}$ at output radius $v$, with $\mu=A e^{i\arg T'}$, $\Re\mu\ge\delta/2$. Their absolute values are bounded by $C_\delta e^{-\delta(v-s)/3}$ on this interval, absorbing the square-root exponential. In the bounded-coordinate operator the integral norm on this interval is $O_\delta(t^{-2})$, and in the large-coordinate operator replacement by the constant $y(\infty)-b$ has the same error.

On a constant normalized input the resulting large-coordinate multiplier is

$$
 1+\int_0^\infty \eta e^{i\arg T'} J_u(\eta e^{i\arg T'}v,y(\infty)-b)
                      e^{-\mu v}\,dv
                 =e^{B\eta(y(\infty)-b)}
 \tag{8}
$$

by the series. The bounded-coordinate multiplier is one. These give the constants (7) by division and the minus sign in the transfer. An edge between $\eta T$ and $\xi g(T)$ contributes the signed product $\eta\xi c$ going to the bounded side, and its negative in the reverse direction, after removing the base term at a large coordinate. Thus each forward step adds $c$ and each backward step subtracts $c$. Ratios of adjacent normalization constants have bounds independent of $n$.

Test the normalized output equation on the constant candidate $f(T')$. At radius $v$ in the last interval its residual is bounded by

$$
 C_\delta K\big((1+t'-v)/h+t^{-2}\big)
                  + e^{C M^C-\delta(v-(t'-h))/4}.
 \tag{9}
$$

Indeed the first term bounds the input variation and replacement errors. The second includes the missing constant convolution tail, both traces' histories before the last interval by (6), and the compact histories. For earlier points the normalized kernels are bounded by a polynomial times $e^{C\sqrt{v-s}-\delta(v-s)/2}$, using (2) and (4). The polynomial is absorbed by the exponential decay for $s\le v/2$, and on $s\ge v/2$ the prefactors are uniformly bounded. Compact histories after normalization cost $e^{C M^C+C\sqrt v-\delta v/2}$.

Apply the inverse of the output operator restricted to this interval, using the norm $\sup e^{-\delta(t'-v)/8}|\cdot|$ on normalized functions. This is the previous weighted bound with rate $\Re\mu-\delta/8$ before normalization. Equation (9) shows the difference of the output from $f(T')$ at the endpoint is bounded by

$$
                 C_\delta K/h+e^{C M^C-\delta h/8}.
$$

Take the threshold on $t$ sufficiently large in terms of $M$. The second term is then bounded by $1/h$. Starting at one, the normalized suprema increase by at most factors $1+C_\delta/h$, and the relative errors sum to $O_\delta((1+N)^2/t)$. This proves (7) with the stated error. The omitted inhomogeneous terms are exponentially smaller there. The proof applies on any fixed closed growth sector with the cutoff paths rotated by a bounded angle.

## 4. Comparing the two paths

Use the sequence in (3). At least one actual coordinate is bounded at an end. We can exchange the physical coordinates and assume this is the first. For a given pair of paths their reduced integers are $n,m$ and the starting large variables are $T,S$. Thus $n$ is odd. When one end is still compact only its compact bound is used. For one field write $A,B$ for the exponential coefficients in the order of the first starting variable and $A',B'$ for the order of the second.

In (1) consider the trace at each endpoint together with its own terminal ray integral. If a real growth rate $\Re(A T)$ or $\Re(A'S)$ is at least $\delta R$, its corresponding contribution has the following form up to relative $o(1)$, uniformly along the sequence.

* At a bounded coordinate it is (7).
* At a large coordinate $\eta S$ opposite a bounded coordinate tending to $\xi c$, with $\eta,\xi=\pm1$, it is
$$
                   e^{A'S+B'(m+\eta\xi)c}.
 \tag{10}
$$

Indeed for the bounded ray of modulus comparable to $R$ the integral kernel is bounded by $C R s^{-3}e^{C\sqrt{R(1/s^2-1/t^2)}}$, using $t$ for its terminal radius. The first half is exponentially smaller by (6) and (3), and on the second half (7) and the growth weight give relative $O_\delta(R^{-2})$. For the large ray, apply the multiplier (8) with the fixed opposite endpoint, using (7) on the last half and (6) for the earlier portion. When the opposite point at first is only known to be bounded, use its actual value in place of $\xi c$ in (10), adding $B'\eta(x_n(T)-\xi c)$ to the exponent. This changes the modulus by a bounded factor. Once both radii are comparable to $R$ it costs a relative $O(R^{-2})$. For either type the crude bound on a contribution without positive growth is

$$
        \exp\{C M^C+C\sqrt R+\max(\epsilon R,\Re(A T))\}
$$

in the corresponding variable by (6). All compact terms have bound $e^{C M^C+C\sqrt R}$.

Select the signed field maximizing the two real rates. The larger is at least $\delta_* R$ for a fixed $\delta_*>0$ by nonparallelism, since the real forms in each possible starting order span the real dual plane. Choose $\epsilon$ sufficiently small in terms of $\delta_*$. The smaller rate must be at least $\delta_*R/2$ for that same field by the preceding estimates. In fact the leading constants in (7) and (10) and their inverses cost at most $e^{C(1+N)}$, while every fixed power of $M$ is $o(R)$. Thus both endpoints are in end charts with both radii comparable to $R$.

Write the two main terms as $a_1 e^{A T},a_2 e^{A'S}$. At a sufficiently far point $(T_*,S_*)$ of the sequence choose $C_0$ so that

$$
 a_2 e^{A'C_0}=-a_1,\qquad
 S_*=(A/A')T_*+C_0+o(1).
$$

Here $|C_0|\le C R$ and $|\Re(A'C_0)|\le C(1+N)$. Continue in a narrow sector about $T=T_*+x/A$, $x\ge0$, with a small fixed tube about the affine solution for $S$. Both moduli are at most $C(R+x)$ and both real rates at least a positive multiple of $R+x$. Rotate the terminal paths by bounded angles at the cutoff, keeping the same signs and histories up to bounded additions. The relative estimates above are uniform there and become arbitrarily small on taking the starting point sufficiently far. Rouché's theorem on a small fixed circle in $S$ about the affine solution gives one simple scalar root, hence a holomorphic graph extending the joint zero germ. All four equations hold on it by continuation. With the paths now fixed, (7) gives

$$
                      S=(A/A')T+C_0+O(1/T).
 \tag{11}
$$

The other incident direction must give the same ratio $A/A'$. Otherwise on a ray in the sector the two real rates differ, and a common choice of sign makes the larger strictly positive, contradicting the same estimates. Opposite starting orders would give different ratios for the two nonparallel directions. Thus the starting orders agree. Since the two final coordinates are in opposite planes, $m$ is even. In particular the previously selected bounded end cannot be paired with another bounded end. Use

$$
             \xi=(-1)^{(n-1)/2},\qquad \eta=(-1)^{m/2}.
$$

The actual pair is now $\xi g(T),\eta S$, and $S=T+C_0+O(1/T)$.

### The next coefficient

For a fixed path and growing sector the refinement of (7) is

$$
        f_n(T)=(-1)^n e^{A T+B h_n}
                  \left(1+\frac{3n B q}{T^2}+O(T^{-3})\right).
 \tag{12}
$$

We verify this rather than treating the four states as independent copies. For an edge between bounded $\xi g(T)$ and large $\eta T$, the large-coordinate operator in (4) on $e^{A T}(1+d/T^2+O(T^{-3}))$ gives

$$
       e^{A T+B\eta(\xi c-b)}
                      (1+(d+B\eta\xi q)/T^2+O(T^{-3})).
 \tag{13}
$$

Indeed the convolution on the constant part has multiplier (8) with $y(t)=\xi g(T)$ in place of its limit, and variation of $T^{-2}$ in the integral gives only $O(T^{-3})$ by exponential weighting. The bounded-coordinate operator on that same input gives

$$
       e^{A T}(1+(d-2B\eta\xi q)/T^2+O(T^{-3})).
 \tag{14}
$$

To see this use the complex integration variable $V$ along the ray. On the last half, $(\xi g)'(V)=-2\xi q/T^3+O((1+|T-V|)/|T|^4)$, and

$$
     J_u(\xi(g(T)-g(V)),\eta T-b)
                        =-p\eta T+O(1+|T-V|).
$$

The integral of $e^{A(V-T)}dV$ is $1/A$ up to an exponentially small error. The coefficient added is $2p\eta\xi q/A=-2B\eta\xi q$. Earlier history is exponentially smaller. In both calculations an $O(T^{-3})$ residual stays of that order under inversion: use the norms of (4) with the extra weight $t^3$, increasing the cutoff so that $(t/s)^3\le e^{3(t-s)/t_0}$ preserves a positive margin. The same constant convolution inverse and small error bounds apply. Starting at the original trace, (13)–(14) therefore add $3B\eta\xi q$ going from large to bounded and subtract it in reverse. Each forward step adds $3B q$ and each backward step subtracts it. This proves (12).

At the actual pair the bounded-side contribution uses (14) with $\eta S$ in place of $\eta T$, changing only the $O(T^{-3})$ term. The large-side contribution uses (13) with $\xi g(T)$ at the endpoint and $S$ along its ray. Since $S=T+O(1)$ the same precision applies. Thus on a smaller sector with a growing sign for each direction the equality of the two contributions up to opposite sign reads

$$
 \begin{aligned}
 e^{A T+B n c}
   \left(1+\frac{B q(3n-2\eta\xi)}{T^2}+O(T^{-3})\right)
 &=
 e^{A S+B(m+\eta\xi)c}
   \left(1+\frac{B q(3m+\eta\xi)}{T^2}+O(T^{-3})\right).
 \end{aligned}
$$

Taking the leading equality and then the local logarithm at one gives

$$
       e^{A C_0+B(m+\eta\xi-n)c}=1,\qquad
       A(S-T-C_0)=3B q(n-m-\eta\xi)T^{-2}+O(T^{-3}).
 \tag{15}
$$

The two ratios $B/A$ differ. Since $q\ne0$, we get $n=m+\eta\xi$. The two real leading equations now give $C_0=0$. This proves the asserted one-step relation, without assuming a bound on the original integers or excluding coincidences of the phases.

## 5. Exact equality and the physical conclusion

For $S=T$ the two coordinates in (5) are adjacent and satisfy $P(z)P(w)=1$. We need a quantitative bound on the current determination there. Use the same starting point on the large ray for both homogeneous calculations of Section 3. Paths to it may be different. Their compact histories and their original scattered traces cost $O_\epsilon(e^{\epsilon |T|})$ for each fixed $\epsilon>0$ and fixed bounded angular continuation, since the paths and integers are now fixed. The two homogeneous walks of signed lengths $n,m$ agree up to one extra step on one side because $|n-m|=1$. The homogeneous equation (4) thus cancels their contributions **exactly** in (1) at $S=T$. The same bound with any larger arbitrarily small exponent covers the remainder after the terminal integrals, whose kernels cost at most a polynomial times $e^{C\sqrt{|T|}}$. This reasoning does not require the two histories to agree on the original physical lift.

On each closed angular interval of strict growth for a signed field the normalized scalar equation near $S=T$ is $1-e^{A(S-T)}+O(1/|T|)$ up to sign. At the center the normalized value is exponentially small by the last paragraph. Cauchy estimates and Rouché's theorem give a unique simple root in a small fixed disk and $|S-T|\le C e^{-c_0|T|}$ there for a constant $c_0>0$. Cover an angular interval wider than $\pi$ and narrower than $2\pi$ by finitely many overlapping growth intervals from the four signed fields, possible by nonparallelism. Start with (11). On overlaps the next scalar root agrees with the joint graph by local uniqueness, and the other equations continue by the identity theorem. Hence $S-T$ is holomorphic and exponentially small throughout such a sector outside a fixed radius. It vanishes identically. Indeed on a translated closed half-plane in that sector a nonzero bounded holomorphic function would have integrable negative boundary logarithm against harmonic measure by Jensen's inequality and Fatou's inequality, whereas the exponential estimate gives a divergent logarithmic integral.

The relation $P(z(x))P(w(y))=1$ now holds identically on the joint curve by analytic continuation. On the initial real arc it gives $|P(z)|=1$, a contradiction. Thus **every physical common zero arc on a reached determination lies on the original oval**.

Suppose $D'$ matches both patterns. By Rellich uniqueness the fields agree in the unbounded common exterior. A point of the competitor outside $D$ gives an exposed competitor patch there by the last exit along a path to infinity through the connected exterior of $D$. This supplies a common zero arc, taking a regular analytic part by the planar nodal structure of a real quadrature and avoiding the finite critical values of the projections. Hence $D'\subseteq D$. Contact with the original oval forces local equality of walls by the same argument using the true field's analytic extension through the oval. Contact is therefore open and closed on each original boundary component, and the connected competitor exterior forces inclusion of the whole corresponding solid.

Suppose a boundary component is missed. There is a free collar of that component. If the competitor occupies any of its interior, follow a path into that material from the collar staying in the original component and avoiding the finitely many branch values and puncture images. Reach the collar from the common exterior and lift the whole path under the first projection of $X$, using the exchanged conjugate lift for the other variable. The fields agree from the fluid side up to first contact by analytic continuation. The local chart there is regular, so a competitor patch is a physical joint zero arc off the original level, again impossible.

If the whole component is omitted, its focus $c$ or $-c$ is a free point of the competitor. Approach it inside this component along $z=\pm g(T)$, $T$ on a ray to infinity, and $w=\bar z$. Reach the ray by a fixed physical path from the original exterior crossing the level once, avoiding the finitely many exceptional points before the limit. This gives a terminal ray on $X$ up to a sign of $T$. The competing fields and their first derivatives remain bounded near the focus. By agreement under continuation both complex partial derivatives on the physical path are bounded, being linear combinations of those first derivatives. Differentiating (1) on the two bounded paths gives a bound for $|F'(z)|+|G'(w)|$ by a constant times one plus the two current trace moduli and their arc-length integrals. All kernel derivatives remain bounded. The paths have equal finite lengths by (2), so integration and Gronwall give bounded traces. But (7) on the first ray forces exponential growth for a choice of signed field, since the two directions are nonparallel. This contradiction excludes an omitted component and proves the theorem.

## Checks and scope

The [exact tests](check_cassini_ovals.py) check signed walks, the convolution coefficients, and the algebra leading to (15). They are separate from the analytic proof. The result does not cover a singular figure-eight boundary or parallel directions. For higher-degree polynomial levels more than two roots can be chosen at each step. After removing retraced steps the walk then need not follow a single cycle, so the integer conclusion in (15) would need another argument.
