# Two directions at an isolated singularity of a disk array

For a fixed planar array of sound-soft disks we derive a local restriction on a common zero arc of two total fields. It uses the two prescribed directions at the **same** point of the continued arc. It requires nonparallel directions. The radii, number and positions of the disks are arbitrary.

## 1. A strip free of centers

Let $D$ be a finite nonempty union of disks with disjoint closures and positive radii, and let $\Gamma$ be a regular real analytic arc in the fluid. Suppose the total fields of $D$ at a common $k>0$ vanish on $\Gamma$ for two prescribed directions $d_1,d_2$ with $d_1\ne\pm d_2$. Identify vectors in the plane with complex numbers and put
$$
                    z=x_1+ix_2,\qquad w=x_1-ix_2 .
$$
The analytic reflection function $f$ is defined locally by $f(z)=\bar z$ on $\Gamma$. It is holomorphic with nonzero derivative. Its Schwarzian derivative is
$$
             \mathcal S f=\frac{f'''}{f'}-\frac32\left(\frac{f''}{f'}\right)^2.
$$

**Theorem.** Let $w=f(z)$ be any continuation of the complexified arc through finite, locally invertible holomorphic charts. At every disk center $c$ reached in such a chart,
$$
                              \mathcal S f(c)=0 .                 \tag{1}
$$
In fact the same holds at every finite image of infinity under a nonempty reduced word of circle inversions, as described below. This is a statement about continuation of the **curve**. Its two projections may cross physical disks.

**Consequences.**

* If $\Gamma$ is not part of a line or circle, a neighborhood of each compact subarc contains no disk center. Its width can be chosen using the arc alone, independently of $k$, the directions and the entire array. It excludes the other finite images of infinity too.
* Let $W$ be a noncircular analytic Jordan domain. Compare $A\cup K$ and $A\cup W$, where $A\cup K$ is a disk array, $\overline K\subset W$ and $\overline A$ is outside $\overline W$. Agreement for the two waves forces **every center, including every exterior center in $A$, to stay a fixed positive distance from $\partial W$**. Thus if any center lies in the prescribed strip, the two waves distinguish this fixed pair. No separation between the reflected images of exterior disks and the inner disks is assumed.
* More generally one can inspect the full chart away from the strip. Only the discrete zero set in (1) is available for centers unless the arc is circular or straight.

Indeed $\mathcal S f$ is holomorphic on each such chart. If it vanishes identically then $f$ is fractional linear, by integrating $(f''/f')'=(f''/f')^2/2$. The identity $f(z)=\bar z$ then puts the physical arc on a line or circle, by multiplying out and taking a nontrivial real or imaginary part. Otherwise its zeros are isolated. Shrink the neighborhoods of the compact arc to remove all zeros off the arc. The arc itself is in the fluid. For a closed wall use compactness around the whole curve, and use exterior uniqueness to obtain the common physical zeros on $\partial W$. The assertion concerns centers and the other marked points, not the full disks.

## 2. Characteristic traces and the marked points

We recall the continuation facts used from [the disk-array proof](../scratchpad/disk-array-schottky.md), Experiments 1–3. For a disk with center $c$ and radius $a$ the reflection in the physical plane is $x\mapsto c+a^2/(\bar x-\bar c)$. In the independent coordinates use the holomorphic maps between two copies of the sphere,
$$
       z\longmapsto \bar c+\frac{a^2}{z-c},\qquad
       w\longmapsto c+\frac{a^2}{w-\bar c}.
$$
Start at infinity in either coordinate, and apply a nonempty word, never using the same disk twice consecutively. In the final coordinate the image is a finite **mark**. In particular the first images are the centers or their conjugates. Marks in each coordinate are isolated in the closure of all marks and infinity. The remainder of the closure consists of the limits of infinite words. These closed sets are zero dimensional, by the disjoint nested disks with diameters decreasing geometrically in the word length. We write $\Sigma$ for the closed set in $z$ and $\bar\Sigma$ for the one in $w$.

Fix physical exterior anchors $z_0,w_0=\bar z_0$. For one of the directions $d$ write $I=\exp(ik(\bar d z+d w)/2)$, $W^s$ for the continued scattered field and
$$
       F(z)=W^s(z,w_0),\quad G(w)=W^s(z_0,w),\quad
       p=k^2/4,\qquad R(u,v)=\sum_{j\ge0}\frac{(-puv)^j}{(j!)^2}.
$$
We use $W^s$ only for this field, with $W$ in Section 1 denoting a domain. The characteristic formula is
$$
 \begin{aligned}
 W^s(z,w)={}&F(z)+G(w)-W^s(z_0,w_0)R(z-z_0,w-w_0)\\
     &+\int_{z_0}^z R_u(z-s,w-w_0)F(s)\,ds
      +\int_{w_0}^w R_v(z-z_0,w-t)G(t)\,dt .
 \end{aligned}                                                     \tag{2}
$$
One verifies it by the trace values and $W^s_{zw}=-p W^s$. In particular
$$
 |R(u,v)|\le e^{2\sqrt{p|uv|}},\qquad
                 |R_v(u,v)|\le p|u|e^{2\sqrt{p|uv|}} .
$$
The following points about the determinations in (2) are important.

1. The traces continue along all paths missing their closed marked sets. On a native exterior lift at infinity they grow at most as $C\exp(C\sqrt{|z|})$ or $C\exp(C\sqrt{|w|})$ on a fixed turn. At an isolated finite mark the difference between any two lifts of the same trace is bounded by $C_\epsilon\exp(\epsilon/r)$ for every $\epsilon>0$ on fixed angular turns, where $r$ is distance to the mark. This last assertion is the loop-difference estimate of Experiment 2 of the disk-array proof. It allows us to compute a growing exponential on a convenient lift.
2. Along the continued zero curve an isolated mark in one coordinate must pair with an isolated mark in the other. This is the [local comparison of marked sets](../scratchpad/disk-arrays-against-semialgebraic-rivals.md), Section 2. Only a locally invertible finite chart is needed here. To recall why it applies, remove the two inverse images of the closed marked sets along a chain of charts. Their finite union locally does not disconnect the charts, so the identities reach the remaining points by paths. At an isolated mark opposite an ordinary point, (2) on the zero curve would be a bounded-kernel integral equation extending the singular trace through the mark, impossible by its positive exponential type. The inverse comparison and closure identify the two sets in the chart and hence their isolated points. The same path argument on a general parameter surface is given in [the parametrized-arc proof](../scratchpad/disk-array-entire-parametrized-rivals.md).

The modulus of the exponential rate alone in these arguments does not give (1). We now compute the complex leading factor and its first correction.

## 3. One more term at every mark

Use $T$ as a large variable in the copy of the sphere in which a word starts. In that coordinate and the opposite one write the incident exponential as $\exp(\alpha T+\beta Y)$, so
$$
 (\alpha,\beta)=(ik\bar d/2,ikd/2)\quad\text{or}\quad(ikd/2,ik\bar d/2),
                         \qquad \alpha\beta=-p .
$$
Write $X_j(T)$ for the successive holomorphic images under the word, $X_0(T)=T$. If the first disk has radius $a$, put
$$
             X_1(T)=c_*+\frac{a^2}{T-c^*}.
$$
Thus $c_*$ is the center in the opposite coordinate and $c^*=\overline{c_*}$. For every $j\ge1$, $X_j$ is fractional linear, finite at infinity with nonzero derivative in $1/T$. Write $H_j$ for the trace $F$ or $G$ in the coordinate of $X_j$.

**Expansion.** For a word of length $j\ge1$ on a closed sector with $\Re(\alpha T)\ge \delta |T|$, $\delta>0$,
$$
  H_j(X_j(T))=(-1)^j e^{\alpha T+\beta c_*}
                 \left(1+\frac{2\beta a^2}{T}+O(|T|^{-2})\right).
                                                                    \tag{3}
$$
On general fixed turns we also have, for each $\epsilon>0$,
$$
           |H_j(X_j(T))|\le C_\epsilon
                 \exp(\max(0,\Re(\alpha T))+\epsilon |T|).        \tag{4}
$$
Both statements hold on every fixed lift. In particular the leading exponential distinguishes opposite growth rays even though the absolute maximum over one turn is the same.

### The first disk

Interchange the coordinates if necessary to start in $z$. Evaluate the zero identity of the first disk using (2) at $z=T$, $w=X_1(T)$. Use the lift on which the path out to $T$ is in the physical exterior and the opposite path is reflected from it, starting on the disk boundary. The identity continues from that boundary arc. Up to fixed compact paths we can use a radial ray $T=e^{i\theta}t$, $t\ge t_0$ large, and its image $X_1(T)$. Put $H(T)=G(X_1(T))$. In (2) the terms from the $F$ trace, the fixed paths and the anchor cost $C\exp(C\sqrt t)$, by the native estimate and the kernel bounds. Thus
$$
     H(T)+\int_{T_0}^T L(T,S)H(S)\,dS
           =-e^{\alpha T+\beta X_1(T)}+O(e^{C\sqrt t}),             \tag{5}
$$
where $T_0=e^{i\theta}t_0$ and
$$
       L(T,S)=R_v(T-z_0,X_1(T)-X_1(S))X_1'(S).
$$
On $S=e^{i\theta}s$, $t_0\le s\le t$, we have
$$
             |L(T,S)|\le C\frac{t}{s^2}
                               \exp(C\sqrt{(t-s)/s}).             \tag{6}
$$
This uses $|X_1(T)-X_1(S)|\le C(t-s)/(ts)$. With the weight $e^{-\lambda(t-s)}$ for any $\lambda$ bounded below by a positive number, the integral of (6) is $O(1/t)$ for large $t$. For $s\ge t/2$ use $t/s^2\le4/t$ and integrate the exponential weight. For $s<t/2$ the decay $e^{-\lambda t/2}$ absorbs the square-root exponential and the polynomial factors.

Taking $\lambda=\max(0,\Re(\alpha e^{i\theta}))+\epsilon$, the supremum of $e^{-\lambda s}|H(e^{i\theta}s)|$ up to any finite upper limit is bounded independently of that limit. Indeed choose $t_0$ large enough that the weighted kernel norm is below $1/2$, moving earlier history to the error term. This proves (4). On a growing sector take $\lambda=\Re(\alpha e^{i\theta})\ge\delta$ without the extra $\epsilon$. The same bound followed by (5) gives
$$
                        H(T)=-e^{\alpha T+\beta c_*}(1+O(1/t)).
$$

For $t/2\le s\le t$, the series for $R_v$ gives the more precise estimate
$$
                  L(T,S)=\frac{p a^2}{T}
                             +O((1+t-s)/t^2).
$$
Indeed $R_v(u,v)=-p u+O(|u|^2|v|)$ when $|uv|$ is bounded, and $X_1'(S)=-a^2/(S-c^*)^2$. Substituting the leading estimate for $H(S)$ into (5) now gives
$$
         \int_{T_0}^T L(T,S)H(S)\,dS
             =-e^{\alpha T+\beta c_*}
                        \left(\frac{p a^2}{\alpha T}+O(t^{-2})\right).
$$
Here $\int_{T_0}^T e^{\alpha(S-T)}\,dS=1/\alpha+O(e^{-\delta t/2})$ for large $t$, and the earlier half of the ray is exponentially negligible after division by $e^{\alpha T}$. The incident term in (5) has relative coefficient $\beta a^2/T$. Moving the integral to the right adds $-p a^2/(\alpha T)=\beta a^2/T$ to that coefficient. This proves (3) for $j=1$. The estimates are uniform on closed angular sectors by taking compact joining arcs at $t_0$, with a finite subdivision if needed. Differences between lifts are smaller than every positive exponential in $t$ in the sense of Section 2, so both bounds transfer to any fixed lift.

### Further reflections

At step $j\ge2$ use (2) on the circle relating $X_{j-1}(T)$ and $X_j(T)$. Choose the corresponding lifts from that physical circle, using the previous estimates on the reached lift. Both endpoints stay finite. The incident term and all fixed history terms are bounded, and both terminal kernels in the variable $S$ are bounded by $C/s^2$, since both derivatives $X_{j-1}'(S),X_j'(S)$ are $O(s^{-2})$. Their weighted integral norms are now $O(t^{-2})$ by the same split. The very same supremum argument gives (4), and on growing sectors gives
$$
              H_j(X_j(T))=-H_{j-1}(X_{j-1}(T))
                                  + O(e^{\Re(\alpha T)}t^{-2}).
$$
Again the loop differences transfer these estimates to all lifts. This proves (3) by induction. It also shows that on a growing sector a terminal integral in (2) with a bounded kernel and such a finite endpoint costs only $O(e^{\Re(\alpha T)}t^{-2})$. The latter argument works as well along a tail $T'=bT+c+O(1/T)$ with $b\ne0$ and $\Re(\alpha T')$ increasing at a fixed positive asymptotic rate along the ray, since the endpoint derivative in $T$ is still $O(t^{-2})$.

## 4. Comparing the two incident directions

Let $p_1,p_2=f(p_1)$ be the paired isolated marks. Take the fractional linear word maps $X,Y$ ending at $p_1$ in the $z$ plane and $p_2$ in the $w$ plane respectively. Denote their lengths by $j,l$ and the radii and opposite-coordinate centers of their first steps by $(a,c_*)$, $(b,d_*)$. At this point their starting coordinate planes could be different. The continued graph has the form
$$
    z=X(T),\qquad w=Y(T'),\qquad
    T'=Y^{-1}(f(X(T)))=B T+C+\frac{D}{T}+O(T^{-2}),\quad B\ne0 .  \tag{7}
$$
All three coefficients are geometric, independent of illumination. In one illumination let $(\alpha,\beta)$ denote the exponential coefficients at the start of $X$ and $(\alpha',\beta')$ those at the start of $Y$.

First,
$$
                              \alpha=\alpha' B .                  \tag{8}
$$
If the two complex numbers differed, some ray would give one a strictly larger positive real growth rate than the other. Indeed their positive parts as real linear functions on directions determine the numbers. Use (3) for the larger and (4) for the other with sufficiently small $\epsilon$. Both endpoints are finite, so all fixed terms and the incident wave on the graph stay bounded. The integral for the larger trace is lower by two powers of $t$ as in Section 3, and the other integral has strictly smaller exponential rate by (4). Thus (2) cannot give a zero. Any needed ray can be reached by a fixed turn around the puncture. This proves (8).

If the starting coordinate types differed, (8) for $d_1,d_2$ would give the same value of $d/\bar d$ or its reciprocal for both directions. This would make the directions parallel, contrary to hypothesis. Hence the two words start in the **same** coordinate, so $\alpha=\alpha'$, $\beta=\beta'$, $B=1$. The lengths have opposite parity since the final coordinate types differ. Along a growing ray, (3) and (7) substituted in (2) give successively
$$
          e^{\alpha C+\beta(d_*-c_*)}=1,\qquad
                    2\beta a^2=\alpha D+2\beta b^2 .             \tag{9}
$$
The opposite signs in (3) give the plus sign on the right of the exponential identity. No integral contributes at relative order $1/T$.

The ratio $\beta/\alpha$ differs for the two prescribed waves. The second identity of (9) therefore gives
$$
                                 a=b,\qquad D=0 .                 \tag{10}
$$
In particular, the two first disks must have the same radius. Also, since $C$ differs from $\overline{d_*-c_*}$ by a number whose product with both $\alpha$ values has zero real part, the first identity gives
$$
                  C=\overline{d_*-c_*}.
$$
Indeed $\alpha\overline{(d_*-c_*)}+\beta(d_*-c_*)$ is purely imaginary. Thus if the first disks are different, the original two incident waves must each have equal phase at their two physical centers.

Finally (7)–(10) give $f(X(T))=Y(T+C)+O(T^{-4})$, since $Y'(T)=O(T^{-2})$. The fractional linear function $Y\circ(T\mapsto T+C)\circ X^{-1}$ therefore has the same value and first three derivatives as $f$ at $p_1$. Its Schwarzian is zero. This proves (1).

**What worked.** At the first reflection the integral in the characteristic formula contributes exactly as much to the $1/T$ coefficient as the incident wave. Later reflections do not change that relative coefficient. The two illuminations have different ratios $\beta/\alpha$, forcing the $1/T$ term in the coordinate change to vanish. The [checks](check_disk_reflection_jet.py) compare the coefficient with a direct Fourier–Hankel sum for a single disk. At $k=1$, $d=1$, center zero, $T=-it$ and fixed $z_0=2$, (3) predicts $t(-e^{-t/2}G(ia^2/t)-1)\to-a^2$. At $t=480$ the computed real parts are $-0.491815$ and $-1.566526$ for $a=0.7$ and $1.25$, respectively. These are numerical checks. In the local coordinates $X(T)=p_1+r/T$, $Y(T')=p_2+s/(T'-u)$, direct differentiation gives $\mathcal S f(p_1)=-6D/r$, also checked symbolically.

**Limit.** For antipodal directions the two ratios coincide. Also, continuation through a center is a condition on the wall chart. A disk array may place all its centers and reflected marks beyond the region reached by the chart. This argument by itself does not identify arbitrary disk arrays against all smooth rivals.
