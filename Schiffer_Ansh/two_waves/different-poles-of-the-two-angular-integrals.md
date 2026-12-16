# Two different incident poles exclude a common sequence at a fixed ratio

Use the rational planar setting of the [paired cusp theorem](paired-cusps-of-a-common-zero-curve.md), with two nonparallel directions at the same frequency. Fix lifts at $t=0$ and $u=r_j=\bar p_j$, so the first trace carries its incident exponential and the second is small. Use the translated physical coordinates $X=f(1/t)-f(1)$, $Y=\overline{f(\bar u)-f(1)}$, $\lambda=k^2/4$, and lifted logarithms
$$
           T=2\sqrt{-\lambda XY}=e^{h_1},\qquad s=T/(2X)=e^{x_1}.
$$
Fix the logarithmic constants in these identities on the two lifted ends.

**Theorem.** There is no sequence of simultaneous zeros of the two fields and their physical conjugates on these determinations with
$$
         \Re h_1\to+\infty,\qquad \Im h_1\to 2\pi n,\qquad
                        x_1\to x_0\in\mathbb C                             \tag{1}
$$
for any fixed integer $n$. The points need not be joined on one graph or even lie on curves. The analogous assertion holds with the coordinates exchanged.

We prove this by comparing two Laplace integrals. Sharing zeros forces their local expansions to have the same implicit root. We show how far along any regular integration segment the resulting estimates remain exponentially accurate. Taking two segments past opposite sides of just one incident pole then gives a contradiction. Only the original near-positive values of $T$ enter the physical estimates. All later rotations of $T$ are performed on auxiliary finite integrals.

## 1. Choosing the two fields

Write $s_0=e^{x_0}$ and use signed horizontal incident exponents
$$
              \alpha\in\{\pm ik\bar d_1/2,\ \pm ik\bar d_2/2\}.
$$
The signs are available since the physical conjugates vanish on the real arc and continue as well. For an admissible choice specified below put
$$
             p_\alpha=1-\tfrac12(\alpha/s_0+s_0/\alpha).
$$
The angular amplitude $A_\alpha(x)$ is meromorphic on the logarithmic plane. Its singularities are exactly the simple poles of
$$
                              \frac{\alpha}{e^x-\alpha} .                  \tag{2}
$$
In particular the residue in $x$ is one. Indeed the other summands in (10) of the [unequal-rate proof](two-growing-coordinates-unequal-rates.md) are entire in $x$ by the small trace bounds. The fixed logarithms and fixed turn $n$ in (1) keep the same function throughout the sequence.

For small fixed $\theta_0>0$, writing $y=x_1-x_0$, each such field must satisfy
$$
  \sqrt{\frac{T}{2\pi}}\int_{-\theta_0}^{\theta_0}
     e^{-T(1-\cos\theta)} A_\alpha(x_0+y+i\theta)\,d\theta
                            =O(e^{-c |T|}).                                \tag{3}
$$
Here are the choices justifying (3).

* If $|s_0|>|\alpha|$, every sign is allowed. The circle $\zeta=s e^{i\theta}$ encloses the incident pole and the incident contribution is exactly (15) of the [rational arc proof](rational-exteriors-and-algebraic-arcs.md).
* If $|s_0|<|\alpha|$, choose a sign with $\Re(\alpha/s_0)\le0$ in each direction. Use the contour from that proof enlarged about the pole angle to enclose it. Along an enlarged portion of radius factor $\rho$ the limiting real coefficient of $T$ is $(\rho+\rho^{-1})\cos\theta/2$. The enlargement can use bounded radii with this coefficient strictly below one, since the limiting cosine at the pole is nonpositive.
* If $|s_0|=|\alpha|$, every sign except $\alpha=s_0$ is allowed. Around the pole angle the limiting cosine is strictly less than one. A sufficiently small fixed enlargement there keeps the same strict gap.

In all three cases keep a fixed distance from the pole and leave the contour unchanged near the saddle. The small traces use (14) of the rational arc proof on the original circle. These estimates persist for $\arg T\to0$ by the strict exponential gaps.

Choose two such signed fields, indexed by $j=1,2$, so that the straight segment from zero to $p_1$ avoids $2,p_2$ and $p_1\ne0,2$. If the radii are unequal, take one sign per direction as above and let the first direction be one with nonreal $\alpha/s_0$. Then $p_1$ is nonreal. The two values are distinct since equality would require coincident exponents or their product equal to $s_0^2$, both impossible. If $p_2$ lies strictly between zero and $p_1$, interchange the two. In the equal-radius case the admissible values are $1-\cos\arg(\alpha/s_0)$ in $(0,2]$. At least two are distinct, since the four distinct points on a circle have at most two at any given real part and at most one is excluded. Use the smaller as $p_1$.

## 2. The Laplace integrals and their common formal root

Put $v=1-\cos\theta$ in (3) and combine the two halves of the interval. With $a_j(y)=A_j(x_0+y)$ the new integrands use
$$
     B_j(v,y)=
      \frac{a_j(y+i\theta)+a_j(y-i\theta)}{2\sqrt{1-v/2}},
              \qquad \cos\theta=1-v .                                    \tag{4}
$$
This is holomorphic near $(0,0)$ by evenness in $\theta$. The integral in (3) is now
$$
            \sqrt{T/\pi}\int_0^{1-\cos\theta_0}
                         e^{-Tv}B_j(v,y)\frac{dv}{\sqrt v}.                \tag{5}
$$
At $y=0$ the only possible nonzero singularities of (4) on continuation are $2,p_j$. The two exponentiated angle branches are the roots of $q+q^{-1}=2(1-v)$. A pole in (2) therefore occurs at
$$
               p_j(y)=1-\tfrac12(\alpha_j e^{-y}/s_0+s_0 e^y/\alpha_j).
$$
Near $p_1=p_1(0)$, exactly one of the two summands for $j=1$ has that pole. The roots in $q$ are distinct there and the angular derivative does not vanish. Consequently $B_1$ has a simple pole with nonzero residue, varying holomorphically for small $y$. In particular this pole cannot be canceled by any choice of the entire summands of the amplitude.

Let $n_j$ be the finite order at zero of $a_j$ and use $\tau=T^{-1/2}$, positive for positive $T$. Define
$$
  P_{j,l}(y)=\frac{\Gamma(l+1/2)}{\sqrt\pi}[v^l] B_j(v,y),\qquad
  Q_{j,N}(\tau,z)=\tau^{-n_j}
                   \sum_{l=0}^{N-1}\tau^{2l}P_{j,l}(\tau z).               \tag{6}
$$
We recall the local estimates and their use on a sequence. On a small fixed $y$ disk,
$$
 |P_{j,l}|\le C(C l)^l\quad(l\ge1),\qquad
        \operatorname{ord}_0 P_{j,l}\ge\max(0,n_j-2l).
$$
The first is Cauchy's estimate and the second follows from $\theta=O(\sqrt v)$. For every fixed $N$, (5) has the expansion in (6) before the division by $\tau^{n_j}$, with error $O_N(|T|^{-N})$ by Taylor expansion and the Laplace moments. In particular $n_j>0$ by (3). If $|y/\tau|$ were unbounded on a subsequence tending to infinity in that ratio, the $l=0$ term would dominate for any fixed $2N>n_j$ by the order bounds. Thus $y/\tau$ is bounded.

Pass to a subsequence with $y/\tau\to z_*$. For $2N>n_j$, $Q_{j,N}$ is holomorphic at $\tau=0$ and
$$
        Q_{j,N}(0,z)=a_{j,*}\,n_j!
             \sum_{l=0}^{\lfloor n_j/2\rfloor}
                     \frac{(-1)^l z^{n_j-2l}}{2^l l!(n_j-2l)!},
$$
where $a_{j,*}$ is the leading coefficient of $a_j$. This follows from the leading product $(y+i\sqrt{2v})^{n_j}$ with its even part and the moments in (6). The displayed Hermite polynomial has simple roots by the derivative and consecutive-degree recurrence in Section 2 of the [exterior pole proof](no-atoms-at-the-exterior-poles.md). By (3), $z_*$ is such a root for both fields.

On a fixed neighborhood of $z_*$ and $|\tau|\le d/\sqrt N$ one has $Q_{j,N}(\tau,z)=Q_{j,N}(0,z)+O(|\tau|)$ uniformly for small fixed $d$, also after one $z$ derivative. Indeed use the order bounds on the first finitely many terms and sum the rest as in (6) of that proof. Rouché thus gives a single simple root $z_{j,N}(\tau)$ near $z_*$ holomorphic and uniformly bounded on this disk. The absolute value of $Q_{j,N}$ there near the root is bounded below by a fixed constant times distance to the root, by closeness of its derivative to the nonzero limiting derivative.

For each fixed large $N$, (3) and (6) imply that both roots approximate $y/\tau$ on the **same sequence** to $O_N(|\tau|^{2N-n_j})$. Their holomorphic difference therefore vanishes at zero to order at least $2N-\max(n_1,n_2)$. The maximum principle after removing this zero gives
$$
         |z_{1,N}(\tau)-z_{2,N}(\tau)|
                   \le C 2^{-2N+\max(n_1,n_2)}
                   \qquad (|\tau|\le d/(2\sqrt N)).                       \tag{7}
$$
No convergent series or analytic parametrization of the proposed sequence has been assumed.

## 3. Exponential agreement along a regular segment

Take a straight segment $[0,L e^{i\phi}]$ on which both $B_j(v,0)$ in (4) extend holomorphically to a neighborhood, starting with their germs at zero. Use their continuations for small $y$ as well. We take $-\pi<\phi<\pi$ and the corresponding continuous determinations of all square roots. Define
$$
      F_j^\phi(T,y)=\sqrt{T/\pi}\int_0^{L e^{i\phi}}
                           e^{-Tv}B_j(v,y)\frac{dv}{\sqrt v}.
$$
In every closed subsector of $|\arg T+\phi|<\pi/2$, for large $|T|$ this has a unique root $y_j^\phi(T)$ with $y_j^\phi(T)/\tau$ in a small fixed disk about $z_*$. Indeed the scaled integral divided by $\tau^{n_j}$ converges uniformly there to the simple limiting polynomial by the fixed-order expansion along the ray. The root is holomorphic on each such terminal subsector. One may use a continuous logarithm of $T$ there, with the same determination on overlaps.

**Estimate.** For $0<L'<L$ on each such subsector,
$$
                 |y_1^\phi(T)-y_2^\phi(T)|
                         \le C e^{-L'\Re(T e^{i\phi})}.                    \tag{8}
$$
This rate depends on the full available segment. A local Taylor expansion alone would only give a rate controlled by a disk around zero.

Write $S=T e^{i\phi}$, $B=|T|$. There is a small constant $c_0>0$ independent of the angle of $S$ in $|\arg S|<\pi/2$ such that on each closed subsector
$$
 |y_1^\phi(T)-y_2^\phi(T)|
          \le C B^{m}\left(e^{-c_0 B}+ e^{-L\Re S}\right)                 \tag{9}
$$
for a fixed $m$. Here is a proof with the contour made explicit. In the variable $w=e^{-i\phi}v$ both integrands apart from the power and exponential are holomorphic on a fixed tube about $[0,L]$ for $y$ near zero. Take $r>0$ smaller than a quarter of the tube radius and $L/4$. Replace $[0,L]$ by the segment from $0$ to $r e^{-i\arg S}$ followed by the straight segment from there to $L$. On the second segment $\Re(Sw)$ is at least $\min(r B,L\Re S)$ by linear interpolation. Its distance from zero is uniformly positive, since the first endpoint is on the closed right semicircle of radius $r$ and the other is $L$. This gives the indicated exponential errors up to polynomial factors. The deformation uses the branch of the power through the right half-plane.

On the first segment $Tv$ is real positive. Taylor expand at zero through degree $N-1$ for $N=\lfloor\delta B\rfloor$. The integrated Taylor error is bounded by $C(C N/B)^N$ by the gamma moments. Extending the polynomial integrals down this ray from radius $r$ to infinity costs $O(e^{-r B/2})$ up to polynomial factors when $\delta$ is sufficiently small. Indeed Cauchy bounds the degree $l$ coefficient by $C^{l+1}$ and $\log^+(C t)/t$ is bounded for $t\ge r$. All constants are independent of $\arg S$. Thus after scaling and division by $\tau^{n_j}$ the approximation by $Q_{j,N}$ has error at most the right side of (9) for some $c_0>0$. Choose $\delta$ also small enough for (7). Apply the lower bound for $Q_{j,N}$ near its root at the exact scaled root, and then (7), decreasing $c_0$ if necessary. This proves (9).

Now choose $0<\epsilon<\pi/2$ sufficiently small that $L'\sin\epsilon<c_0$ and the desired subsector lies between $\arg S=\pm(\pi/2-\epsilon)$. On these boundary rays (9) bounds $e^{L' S}(y_1^\phi-y_2^\phi)$. Inside it has growth at most $C e^{C |S|}$ and is holomorphic outside a fixed circle. Since the opening is less than $\pi$, the same bound by a constant holds throughout. Explicitly multiply by $\exp(-\epsilon_1 S^p)$ with $1<p<\pi/(\pi-2\epsilon)$, apply the maximum principle on truncated sectors, and let $\epsilon_1\downarrow0$. This proves (8).

## 4. Passing on opposite sides of a single pole

Write $p_1=r_*e^{i\psi}$, $-\pi<\psi<\pi$. This is possible by the choice in Section 1. Choose $L>r_*$ just beyond the pole and $\delta>0$ so small that the closed wedge
$$
        0\le |v|\le L,\qquad |\arg v-\psi|\le\delta
$$
avoids $2,p_2$, has angles strictly between $-\pi$ and $\pi$, and $L\cos\delta>r_*$. The germs in (4) continue throughout it, with only the single interior simple pole $p_1(y)$ for the first amplitude when $y$ is small. The square root in (5) is taken consistently, with a small arc at the vertex giving a vanishing integral. Take $\phi_\pm=\psi\pm\delta$, and let $T=B e^{-i\psi}$ tend to infinity. Both regular segments from Section 3 apply with the same $\tau$.

Choose $L'<L$ so $L'\cos\delta>r_*$. Put $y=y_2^{\phi_+}(T)$. Then $F_2^{\phi_+}(T,y)=0$ and
$$
                F_2^{\phi_-}(T,y)=O(\sqrt B\,e^{-L B\cos\delta})
$$
by closing with the outer circular arc. The exact scaled functions have the same local simple-root lower bound as their limiting polynomial by uniform convergence with first derivatives. Thus $y$ differs from $y_2^{\phi_-}(T)$ by at most a polynomial times this exponential. Combining with (8), $y$ differs from **both** $y_1^{\phi_\pm}(T)$ by $O(B^m e^{-L' B\cos\delta})$. Using the corresponding upper derivative bounds now gives
$$
                 |F_1^{\phi_+}(T,y)-F_1^{\phi_-}(T,y)|
                           \le C B^{m'} e^{-L' B\cos\delta}.               \tag{10}
$$

But closing the last two integrals encloses the simple pole. Apart from an outer-arc error $O(\sqrt B\,e^{-L B\cos\delta})$, the difference is, up to orientation,
$$
       2\pi i\sqrt{T/\pi}\ e^{-T p_1(y)}
                     \operatorname{Res}_{v=p_1(y)}
                                  \frac{B_1(v,y)}{\sqrt v} .
$$
The residue tends to a nonzero number by (4), and $p_1(y)=p_1+O(B^{-1/2})$. The log modulus of this contribution is $-r_*B+O(\sqrt B+\log B)$, contradicting (10). This proves the theorem.

**What worked.** The common physical sequence determines matching implicit expansions to every order. Comparing finite Laplace segments near the two edges of a half-plane and applying the maximum principle gives an exponential rate beyond the first incident pole. The two ways around that pole cannot then agree.

**Where this stops.** The limit $x_0$ and the integer $n$ in (1) are fixed. A sequence can initially have both changing without any compactness. Passing from measure information to a fixed determination requires a further argument. This proof also relies on two nonparallel directions to separate the incident poles.

[Checks](check_angular_residues.py) test the choice of poles, the angular residue and a comparison of two finite Laplace segments around one pole.
