# Passing through one intermediate pole

Consider the characteristic integrals of a Helmholtz solution with $p=k^2/4>0$. In a sequence of reflections a physical coordinate can become infinite at an intermediate step, then finite again. When this happens the trace need not be single valued even if the initial trace is regular. We give a sufficient condition for the final trace to satisfy a useful estimate after one turn.

## 1. Statement

Let $v=\log X$ on the logarithmic cover of $|X|>a_0$, with basepoint $X_*$ of modulus $a>a_0$. Take a finite walk in a tree with a coordinate assigned to each vertex. One vertex has coordinate $A(X)=X$. The other coordinates are nonconstant and holomorphic in $1/X$ on the disk $|1/X|<1/a_0$. The initial and final vertices are different from $A$, though they may be equal to each other. Write $C$ for the first neighbor on the simple path from $A$ to the final vertex. We identify vertices by their labels even if some of their functions agree.

Take a fixed anchor $b_*$ and set
$$
 J(s,t)=\sum_{m\ge0}\frac{(-pst)^m}{(m!)^2},\qquad
 L_{P,Q}f(X)=f(X)+\int_{X_*}^X
           J_s(P(X)-P(t),Q(X)-b_*) f(t)\,dP(t).                          \tag{1}
$$
The input trace is holomorphic in $1/X$ on the indicated disk. At each step $P\to Q$ obtain the next trace from
$$
          L_{P,Q} f_P+L_{Q,P} f_Q=H(P(X),Q(X)),                           \tag{2}
$$
where $H$ is entire in two variables, with $H_{12}=-pH$. Assume $\log^+|H(P(X),Q(X))|\le C(1+\sqrt{|X|})$ for $|X|\ge a$. The traces and $H$ may depend on the occurrence of the step. These are the equations in [the fixed-history estimate](one-direct-and-one-reflected-end-for-opposite-waves.md), with all turns about the puncture included **after** the basepoint. Let $h$ be the final trace.

Write $B(X)=b_B+c_B/X+O(X^{-2})$ for each neighbor of $A$, including $C$. Suppose $b_B$ are pairwise distinct. For neighbors $B\ne C$ impose
$$
 \Phi_\nu(-p c_B)\ne0\quad(\nu\in\mathbb Z+1/2),\qquad
 \Phi_\nu(t)=\sum_{m\ge0}\frac{t^m}{m!(\nu+1)\cdots(\nu+m)} .             \tag{3}
$$
The empty product is one. Only neighbors occurring in the calculation are needed.

**Lemma.** Suppose $v_l$ satisfy $R_l=\Re v_l\to\infty$, $\Im v_l=o(R_l)$. For a nonempty open disk of bounded offsets $w$, assume
$$
 \log^+|h(\exp(v_l+w-d+2\pi i n))|=o(e^{R_l/2})
                    \quad(n=0,2,\ d\ge0),                                \tag{4}
$$
locally uniformly in $w$ and uniformly on every bounded interval of $d$. Then there exists a holomorphic trace $g$ and a sign $\epsilon$ such that
$$
 \begin{aligned}
 g(X)&=\epsilon h(X)+h_0(1/X)+
       \int_{X_*}^X K(1/X,1/t)h(t)\,d(1/t),                              \tag{5}\\
 |g(X^{[1]})-g(X)|&\le C_1\int_0^{2\pi}|g(X e^{i\theta})|\,d\theta
                                   \qquad (|X|\ge a),                     \tag{6}
 \end{aligned}
$$
where $X^{[n]}$ records $n$ full positive turns. Here $K,h_0$ are holomorphic on the full reciprocal bidisk and disk. If (4) holds with $n=0,1$ instead, (3) is unnecessary.

## 2. Reducing the walk

The operators in (1) are invertible by ordered integration along paths. On compact pieces the term of order $m$ in the inverse is bounded by a constant to power $m$ times path length to power $m$, divided by $m!$. For two finite coordinates both the operator and its inverse are the identity plus an integral with holomorphic kernel on the reciprocal bidisk. Indeed the iterated kernels integrate between their two arguments in the disk, with the same factorial estimate on smaller disks. These properties persist under composition.

With the source $H$ set to zero, the transfer is $-L_{Q,P}^{-1}L_{P,Q}$. Traversing an edge and immediately returning cancels exactly. Expand the final trace as the sum of the contribution from the input and one from each source separately. After inserting a source at a step, reduce the following homogeneous walk by cancellation. If the reduced walk starts by reversing the source edge, the two transfers give the source in the reverse direction with opposite sign, since
$$
           -L_{P,Q}^{-1}L_{Q,P}L_{Q,P}^{-1}H=-L_{P,Q}^{-1}H .
$$
Interchange the arguments of $H$ as needed. Thus each contribution travels along a simple path, including its starting edge if there is one. In particular it passes through $A$ at most once.

Contributions avoiding $A$ are holomorphic at infinity. The others leave $A$ by $A\to C$ and then have the same finite homogeneous suffix. Denote their sum at $C$ by $g$, taking zero for an empty sum. Inverting the suffix gives (5), absorbing the regular terms into $h_0$. Grouping contributions by their incoming neighbors gives
$$
 \begin{aligned}
 L_{C,A}g &= H_0(X,C(X))-\sum_{B\ne C} L_{A,C} f_{A,B},\\
 L_{A,B} f_{A,B} &= H_B(X,B(X))-L_{B,A}f_B,                              \tag{7}
 \end{aligned}
$$
where all $f_B$ are holomorphic at infinity and $H_0,H_B$ are entire solutions as in (2). The first source includes paths starting with the outgoing edge. The second includes sources on the incoming edge. Missing terms are zero.

For later use, all these traces, including $h,g$, obey
$$
          \log^+|f(X)|\le C_2(1+|\arg X|+\sqrt{|X|})                     \tag{8}
$$
by the growth assumption on the sources. It holds for sources from compact histories, by the series for $J$ and its derivatives with at most one large coordinate. To see (8), turn first at radius $a$. Bounded kernels on the turns give a cost $e^{O(1+|\arg X|)}$ by ordered integration. On a radial remainder use the weighted estimates for (3)–(4) of the fixed-history estimate. For a bounded differentiated coordinate and $a\le s\le r$ the kernel is bounded by $C r s^{-2}\exp(C\sqrt{(r-s)/s})$. For the differentiated coordinate $X$, right composition with the constant convolution of parameter $-(b_B-b_*)$ replaces $B(X)-b_*$ by $B(X)-b_B=O(1/r)$. The resulting integral kernel is $O(1/r)$. With weight $e^{-K\sqrt r}$ these two integral parts have norm less than $1/2$ beyond a sufficiently large fixed cutoff. Constant convolutions preserve the form of (8) with increased constants. The cutoff portions become additional sources of the same growth. This proves (8) by the finite number of steps.

## 3. The trace at the incoming limit

For a fixed $B\ne C$ put
$$
 G_B(X,y)=f_{A,B}(X)+\int_{X_*}^X
                 J_s(X-t,y-b_*) f_{A,B}(t)\,dt .
$$
It is entire in $y$ and $(G_B)_{Xy}=-pG_B$. Use $\mathcal B(w)=B(1/w)$, $F(w)=f_B(1/w)$, $w_*=1/X_*$. Set
$$
 \begin{aligned}
 U(X,w)={}&G_B(X,\mathcal B(w))-H_B(X,\mathcal B(w))+F(w)\\
         &+\int_{w_*}^w J_s(\mathcal B(w)-\mathcal B(t),X-b_*) F(t)\,d\mathcal B(t).
 \end{aligned}
$$
The second line together with $F$ is entire in $X$ and regular at $w=0$. By differentiation and (7),
$$
          U_{Xw}=-p\mathcal B'(w)U,\qquad U(X,1/X)=0.                     \tag{9}
$$
Put $Q_B(X)=U(X,0)$. We claim
$$
                         |Q_B(X)|\le C e^{C|\arg X|}|X|^C
                              \qquad (|X|\ge a).                           \tag{10}
$$
Use the characteristic formula from $(X_*,0)$ at $(X,1/X)$. The horizontal part is
$$
 Q_B(X)+\int_{X_*}^X J_s(X-t,B(X)-b_B) Q_B(t)\,dt .
$$
The remaining part is bounded. Indeed the integration from $0$ to $1/X$ has length $O(1/|X|)$, the vertical derivative of the kernel is $O(|X|)$ and the value of the kernel at the anchor is bounded. The initial data $U(X_*,w)$ are regular on this disk. The sum is zero. Turn first at radius $a$, obtaining the angular factor in (10) by ordered integration. Then on the ray the horizontal kernel is $O(1/|X|)$ even on the cutoff part of the path since $|X-t|\le 2|X|$. On the ray replace this bound by $C/|t|$. Gronwall gives (10).

Put $I(z)=\sum_{m\ge0}z^m/(m!)^2$. At fixed $w$, the change in the horizontal part under $n$ turns is
$$
       \int_X^{X^{[n]}} I(-p(\mathcal B(w)-b_B)(X-t))\,dQ_B(t),
$$
by integration by parts. The vertical and anchor terms are single valued in $X$. Thus for **all** $y$
$$
 G_B(X^{[n]},y)-G_B(X,y)=
       \int_X^{X^{[n]}} I(-p(y-b_B)(X-t))\,dQ_B(t).                       \tag{11}
$$
Indeed the formula holds first at $y=\mathcal B(w)$ by (9) and the other terms defining $U$, then everywhere by holomorphy and nonconstancy. No inverse at a critical point of $\mathcal B$ is required. In particular the right side vanishes at $y=B(X)$ by (9).

Apply (11) at $y=C(X)$. Subtracting the determinations in (7) gives
$$
 \begin{aligned}
 &g(X^{[n]})-g(X)+\int_X^{X^{[n]}} J_s(C(X)-C(t),X-b_*)g(t)\,dC(t)\\
 &\hspace{35mm}=-\sum_{B\ne C}\int_X^{X^{[n]}} I(-p(C(X)-b_B)(X-t))\,dQ_B(t).
                                                                            \tag{12}
 \end{aligned}
$$

## 4. Testing a change

Take $n=2$ in (4), or $n=1$ in its variant. We show (4) also holds for $g$. Work on a compact offset disk and a bounded interval $0\le d\le D$. In (5) reach the angle of each endpoint at radius $a$, then use a radial segment. Stop first at the radius for $d=L>D$. Up to this point (8) bounds the positive logarithm by
$$
                  C(1+|\Im v_l|)+C' e^{-L/2}e^{R_l/2}.
$$
On the rest use (4) for the bounded interval $[0,L]$. The reciprocal path lengths are $O(1+|\Im v_l|)$ and the kernel is bounded. After division of the log estimate by $e^{R_l/2}$ the upper limit is at most $C'e^{-L/2}$ with $C'$ independent of $L$. Let $L$ tend to infinity.

Now start (12) at $X=\exp(v_l+w)$. Deform its left integral radially inwards to modulus $e^{-L}|X|$, around $n$ times, then back. The differential $dC$ has total variation $O_L(1/|X|)$ and the kernel derivative is $O_L(|X|)$ on this path. Use (4) for $g$ on the two radial parts and (8) on the inner circle. The same upper limit argument shows that the positive logarithm of the right side of (12) is $o(e^{R_l/2})$ locally uniformly.

By (10) and the distinct nonzero limits $-p(b_C-b_B)$, the [turn lemma](detecting-a-turn-around-an-intermediate-pole.md) now gives invariance of each $Q_B$ after $n$ turns, and the absence of negative integral powers in its Laurent expansion in $X^{1/n}$. For $n=1$ this makes $Q_B$ a polynomial by (10). For $n=2$ we must still exclude odd half-integral powers.

Suppose the highest such power for one $B$ is $a_\nu X^\nu$, $a_\nu\ne0$. Apply (11) with $n=1$ at $y=B(X)$, where it is zero. Scale $t=Xs$ on the unit turn. Then $-pX(B(X)-b_B)=-pc_B+O(1/X)$. Polynomial terms contribute zero. Uniform convergence with the differentiated Laurent series gives for the leading contribution
$$
 0=a_\nu X^\nu\left(\int_1^{1^{[1]}} I(-p c_B(1-s))\,d(s^\nu)
                        +O(1/|X|)\right)
   =a_\nu X^\nu\left(-2\Phi_\nu(-p c_B)+O(1/|X|)\right).
$$
In fact expanding $(1-s)^m$ on the unit turn gives $-2$ times
$$
       \sum_{j=0}^m(-1)^j\binom mj\frac{\nu}{\nu+j}
                    =\frac{m!}{(\nu+1)\cdots(\nu+m)} .
$$
The equality follows by integrating $\nu s^{\nu-1}(1-s)^m$ on $[0,1]$ for $\nu>0$, then by rational identity. This contradicts (3). Thus all $Q_B$ are polynomials. The right side of (12) vanishes identically for one turn. On that turn $|dC|\le C'|X|^{-1}d\theta$ and $|J_s|\le C'|X|$, giving (6).

**What worked.** The trace at the incoming limit in (9) has polynomial growth on any fixed angular range even when the trace at the anchor grows exponentially in the square root. The change at a different neighbor can therefore be tested by (11). [Checks](check_passage_through_pole.py) cover the walk reduction, the coefficient identity for positive and negative powers and the small coefficient bound.

**Scope.** Since each $|\nu+j|\ge1/2$, (3) holds whenever $p|c_B|<(\log 2)/2$. For fixed $c_B$ it excludes at most a locally finite set of positive $k$. Indeed $\Phi_\nu(t)\to1$ uniformly on compact sets as $|\nu|\to\infty$ by the same bound and termwise convergence. Each remaining function is entire and one at zero. The distinction between one and two turns is real. At $\nu=1/2$, $\Phi_{1/2}(-s^2)=\sin(2s)/(2s)$, which vanishes at $s=\pi/2$.
