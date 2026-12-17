# A curvature test at an intermediate pole

We give a second necessary equality in the [sine test](sine-test-at-an-intermediate-pole.md). This reduces the list of possible frequencies to a **finite** set under a noncriticality assumption. For algebraic input data the list is empty under the same assumption.

**Theorem.** Use the hypotheses of the [rational image theorem](rational-images-of-several-disks.md). At the pole and neighbors of its necessary condition (5), for each required incoming neighbor $B$ and the common outgoing neighbor $C$ write
$$
 B(X)=b_B+b/X+d/X^2+e/X^3+O(X^{-4}),\qquad
 C(X)=b_C+c/X+O(X^{-2}).
$$
Thus $b=c_B$ and $c=c_C$ in that theorem. If a distinct competitor exists then along with the angle condition we must have
$$
       b>0\ \text{real},\qquad k\sqrt b\in\pi\mathbb N,\qquad
       \frac{be-d^2}{b^2}=\frac{2c}{k^2(b_C-b_B)^2}.                       \tag{1}
$$
The expression on the left is one sixth of the Schwarzian derivative of $w\mapsto B(1/w)$ at zero, by its Taylor expansion.

In particular if all neighbor derivatives $c_C$ are nonzero, the total set of possible frequencies for any pair of directions is finite. At each ordered choice of pole and distinct $B,C$ the last equation of (1) leaves at most one positive $k$. There are at most $2Nm(m-1)$ such frequencies for $N$ finite poles of $f$ and $m$ disks. If the rational coefficients, centers and radii are all algebraic numbers, **all distinct pairs work at every frequency** under these hypotheses. Indeed all coefficients and limits in (1) are algebraic by series inversion at a simple pole. The last equality would make $k^2$ algebraic, whereas the first two would make $\pi^2$ algebraic, contradicting the transcendence of $\pi$. More generally it suffices that the nonzero data in (1) be algebraic. When $c=0$ the test instead requires $be=d^2$.

## 1. The first three half powers

We keep the notation of the sine test except that the common anchor is now denoted by $b_*$ to distinguish it from the coefficient $b$. Put $p=k^2/4$, $S^2=X$ with the specified lifted logarithm, $U=e^{R/2}$ and $\gamma=\alpha a_*$ as there. By that proof the largest change of each signed field has a unique neighbor $B$, with
$$
          \gamma^2=-4p(b_C-b_B), \qquad \nu=1/2 .
$$
For nonparallel directions this applies to **each sign** by choosing the other illumination's sign to obtain a common growing disk. Reversing the first sign does not change its maximal neighbor since the coefficient is squared. In the opposite case we use the two outgoing fields.

Write the odd part of $Q_B$ from Section 1 there as
$$
             A_0 S(1+r/S^2+s/S^4+O(S^{-6})),\qquad A_0\ne0 .
$$
At the incoming neighbor itself the change vanishes by (9)–(11) of [the intermediate pole calculation](passing-through-one-intermediate-pole.md). With $w=1/X$ and $z=k\sqrt{b+dw+ew^2+O(w^3)}$, the first three contributions after division by $-2 A_0 S$ give
$$
          \frac{\sin z}{z}+r w\cos z+s w^2(\cos z+z\sin z)=O(w^3).         \tag{2}
$$
These three factors are exactly $\Phi_{1/2},\Phi_{-1/2},\Phi_{-3/2}$ at $-z^2/4$ by the series. The remaining terms are $O(w^3)$ by the convergent Laurent expansion on a unit turn and the bounded kernel there. Since $z(0)$ is a nonzero integral multiple of $\pi$, (2) yields
$$
                 r=-\frac{d}{2b},\qquad s=\frac{3d^2}{8b^2}-\frac e{2b}.
                                                                            \tag{3}
$$
In particular these ratios agree for the two signs.

Next evaluate the change at $C(X)$ on the full annulus as in (2)–(3) of the sine test, retaining the exponential $e^{\gamma S}$. Write $Z=2S\sqrt{-p(C(S^2)-b_B)}$ with
$$
                     Z=\gamma S-2pc/(\gamma S)+O(S^{-3}) .
$$
Relative to its leading constant times $e^{\gamma S}$ the retained part is
$$
 e^{Z-\gamma S}
  \left(\frac{\gamma S}{Z}+\frac{r\gamma}{S}
                   +\frac{s\gamma(1-Z)}{S^3}+O(S^{-3})\right).
$$
Indeed the three positive exponential factors come from $\sinh Z/Z$, $\cosh Z$ and $\cosh Z-Z\sinh Z$. All later terms have relative order at most $S^{-3}$ by the normal convergence proved there. The logarithm of the displayed factor is
$$
       \frac{\gamma r-2pc/\gamma}{S}
        +\frac{2pc/\gamma^2-\gamma^2(s+r^2/2)}{S^2}+O(U^{-3}).            \tag{4}
$$

## 2. Passing the expansion to the graph

Use the three short-segment operations of Section 2 of the sine test. The first solves $L_{C,A}g$ equal to the retained part, with $A=S^2$. At backward displacement $t$ in the complex $S$ variable the integral kernel, including the derivative with respect to $S-t$, is
$$
 \begin{aligned}
 &J_s(C(S^2)-C((S-t)^2), S^2-b_*)\frac{d}{d(S-t)} C((S-t)^2)\\
 &\hspace{12mm}=\frac{2pc}{S}
     +\frac{6pct+2p^2c^2t}{S^2}+O((1+|t|)^2 U^{-3}).                     \tag{5}
 \end{aligned}
$$
Here $J_s$ is the first partial of the kernel in the intermediate pole calculation. The derivative factor is $-2c/S^3-6ct/S^4+O((1+|t|)^2U^{-5})$. The expansion follows from $J_s(q,h)=-ph+p^2qh^2/2+O(|q|^2|h|^3)$ for bounded $qh$. The bounds are uniform on the full short segment since $|S-t|$ stays comparable to $U$.

After normalizing by the exponential, the input and solution have the same nonzero leading constant with error $O(U^{-1})$. More precisely, within the last half of the segment the normalized solution has the form constant times $1+a_1/(S-t)+O(U^{-2})$ with fixed $a_1$. This follows by substituting the leading solution once using (4)–(5), since the remaining normalized integral has operator norm $O(U^{-1})$ and the distance to the initial endpoint is a fixed multiple of $U$ or more. Consequently the ratio of earlier and final solutions in the last half is $e^{-\gamma t}(1+O((1+|t|)U^{-2}))$. The earlier half is exponentially suppressed. Integrating $1,t$ against $e^{-\gamma t}\,dt$ on the ray of the segment gives $1/\gamma,1/\gamma^2$. Thus
$$
             \log\frac{L_{C,A}g}{g}
             =\frac{2pc}{\gamma S}+\frac{6pc}{\gamma^2 S^2}+O(U^{-3}).
$$
The term quadratic in $c$ cancels on taking the logarithm.

The finite operators between $g$ and the final vertical trace have normalized integral norms $O(U^{-3})$. Write $Y(S^2)=y_0+y/S^2+O(S^{-4})$. The final vertical operation with opposite coordinate $T=a_*S+o(U)$ gives a log multiplier $2p a_* y/(\gamma S^2)+o(U^{-2})$, since its kernel starts with $2p a_* y/S^2$ by the same differentiation as (5). Dividing out the direct factor $e^{\beta Y}$ subtracts $\beta y/S^2$ in addition to a constant. Since $\alpha\beta=-p$, the sum of these two corrections is $3py/(\alpha S^2)$.

Combining with (4) and using the zero equation (4) of the sine test gives, on a growing disk at the selected zeros,
$$
 T-a_* S=D_\alpha+
    \frac{\gamma r-4pc/\gamma}{\alpha S}
   +\frac{1}{S^2}\left(\frac{E}{\alpha}+\frac{3py}{\alpha^2}\right)
   +o(U^{-2}),\qquad
 E=-4pc/\gamma^2-\gamma^2(s+r^2/2).                                       \tag{6}
$$
Here $D_\alpha$ belongs to a fixed translate of $(2\pi i/\alpha)\mathbb Z$ by the logarithm of the leading equation. For the approximating graph on the full lifted annulus the same expansion holds on its selected branch with $D_\alpha$ fixed at that scale. Indeed all normalized segment calculations were uniform over this annulus. The only possibly unbounded constant displacement is $o(U)$, already allowed in the final vertical multiplier.

## 3. Comparing the two signs

For opposite waves use the positive sign graph and the half-turn continuation of Sections 3–4 of the sine test. At a continued point the positive approximant and the negative growing equation both give (6), with exponentially small graph error. The two constant terms differ by a member of a fixed translate of one discrete lattice and tend to equality. Thus they are equal for large scales. Replacing $\alpha,\gamma$ by $-\alpha,-\gamma$ preserves $r,s$ by (3) and preserves the first correction. Of the second corrections only $E/\alpha$ changes sign. Subtraction yields $E=0$.

For nonparallel waves choose any signs and a common growing disk. The two constant terms differ by a member of a translate of a discrete rank-two lattice. Equation (6) at an available zero forces equality for large scales. Multiply the difference by $S$ and take the limit, obtaining equality of the first corrections. Then equality of the second corrections follows as well. Use a second disk with just the first sign reversed and the second retained. Such disks exist because the two real linear growth forms are independent. The limiting slope $a_*$, neighbor $C$, final vertex and coefficient $y$ are unchanged. Thus the first wave has the same second correction for both signs and again $E=0$. Interchange the waves to get the same conclusion for the other neighbor.

Finally $s+r^2/2=-(be-d^2)/(2b^2)$ by (3). Substituting this and $\gamma^2=-4p(b_C-b_B)$ in $E=0$ gives (1), proving the theorem.

**What worked.** At order $S^{-2}$ the change of the last finite coordinate contributes equally for both signs. It drops out, leaving an equation involving just two neighbors at a single pole. [Symbolic checks](check_pole_curvature.py) verify (2)–(5), the kernel moments and the final cancellation.

**Scope.** The finite list of frequencies here concerns any two prescribed directions together, under the rational image hypotheses and nonzero neighbor derivatives. Neither a solution of (1) nor a first derivative coincidence constructs a counterexample.
