# A necessary resonance for mixtures with a large hidden cavity

Fix a bounded sound-soft obstacle $D$ in $\mathbb R^n$, $n\ge2$, a wavenumber $k>0$ and two distinct unit directions $d_1,d_2$, including opposite directions. Write $P=e^{ikd_1\cdot x}$, $Q=e^{ikd_2\cdot x}$. Call $H$ a match if for some $(\alpha,\beta)\ne(0,0)$,
$$
               F_H(\alpha P+\beta Q)=F_D(\alpha P+\beta Q),
$$
with $F$ the full complex far field. The coefficients can change with $H$. The two obstacles have $C^2$ boundaries and connected exteriors. We use closed solids and write $E_H=\mathbb R^n\setminus H$.

Let $K$ be the closure of a bounded Lipschitz open set with connected exterior $E$. Choose a nonempty bounded Lipschitz open set $O\subset\operatorname{int} K$. It may have several components, and $O=\operatorname{int}K$ is allowed. The geometric conditions on a sequence are
$$
 \begin{aligned}
 &\sup_{x\in H_i}\operatorname{dist}(x,K)\to0,\qquad
        \sup_{x\in\partial K}\operatorname{dist}(x,H_i)\to0,\\
 &\text{each compact subset of } O\text{ is eventually in }E_{H_i},
       \qquad |(K\setminus O)\cap E_{H_i}|\to0.                       \tag{1}
 \end{aligned}
$$
Thus $O$ is the fluid that remains inside $K$. The actual obstacles need never enclose a cavity. They can have narrow passages connecting all this fluid to infinity.

**Theorem.** If matches satisfy (1), then $k^2$ is a Dirichlet eigenvalue on $O$. Equivalently, in the absence of that eigenvalue there is a positive tolerance below which no match satisfies all four approximations. For the compact-subset condition use $H\cap\{x\in O:\operatorname{dist}(x,\partial O)\ge\epsilon\}=\varnothing$ at tolerance $\epsilon$.

In particular if matches converge in Hausdorff distance to the whole boundary $\partial K$, then $k^2$ must be a Dirichlet eigenvalue in $\operatorname{int}K$. There is no upper bound on the size of $K$, its volume or the number of eigenvalues below $k^2$. No joint exterior has to be connected. This improves the [argument with small hidden volume](mixtures-with-inaccessible-fluid.md) for sequences with a specified cavity.

For example, about a circle of radius $R$ in the plane the necessary condition is $J_m(kR)=0$ for some integer $m\ge0$ by separation of variables. A thin solid following nearly the full circle with a shrinking gap and smooth ends can have connected exterior. For every fixed pair of prescribed waves and reference obstacle, all sufficiently close approximations to that circle are excluded, even after adjusting the relative amplitude and phase, if this Bessel condition fails.

## 1. The accessible part and the hidden parts

Assume for contradiction that $k^2$ is not a Dirichlet eigenvalue on $O$. No fixed admissible $H$ can occur infinitely often in (1). Otherwise $\partial K\subset H\subset K$ and $O\subset E_H$, so a path in $E_H$ from $O$ to infinity is impossible. We can pass to distinct obstacles, then to distinct ratios by the [finite list at every fixed ratio](one-equal-amplitude-measurement.md).

Use the notation and the following arguments of [the accessible-component proof](mixtures-with-inaccessible-fluid.md). Let $B$ be a large common ball, $E_B=E\cap B$, $W=\operatorname{int} K$, and $G_i$ the unbounded component of $E\cap E_{H_i}$. Normalize the incidents to $I_0+t_i Q$, after possibly interchanging the two directions, with $I_0=P+z_*Q$, $t_i\ne0$, $t_i\to0$, $t_i/|t_i|\to\tau$ and $|\arg(t_i/\tau)|<\pi/12$. Let $u_i$ be the total field for $H_i$ extended by zero. On the outer collar $u_i=f+t_i g$ for the reference total fields at $I_0,Q$. As in Sections 1–2 of that proof, we have the following facts using only the first line of (1).

* The collar fields continue to $a,b$ on $E$ and $u_i=a+t_i b$ in $G_i$. Each compact subset of $E$ is eventually contained in $G_i$. In particular $|E_B\setminus G_i|\to0$.
* The functions $h_i=u_i1_{G_i}$ and $l_i=u_i-h_i$ on $E_B$ are in $H^1(E_B)$ with disjoint gradients almost everywhere. In particular $l_i=0$ on the outer collar. Write $m_i=u_i|_W$.
* At $p\in\partial K\cap\overline{G_i\cap G_j}$ for $i\ne j$, $u_i(p)u_j(p)=0$. This is equation (5) of that proof, obtained before the norm argument. In particular, whenever $h_i$ have a weak $H^1(E_B)$ limit $a$, that limit has local zero trace on $\partial K$. Indeed subtract from the mean of the first $N$ restricted fields the magnitude of the largest divided by $N$, clipping the modulus at zero while retaining the phase. The subtracted bound tends to zero in $H^1$ by the maximum rule, and the clipped functions tend to zero on approach to $\partial K$ for each $N$ by simultaneous access. Cutoffs and weak closure give the trace assertion. The argument applies also to $(h_i-a_i)/t_i$ if these are bounded in $H^1$ and each continuous $a_i$ vanishes near $K$.

Use $q_V(x,y)=\int_V(\nabla x\cdot\nabla\bar y-k^2x\bar y)$ and
$$
             J(x,y)=q_{E_B}(x,y)-\int_{\partial B}\partial_r x\,\bar y
$$
on functions with outer data in the span of $f,g$. This is Hermitian since both reference fields vanish on the wall of $D$. The exact equation from Green's formula is
$$
              J(h_i,h_i)+q_{E_B}(l_i,l_i)+q_W(m_i,m_i)=0.              \tag{2}
$$
The last term can now have either sign. We will carry all three terms together.

## 2. Compactness of the three restrictions

Here is the estimate that uses the missing resonance. Consider triples $(x_i,y_i,z_i)$ in $H^1(E_B)\times H^1(E_B)\times H^1(W)$ such that

* $x_i+y_i$ on $E_B$ and $z_i$ on $W$ are the restrictions of a single $H^1(B)$ function,
* $x_i$ has bounded collar coefficients in the fixed span and is pointwise bounded on $E_B$, and $y_i=0$ eventually on every compact subset of $E_B$,
* $z_i$ vanishes in the material $H_i$ in $W$ and solves Helmholtz on each compactly contained open subset of $O$ for all sufficiently late indices,
* $J(x_i,x_i)+q_{E_B}(y_i,y_i)+q_W(z_i,z_i)$ is bounded above.

Then the triples are bounded in the product norm. If not, divide by the diverging product norm and take a subsequence converging weakly in each $H^1$, strongly in each $L^2$ and almost everywhere on the fixed Lipschitz domains. The first two limits are zero by pointwise boundedness and eventual vanishing. The combined normalized functions are bounded in $H^1(B)$, since $\partial K$ has measure zero and the gradient of the sum on $E_B$ is controlled by both gradients. Their limit equals zero on $E_B$ and has the third limit on $W$. It vanishes almost everywhere outside $O$ by the last volume condition in (1) and strong $L^2$ convergence. Extended by zero outside $B$, this limit belongs to $H^1_0(O)$ in restriction to $O$, by the zero-extension characterization on Lipschitz domains. It solves Helmholtz there by testing on compact subsets. The missing eigenvalue forces it to be zero. All three normalized $L^2$ norms therefore tend to zero. The upper energy bound divided by the squared product norm, and vanishing normalized collar data, now force all three gradient norms to tend to zero. This contradicts normalization.

## 3. Recovering the second field

Apply Section 2 to $(h_i,l_i,m_i)$ using (2). Hence $h_i$ has weak limit $a$ after subselection, with the zero trace stated above. In particular $J(a,a)=0$ by the equation with a compact cutoff and integration by parts on the outer collar.

The sign from [Section 3 of the accessible-component proof](mixtures-with-inaccessible-fluid.md) gives
$$
                           \Re J(a,h_i)\ge0.                           \tag{3}
$$
To recall why it is unaffected by the cavity, take a ball inside $\{u_i\ne0\}$ and a constant $c$ with $\Re(\bar c\,\tau u_i/t_i)>0$ on the closed ball. At $\partial G_j\cap G_i$ inside it one has $a=-t_j u_i/(t_i-t_j)$, so $\Re(\bar c a)<0$ there for late $j$. Each positive component in $G_i$ of this real part is therefore eventually in all $G_j$. It cannot meet $\partial K$ in its relative closure inside the ball, by the simultaneous access property and the linear relation among three fields on the component. The positive-part test of that proof yields (3) using only $G_i$ and the zero trace of $a$. It makes no estimate inside $K$.

Now apply Section 2 to
$$
       (x_i,y_i,z_i)=\left(\frac{h_i-a}{t_i},
                          \frac{l_i}{t_i},\frac{m_i}{t_i}\right).
$$
Indeed the combined function is $(u_i-a1_E)/t_i\in H^1(B)$ since $a$ has zero trace at $\partial K$. On compact subsets of $E_B$ the first entry is eventually $b$, the second zero. By (2)–(3),
$$
    J(x_i,x_i)+q_{E_B}(y_i,y_i)+q_W(z_i,z_i)
                           =-2\Re J(a,h_i)/|t_i|^2\le0 .               \tag{4}
$$
There is no assumption on the sizes of the terms separately. In particular the first entries are bounded in $H^1(E_B)$ and tend weakly to $b$ on a subsequence. Replacing $a$ by continuous functions vanishing near $K$ with errors at most $|t_i|/i$ in $H^1(E_B)$ leaves this limit unchanged. The trace argument of Section 1 gives zero trace for $b$ on $\partial K$.

Put $r_i=a+t_i b$ on $E_B$. The difference $r_i-h_i$ is in $H^1_0(E_B)$ since it vanishes on the outer collar and is dominated by $|r_i|$ near $\partial K$, where $r_i$ has zero trace. It is either zero or $r_i$ almost everywhere. Testing the equation of $r_i$ gives
$$
                    q_{E_B}(r_i-h_i,r_i-h_i)=0
$$
by locality of gradients. Its nonzero set has volume tending to zero since it is contained in $E_B\setminus G_i$. Compactness on the fixed $E_B$ forces $r_i=h_i$ for late $i$, as in (2) of the accessible-component proof. Thus $J(h_i,h_i)=0$. Also $l_i=0$ almost everywhere since $h_i=r_i$ is nonzero almost everywhere by analyticity on $E$ and the incident term at infinity, and $l_i$ has disjoint nonzero set.

## 4. The cavity cannot carry the remaining field

By (2), $q_W(m_i,m_i)=0$. Moreover $u_i-r_i1_E$ belongs to $H^1(B)$ and equals zero on $E_B$ and $m_i$ on $W$. For late indices $m_i$ is nonzero. Indeed a fixed open ball compactly inside $O$ belongs eventually to $E_{H_i}$ and the total field cannot vanish on that ball by connectedness and its incident term.

Normalize $u_i-r_i1_E$ to have $L^2(B)$ norm one. Its squared gradient norm is $k^2$ by the preceding energy equality. A subsequence tends strongly in $L^2(B)$ to a function of norm one. Exactly as in Section 2 it vanishes off $O$, belongs in restriction to $H^1_0(O)$ and solves Helmholtz in $O$. This contradicts the absence of a Dirichlet eigenfunction and proves the theorem.

**What worked.** The quotient in Section 3 has to be normalized as a triple. Keeping the inaccessible fluid terms in the equality allows compactness to replace a small-volume sign even when there are many lower cavity modes.

**Where this stops.** A hidden resonance is necessary for this type of accumulation. It is not shown to be sufficient. The result leaves a fixed isolated pair with equality for both plane waves undecided.

[Checks](check_hidden_cavity.py) test (4) with either sign of the cavity energy and the spectral distinction on a rectangular cavity.
