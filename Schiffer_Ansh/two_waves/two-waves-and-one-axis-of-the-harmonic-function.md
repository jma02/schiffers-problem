# Two prescribed waves using only one approximate axis of rotation

Work with bounded closed sound-soft solids with $C^2$ boundary and connected exterior. Scale lengths by the wavenumber, so $(\Delta+1)U=0$ in the fluid. Let $n=p+1\ge3$. Choose an axis and origin, writing
$$
       x=(y,r\omega)\in\mathbb R\times\mathbb R^p,\qquad
       r>0,\quad \omega\in S^{p-1}.
$$
Fix $0<R_0<R$, $0<c\le1$, $0<\sigma\le1$. For $D\subset B_{R_0}$ let $h_D$ be harmonic in $B_R\setminus D$, zero on $D$ and one on $\partial B_R$. Use the test
$$
       \|h_D-H(y,r)\|_{L^2(B_R)}<\varepsilon
                  \quad\text{for some measurable } c\le H\le1 .    \tag{1}
$$
For example one can take the spherical average in $\omega$ clipped below at $c$, the best such approximation. The function of the two remaining variables is unrestricted. In particular its level sets need not be spheres.

Write the prescribed directions as
$$
      d_i=(a_i,b_i e_i),\qquad b_i=\sqrt{1-a_i^2}\ge\sigma,\qquad
      e_i\in S^{p-1},\qquad \alpha=\arccos(e_1\cdot e_2).
$$

**Theorem.** Under (1), the full complex far fields for $d_1,d_2$ identify $D$ against every admissible competitor in the following cases.

1. In $n\ge3$ there are $\varepsilon,\alpha_0>0$ depending only on $n,R_0,R,c,\sigma$ that work for $a_1=a_2$ and every $0<\alpha<\alpha_0$.
2. In $n\ge4$, given $\gamma>0$ there is an $\varepsilon>0$ also depending on $\gamma$ that works whenever $\sin\alpha\ge\gamma$. The axial components need not agree.

In particular in the first case both directions can be chosen before taking any measurements, with no positive lower bound on their separation. This extends the [nearby direction argument](two-close-directions-without-reading-the-first-pattern.md) to a different class of limits. We require a positive lower bound in (1) throughout the ball, while the earlier radial argument allows a small region where the limiting function is zero. Neither the true solid nor its competitor needs a symmetry.

## 1. Limits with two independent spatial variables

In a contradiction sequence take $\varepsilon\to0$ and in case 1 also $\alpha\to0$. Write the solids as $D_j$, their distinct competitors as $E_j$. The functions $h_j=h_{D_j}$ have bounded $H^1$ norm by energy comparison with a fixed cutoff. After extraction $h_j\to h$ weakly in $H^1$ and strongly in $L^2$, where $h=h(y,r)\ge c$ almost everywhere. We have $|D_j|\to0$. Also $\Delta h\ge0$ in distributions by the sign of the derivative on the solid in the zero extensions, and $h$ is harmonic outside $\overline B_{R_0}$ in $B_R$.

For total fields $U_j$ extended by zero in $D_j$, consider first any subsequential local weak $H^1$ and strong $L^2$ limit $U$. On interior compact sets there are corresponding uniform $L^\infty$ bounds. Indeed
$$
                   (\Delta+2)|U_j|^2=2|\nabla U_j|^2\ge0
$$
including across the boundary since the field vanishes there. Apply the subharmonic mean inequality to $e^{\sqrt2 t}|U_j(x)|^2$ in one extra coordinate. Subtracting the equation for $h_j$ tested with $U_j\varphi$ from the field equation tested with $h_j\varphi$ gives in the limit
$$
      \int\big((h\nabla U-U\nabla h)\cdot\nabla\varphi
                                            -hU\varphi\big)=0 .
$$
Thus $v=U/h$ is locally bounded and locally $H^1$ in $B_R$, with
$$
                 \operatorname{div}(h^2\nabla v)+h^2v=0.           \tag{2}
$$
Beyond $B_{R_0}$ the physical field $U$ is free. We can set $h=1$ outside $B_R$ to define $v$ there. We will use (2) and the free equation on overlapping open sets, without imposing (2) across $\partial B_R$.

For a spherical coefficient $v_l(y,r)$ of degree $l$ in $\omega$, define $A=r^{p-1}h^2$, $\Lambda_l=l(l+p-2)$. Equation (2) gives in the two variables $Y=(y,r)$
$$
            \operatorname{div}_Y(A\nabla_Y v_l)
                       +A(1-\Lambda_l/r^2)v_l=0.                   \tag{3}
$$
On compact subsets away from $r=0$ this is uniformly elliptic with bounded measurable coefficients. Each real or imaginary part has strong unique continuation by [Alessandrini, Theorem 1.1](https://arxiv.org/pdf/1004.4527#page=1). In particular a coefficient nonzero in the free exterior cannot vanish on a set of positive planar measure. To justify this last use, at a density point of its zero set the scaled two-dimensional $H^1$ to $L^4$ inequality and Caccioppoli give
$$
       \int_{B_t}|v_l|^2\le C
          \left(\frac{|B_t\cap\{v_l\ne0\}|}{|B_t|}\right)^{1/2}
                        \int_{B_{2t}}|v_l|^2 .
$$
Here the disks are in the $Y$ plane. The prefactor tends to zero, giving vanishing to every order by iteration. Local boundedness estimates or the same theorem in its integral form give the conclusion. Propagation between (3) and the free exterior uses the annulus $R_0<|x|<R$, where $h$ is positive and depends only on $Y$.

For any compactly supported bounded $H^1$ test $f$ the equation for $U$ takes the form
$$
     \int_{\mathbb R^n}(\nabla U\cdot\nabla f-Uf)
                  -\int_{B_R}\nabla h\cdot\nabla(\eta Uf/h)=0,     \tag{4}
$$
where $0\le\eta\le1$ is a smooth cutoff supported in $B_R$, equal to one on a neighborhood of $\overline B_{R_0}$. This follows by testing the subtraction identity with $\eta f/h$ and using the free equation for the rest. The last term including its minus sign is nonnegative if $Uf\ge0$, by $\Delta h\ge0$ and nonnegative smooth approximation in $H^1_0$. The outgoing solution with zero incident field is unique. Taking $f$ equal to $\bar U$ times a real radial cutoff equal to one on $B_R$ gives zero imaginary flux on exterior spheres, since the last integral is real. Rellich's lemma gives zero in the free exterior, and (3) then gives zero for every coefficient in $B_R$. The same proof applies to differences.

We detail the uniform estimate used to justify compactness and angular expansions. For whole-space incident solutions $I$ the corresponding total fields satisfy, for large $j$,
$$
           \|U_j(I)\|_{H^1(B_{R+2})}
                       \le C\|I\|_{H^1(B_{R+3})}.                 \tag{5}
$$
If not, normalize the left side to one, with incident fields tending to zero on $B_{R+3}$. Interior estimates in a free annulus about $\partial B_{R+1}$ and the exterior Green representation give convergence along a subsequence of the scattered parts on all compact sets outside this sphere, including smooth convergence in a collar of the sphere. This supplies a limiting outgoing continuation beyond $B_{R+3}$ even if the incidents are uncontrolled there. The local compactness inside and (4) with uniqueness imply zero limit. Strong $L^2$ convergence up to $B_{R+5/2}$ and the cutoff estimate
$\int|\nabla(\chi U_j)|^2=\int(\chi^2+|\nabla\chi|^2)|U_j|^2$
for real compactly supported $\chi$ contradict normalization. This proves (5). Thus whenever incident fields converge smoothly on compact sets, the total fields converge weakly in local $H^1$ and strongly in local $L^2$, with outgoing remainder in the limit. For plane waves there is a uniform scattered bound $C|x|^{-(n-1)/2}$ at large distances by the same representation.

## 2. Variation around the axis

The limiting solution map $I\mapsto U(I)$ commutes with orthogonal changes of the transverse coordinates by (4) and uniqueness. For the plane wave with direction $(a,b e)$, $b>0$, the quotient $v=U/h$ therefore has the form
$$
         v(y,r\omega)=F(Y,z)=\sum_{l\ge0} f_l(Y)P_l(z),
                       \qquad z=\omega\cdot e,                    \tag{6}
$$
where $P_l$ is the zonal polynomial for $S^{p-1}$ with $P_l(1)=1$. On the circle use $P_l(\cos\phi)=\cos(l\phi)$. Here and below we use the free field $U$ itself on the outer chart $|x|>R_0$. In the overlap these choices differ by an angularly constant positive factor.

The series in (6) converges locally uniformly in $Y$ away from $r=0$ and on compact sets of complex $z$, including angular derivatives of all orders. Here are details.

* The degree $l$ projection of the incident wave is an entire Helmholtz solution bounded on each fixed ball in $H^1$ by $C^{l+1}/l!$. Indeed the transverse Taylor expansion starts contributing in order $l$, projection is contractive in $H^1$ on a ball by orthogonality of both harmonics and spherical gradients, and the derivative costs at most a factor polynomial in the Taylor order. Projection of the limiting field gives the solution for that projected incident by (4) and uniqueness. This can also be seen by integrating rotated solutions against the character of the degree projection.
* By (5), the exterior representation and the local mean estimate, the projected total fields have the same factorial bound in local $H^1$ and $L^\infty$, with constants depending on compact sets. Division by $h\ge c$ preserves the bounds locally using $\nabla h\in L^2$. Thus so do the coefficients $f_l$ in local $H^1$ and $L^\infty$ in the two variables, absorbing polynomial normalization factors by the addition formula. They are continuous by interior Hölder regularity for (3) with bounded right side. The $P_l$ have at most exponential growth in $l$ on bounded complex sets by their trigonometric polynomial representation with real supremum one. This proves the convergence assertion.
* Each projected incident is nonzero since the degree $l$ part of $(\omega\cdot e)^l$ is nonzero and $b>0$. It cannot be cancelled on the outer region by an outgoing field, since an entire outgoing solution is zero. By (3) each $f_l$ is nonzero almost everywhere. Thus for almost every $Y$ all degrees are present and the physical field is nonzero for almost every $\omega$. This holds on both charts.

In case 2 the two limiting fields therefore have, for almost every $Y$, simultaneous zeros only on finitely many intersections
$$
                    \omega\cdot e_1=t_1,\qquad
                    \omega\cdot e_2=t_2.                           \tag{7}
$$
The directions here are subsequential limits, still with $\sin\alpha\ge\gamma$. For $p\ge3$ the complement of these sets in $S^{p-1}$ is connected since each intersection has codimension at least two, as in [the spherical argument](two-waves-under-small-angular-variation.md#3-use-of-both-waves-and-conclusion).

In case 1 rotate coordinates to take $e_1=e$ and $e_2=e\cos\alpha+e'\sin\alpha$ for fixed orthonormal $e,e'$. Take the first field and the difference divided by $\alpha$. The second incident converges smoothly on compact sets to $ib r(\omega\cdot e')e^{ix\cdot d_1}$ using the limiting first direction. By (5) and rotational covariance the limiting quotients are
$$
                   F(Y,z),\qquad (\omega\cdot e')F_z(Y,z).         \tag{8}
$$
In particular the axial components may vary with $j$ as long as the two agree at each $j$. We next prove that (8) has the same connectedness property for almost every $Y$.

## 3. A repeated angular zero cannot persist on a set of positive area

Write $F_j=\partial_z^jF$. On each chart use the corresponding coefficient $A$ in (3), taking $A=r^{p-1}$ on the free chart. We have $\nabla\log A\in L^2_{\rm loc}$. Testing (3) after division of a test function by $A$ and summing (6) gives
$$
   \Delta_Y F+\nabla\log A\cdot\nabla_Y F+F+
          r^{-2}\big((1-z^2)F_2-(p-1)zF_1\big)=0.                \tag{9}
$$
For every derivative in $z$, the $Y$ gradient is locally $L^2$ and the $Y$ Laplacian is locally $L^1$, also when taking the supremum over compact $z$ sets inside the norms. This follows by summing the bounds for individual degrees, using (3) for their Laplacians. In particular one may use representatives of all the derivatives in (9) for which the equation holds simultaneously at every $z$ for almost every $Y$.

We use the following locality fact. If $g$ has distributional Laplacian locally in $L^1$, then $\Delta g=0$ almost everywhere on $\{g=0\}$ by [Ambrosio, Ponce and Rodiac, Theorem 1.1](https://cvgmt.sns.it/media/doc/paper/4066/Ambrosio_Ponce_Rodiac__Critical_weak-Lp_differentiability_of_singular_integrals-final.pdf#page=2). Apply it to each real component. The ordinary Sobolev gradient also vanishes almost everywhere on the zero set.

Suppose a real zero in $-1<z<1$ has multiplicity exactly $m\ge2$. Near that pair $(Y,z)$ choose a phase such that the real part $G$ of the phase times $F_{m-1}$ has $\partial_zG$ bounded away from zero. In a smaller product neighborhood the equation $G(Y,z)=0$ has a continuous real root $z=\zeta(Y)$, unique there, by strict monotonicity. Every nearby zero of multiplicity $m$ lies on this graph. A countable cover suffices, using second countability and then taking the union over $m$.

We record the chain rule needed on such a patch. Locally $\zeta\in H^1$, $\Delta\zeta\in L^1$ and for $B=F_j$ the composition $B(Y,\zeta(Y))$ has these same properties with
$$
 \Delta[B(Y,\zeta)]=(\Delta_Y B)(Y,\zeta)
  +2\nabla_Y B_z(Y,\zeta)\cdot\nabla\zeta
  +B_{zz}(Y,\zeta)|\nabla\zeta|^2+B_z(Y,\zeta)\Delta\zeta .        \tag{10}
$$
To justify this, mollify the functions in $Y$ on smaller compact patches. The angular series and summable bounds above give uniform convergence for the functions and their $z$ derivatives, convergence in $L^2$ for the gradients and in $L^1$ for the Laplacians, with supremum over the closed $z$ interval. The real roots for the mollified $G$ converge uniformly by strict monotonicity. These convergences of gradients and Laplacians hold also when evaluating along the moving roots, by the bounds with one extra $z$ derivative. The implicit first derivative formula gives strong $L^2$ convergence of the root gradients. Solving the smooth identity (10) for the Laplacian of the root with $B=G$ gives strong $L^1$ convergence, since $G_z$ stays bounded away from zero. Passing to the limit gives (10).

On the measurable set of $Y$ where $\zeta$ is a zero of multiplicity $m$, apply gradient locality to $F_{m-1},F_{m-2}$ composed with the root. Almost everywhere on this set, with values evaluated at $\zeta$,
$$
        \nabla_Y F_{m-1}=-F_m\nabla\zeta,\qquad
        \nabla_Y F_{m-2}=0 .
$$
Using Laplacian locality for the composition with $F_{m-2}$ and (10) now gives $\Delta_Y F_{m-2}=F_m|\nabla\zeta|^2$. Equation (9) differentiated $m-2$ times implies
$$
              \big(|\nabla\zeta|^2+r^{-2}(1-\zeta^2)\big)F_m=0 ,
$$
which is impossible. The set has measure zero.

For a zero of order $m\ge1$ at a fixed endpoint $z=\pm1$, use locality on $F_{m-1}(Y,z)$ directly. In (9) differentiated $m-1$ times only the term $-r^{-2}(2m+p-3)zF_m$ remains there almost everywhere, again impossible. This excludes endpoint zeros for almost every $Y$. Infinite multiplicity was excluded almost everywhere in Section 2.

Consequently the simultaneous zeros in (8) are contained in the finitely many sets $\omega\cdot e=t$, $\omega\cdot e'=0$ with $-1<t<1$ a zero of $F$. For $p=2$ these intersections are empty. For $p\ge3$ their complement is connected as in (7).

## 4. A rotationally invariant region is impossible

Let $U^{(1)},U^{(2)}$ be the limiting fields used above, using the divided difference in case 1. By [the disagreement argument](one-wave-from-a-nearly-radial-harmonic-function.md#3-comparison-with-any-other-obstacle) all $E_j$ lie in one ball, by the farthest point test with the first wave. Since $|D_j|\to0$, Faber–Krahn excludes $E_j\subset D_j$ for large $j$. For the unbounded common exterior $G_j$ take a component $\Omega_j$ of
$(\mathbb R^n\setminus D_j)\setminus\overline G_j$ containing an interior point of $E_j$ outside $D_j$. Both physical fields used above vanish on its boundary by Rellich's lemma, continuation and the Dirichlet conditions. The first restricts to a nonzero Dirichlet eigenfunction there, so $|\Omega_j|$ has a positive lower bound. Extending either restriction by zero gives an $H^1$ function by truncation away from zero on the real and imaginary parts. These extensions are uniformly bounded in $H^1$ by the local bounds for the unrestricted fields.

Pass to weak $H^1$, strong $L^2$ and almost everywhere limits $W_i$, also taking almost everywhere limits for the unrestricted fields. Since $U^{(1)}\ne0$ almost everywhere, $\mathbf1_{\Omega_j}$ converges almost everywhere to an indicator $Q$. This indicator has bounded support and positive integral by the volume bound. We have
$$
                         W_i=Q U^{(i)},\qquad i=1,2.              \tag{11}
$$
For almost every $Y$ the restrictions to the angular sphere of the four functions in (11) are $H^1$ by slicing. The two unrestricted fields have continuous angular representatives there. Off their common zeros,
$$
        Q=\frac{W_1\overline{U^{(1)}}+W_2\overline{U^{(2)}}}
                       {|U^{(1)}|^2+|U^{(2)}|^2}
$$
is locally $H^1$ on the sphere, using (11) for boundedness. Its gradient vanishes by the indicator property. The connectedness proved above therefore gives $Q=Q(y,r)$ almost everywhere.

Project the first equality of (11) to any degree $l$, writing $T_l$ for the corresponding projection of $U^{(1)}$. This gives a compactly supported $H^1$ function $Z_l=Q T_l$, nonzero since $Q$ has positive integral and $T_l$ is nonzero for almost every $Y$ as an angular function. Projection preserves local $H^1$ on centered balls, and $T_l$ satisfies (4) by invariance. Use $f=\overline{Z_l}$ as a test there. It is bounded since $T_l$ is locally bounded. We have $T_l\overline{Z_l}=|Z_l|^2$ and $\nabla Z_l=Q\nabla T_l$ almost everywhere by Sobolev locality applied separately where $Z_l=0$ and where $Z_l=T_l$. Positivity in (4) gives
$$
              \int |\nabla Z_l|^2\le\int |Z_l|^2 .
$$
But the angular energy on the left alone is at least $\Lambda_l L^{-2}\int |Z_l|^2$ for a fixed ball $B_L$ containing the support. This fails for large $l$. It proves both assertions.

## 5. Examples with axial variation

Let $q(y,r)$ be any nonnegative continuous function supported in $B_{R_0}$, invariant around the chosen axis. Fill cubic cells of side $\eta$ as in [the grid construction](two-waves-under-small-angular-variation.md#4-examples-filling-a-ball), using the mass $m_i=\int_{C_i}q$ of each cube $C_i$ and, for $m_i>0$, the radius
$$
           \rho_i=\big((\eta/4)^{2-n}+(n-2)|S^{n-1}|/m_i\big)^{-1/(n-2)}.
$$
The energy and surface-average estimates there use only boundedness and support of $q$. Thus $h_D$ converges in $L^2$ to the solution of $-\Delta h+qh=0$ with outer value one. It is invariant about the axis by uniqueness and has a positive minimum by the strong maximum principle. Hence (1) holds for every fixed $c$ below that minimum when $\eta$ is small. The profile may for example concentrate on several tori centered at different axial heights. Cubic sampling requires no continuous rotation symmetry of the resulting material. Joining by sufficiently thin tubes as in [the surface construction](one-wave-from-a-nearly-radial-harmonic-function.md#4-examples-at-every-fixed-finite-strength) gives connected examples.

**What worked.** On almost every transverse sphere the second field forces the limiting indicator to be constant. No continuity of the indicator in the two remaining variables is required. The angular energy excludes the whole indicator at once.

**Limits.** An axis of the limiting equation and the lower bound $c$ are essential to the proof. It does not cover general prescribed pairs in three dimensions or opposite directions. The [checks](check_axis_comparison.py) verify the derivative identities and the angular energy threshold. They do not give numerical tolerances for (1) or the angle.
