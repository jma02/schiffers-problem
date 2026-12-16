# Two prescribed waves distinguish obstacles near parallel planes

Use closed sound-soft solids in $\mathbb R^n$, $n\ge2$, with $C^2$ boundary and connected exterior. Disconnected material is allowed. The data are the complex far fields in all observation directions. Scale distances by the fixed wavenumber $k$ so the equation is $\Delta U+U=0$. Use any fixed origin, absorbing the two known constant phases in the patterns. Only the true obstacle $D$ must lie in $\overline B_R$. The competitor can be anywhere.

Prescribe two distinct directions. Set
$$
 e=\frac{d_2-d_1}{|d_2-d_1|},\qquad
 \tau=\frac{|d_2-d_1|}{2},\qquad c=\frac{d_1+d_2}{2},\qquad
 t=e\cdot x .
$$
Thus $c\perp e$, $|c|^2+\tau^2=1$, and $0<\tau\le1$. For any $s\in[-R,R]$ put
$$
        Z_s=\{x:t\in s+(\pi/\tau)\mathbb Z\}.
$$

**Theorem 1.** For each $n,R$ there is $\delta>0$ such that the two patterns identify $D$ among **all** admissible competitors if
$$
              D\subset\{x:\operatorname{dist}(x,Z_s)\le\delta\}
                     \quad\text{for some } |s|\le R.              \tag{1}
$$
There is no minimum angle, component size or separation. Opposite directions are included. The result also holds if some of $D$ lies outside the indicated band, provided
$$
    \operatorname{cap}_{H^1}
       (D\cap\{x:\operatorname{dist}(x,Z_s)\ge\delta\})
                                      \le\delta .                 \tag{2}
$$
For both conclusions one can use just the single coherent incident field
$$
 P_s(x)= e^{ic\cdot x}\frac{\sin(\tau(t-s))}{\tau}
       =\frac{e^{-i\tau s}e^{id_2\cdot x}
                      - e^{i\tau s}e^{id_1\cdot x}}{2i\tau}.        \tag{3}
$$
This last statement uses the indicated $s$ in the illumination. With both original patterns given, any such combination is available by linearity, so knowledge of $s$ is unnecessary for the uniqueness assertion about the pair.

For example this works throughout a single slab of sufficiently small thickness perpendicular to $d_2-d_1$. Its lateral extent can be as large as the prescribed enclosing ball allows. The spacing of the parallel planes before rescaling is $2\pi/(k|d_2-d_1|)$. The permissible thickness depends on the scaled radius. There is no requirement that $kR$ be small, and no assertion that one thickness works as $kR$ grows without bound.

## 1. A more general sufficient condition

Use the compact family of incident functions
$$
 P(x)= e^{ic\cdot x}
       \left(A\cos(\tau t)+B\frac{\sin(\tau t)}{\tau}\right),
       \qquad A,B\in\mathbb C,\qquad |A|^2+|B|^2=1 .               \tag{4}
$$
In compactness arguments include $\tau=0$ by setting $\sin(\tau t)/\tau=t$. Every nonzero combination of the two waves is in (4) after scaling by a nonzero constant. For $\tau>0$ the function is in their span. The limiting functions still solve Helmholtz. They are nonzero, and the zero set of each member, if nonempty, is a union of parallel planes. Indeed the scalar factor in parentheses solves $h''+\tau^2 h=0$ with $h(0)=A,h'(0)=B$. In particular its zero set has measure zero, and every component of its complement in $\mathbb R^n$ is unbounded.

For an incident function $P$ write
$$
   b_D(P)=\inf\{\|\psi\|_{H^1(\mathbb R^n)}:
                  \psi\in H^1_0(B_{R+1}),\quad
                         \psi=P\text{ a.e. on } D\}.              \tag{5}
$$
The equality includes the material interior, so the exterior traces also agree. In particular (5) controls both the interior norm of $P$ and the cost of extending its boundary data. Use the squared $H^1$ norm of real functions at least one on a neighborhood of the compact set, minimized by infimum, for the capacity in (2).

**Theorem 2.** There is an $\eta(n,R)>0$ such that
$$
                            \inf_{P\text{ in (4)}} b_D(P)<\eta(n,R)
                                                                    \tag{6}
$$
implies uniqueness from the two prescribed patterns. Here in (6) take only the coefficients in (4) for the given directions. For any $\sigma>0$ there is also $\eta(n,R,\sigma)>0$ such that one pattern for $P$ itself suffices when
$$
                  b_D(P)<\eta(n,R,\sigma),\qquad
                    |B|^2+\tau^2|A|^2\ge\sigma^2 .                 \tag{7}
$$

The proof has three steps. Smallness in (5) gives a uniform estimate on the scattered field for that combination. A separate argument confines any matching competitor. Finally a directional derivative in the region of disagreement contradicts the smallness of the scattered field.

## 2. A uniform estimate for obstacles with small incident data

Suppose $D_j\subset\overline B_R$ and $P_j$ belong to the family (4), with $b_{D_j}(P_j)\to0$. Pass to converging parameters, so $P_j\to P_*$ smoothly on compact sets. Choose $\psi_j$ as in (5) with norm tending to zero. For every compact set $L$ disjoint from the zeros of $P_*$, choose a smooth compactly supported cutoff $\chi$ equal to one near $L$, with support away from those zeros. For large $j$,
$$
                    h_j=\chi\psi_j/P_j\ \longrightarrow\ 0
                                  \quad\text{in }H^1(\mathbb R^n). \tag{8}
$$
The quotient is used only on the support of $\chi$. Thus $h_j=1$ on the part of $D_j$ in $L$, up to null sets. This will let us test the equation through material located away from the limiting planes.

Let $V_j\in H^1_{\rm loc}(\mathbb R^n)$ vanish almost everywhere in $D_j$ and be outgoing outside $B_{R+1}$. Suppose for every compactly supported $H^1$ test function $\varphi$ vanishing in $D_j$,
$$
   \int (\nabla V_j\cdot\nabla\bar\varphi-V_j\bar\varphi)
       =\int (\nabla f_j\cdot\nabla\bar\varphi-f_j\bar\varphi),
          \qquad f_j\in H^1_0(B_{R+1}).                            \tag{9}
$$
We claim
$$
         \|V_j\|_{H^1(B_{R+2})}\le C\|f_j\|_{H^1}
                             \quad\text{for all large }j.         \tag{10}
$$
The constant may first be taken for the sequence. Uniformity for all sufficiently small data follows by the same contradiction with ratios tending to infinity.

If (10) fails, normalize a subsequence to left side one and right-hand data tending to zero. The normalized functions are free Helmholtz solutions on $R+1<|x|<R+2$. Interior estimates and the outgoing representation on a fixed sphere within this annulus give smooth convergence after extraction on compact subsets of $|x|>R+1$, including across the sphere of radius $R+2$, to an outgoing solution. They also give convergence of the far fields. Use weak $H^1$ and strong local $L^2$ compactness on the inside, with strong $L^2$ convergence on $B_{R+2}$. Call the limit $V$.

Test with $V_j$ up to $r=R+2$, using a radial cutoff and then integration by parts in the free annulus. In normalized variables,
$$
   \int_{B_{R+2}}(|\nabla V_j|^2-|V_j|^2)
       =\int_{r=R+2}\overline{V_j}\,\partial_r V_j\,dS+o(1).        \tag{11}
$$
By the imaginary part, the limiting outgoing flux is zero. Its imaginary part is the squared far-field norm up to a positive constant by radiation. Rellich's lemma gives $V=0$ outside the sphere.

Now let $\varphi$ be smooth and compactly supported off the zeros of $P_*$. Take $L$ containing its support in (8). In (9) the tests $\varphi(1-h_j)$ are admissible and converge strongly in $H^1$ to $\varphi$. Thus $(\Delta+1)V=0$ off the limiting zero planes. Every component there reaches the exterior of the sphere because $n\ge2$. Unique continuation gives $V=0$ in each, hence almost everywhere. Strong $L^2$ convergence and the real part of (11) force the normalized gradient norms to tend to zero, contradicting the normalization. This proves (10).

For any incident solution $I$ let $U_j(I)$ denote the total field for $D_j$, extended by zero into the material. Set $w_j(I)=U_j(I)-I$, so inside $D_j$ this extension of the scattered field is $-I$. If $f_j=I$ on $D_j$, $V_j=w_j(I)+f_j$ satisfies (9) by the Dirichlet equation in the exterior and the free equation for $I$. Taking $I=P_j$ and $f_j=\psi_j$ gives
$$
          w_j(P_j)\to0\quad\text{in }H^1(B_L)
                         \text{ for each fixed } L,\qquad
          \sup_{|x|\ge R+2} (|w_j(P_j)|+|\nabla w_j(P_j)|)\to0.     \tag{12}
$$
The far-region estimates follow by representation on a fixed sphere in the free annulus, with the outgoing fundamental solution and its derivatives bounded by $C(1+|x|)^{-(n-1)/2}$ at large distances. Taking instead $I$ to be **any** unit plane wave and $f_j$ its product with a fixed cutoff equal to one on $\overline B_R$ gives
$$
                |w_j(I)(x)|\le C(1+|x|)^{-(n-1)/2}
                                    \quad(|x|\ge R+2)              \tag{13}
$$
uniformly in $j$ large and in the direction. There was no regularity estimate on the changing obstacle boundaries.

## 3. Confining the competitor

Argue by contradiction to either assertion of Theorem 2, taking a sequence as in Section 2 with distinct matching obstacles $H_j$. Write $G_j$ for the unbounded common exterior. By Rellich's lemma and continuation the fields for matched illuminations agree there. In both cases the fields for $P_j$ agree there. In the first case this follows from linearity. In particular they vanish at an exposed point of the competing wall outside $D_j$, meaning a point in $\partial H_j\cap\partial G_j$ outside $D_j$. Near such a point the local exterior of the smooth wall belongs to $G_j$, since it is connected and meets $G_j$. Thus the field for $D_j$ vanishes along the local wall and its tangential derivatives vanish there.

If both plane patterns match, a farthest point of $H_j$ from the origin outside $\overline B_{R+2}$ is exposed by the outward ray. The total field for the first illumination vanishes there, so the scattered modulus equals one. By (13) this bounds the radius of $H_j$ uniformly.

Suppose only the combination in (7) is matched. The identity
$$
       |\partial_{e_j}P_j|^2+\tau_j^2 |P_j|^2
                        =|B_j|^2+\tau_j^2|A_j|^2\ge\sigma^2        \tag{14}
$$
follows from the scalar ODE in (4). Pick two fixed levels $T_-<-R-2$ and $T_+>R+2$ where the limiting scalar factor is nonzero. No point of $H_j$ is on either plane $e_j\cdot x=T_\pm$ for large $j$. Indeed, if a section is nonempty, maximize $v\cdot x$ there for any unit $v\perp e_j$. The point is exposed by a ray in that plane missing $D_j$. At that point $|P_j|$ is bounded below independently of $j$ by the choice of level, contradicting (12).

If any material of $H_j$ lies beyond one of these planes, maximize $v\cdot x$ on that part of $H_j$. It is compact, and the maximizer is strictly beyond the plane. It is again exposed by a ray, and $e_j$ is tangent to its boundary because the maximum is now an unconstrained local supporting point. Both $U_j(P_j)$ and $\partial_{e_j}U_j(P_j)$ vanish there, contradicting (12) and (14). This bounds the $e_j$ coordinate. The perpendicular projection of $H_j$ also lies in the disk of radius $R+2$ in $e_j^\perp$ for large $j$. Otherwise maximize a perpendicular linear functional with support value above $R+2$ and repeat the last argument. This proves a fixed ball bound in both cases, without imposing it on the competitors.

## 4. The region of disagreement

Enlarge a fixed $L$ so that all the obstacles lie strictly in $B_L$. The volumes $|D_j|$ tend to zero. Indeed $\int_{D_j}|P_j|^2\to0$ by (5), and $P_j\to P_*$ uniformly on the ball with $P_*\ne0$ almost everywhere.

If $H_j\subset D_j$, then $G_j$ is the exterior of $D_j$ and the field for $H_j$ vanishes on $\partial D_j$. Its restriction to any nonempty open component of $\operatorname{int}D_j\setminus H_j$ is a nontrivial Dirichlet eigenfunction at one. There is such a component since the solids are distinct and the closures of their interiors. The restriction belongs to $H^1_0$ there by truncating real and imaginary parts away from zero, using continuity and the zero boundary values. Nontriviality follows by continuation in the connected exterior and the nonzero incident function. In particular the total field cannot vanish identically, since the incident field in (4) has constant nonzero modulus along some line perpendicular to $e_j$, while an outgoing correction decays. Faber–Krahn gives a positive lower volume bound depending only on $n$, which is impossible.

Thus after discarding finitely many terms, $H_j$ protrudes outside $D_j$. Take a component $\Omega_j$ of
$$
             (\mathbb R^n\setminus D_j)\setminus\overline{G_j}
$$
containing a point of $\operatorname{int}H_j$ outside $D_j$. It is contained in $B_L$. On its boundary $U_j(P_j)$ vanishes, either by its own condition or by equality with the other field along $G_j$ and continuity. As above,
$$
             U_j(P_j)|_{\Omega_j}\in H^1_0(\Omega_j),
                       \qquad |\Omega_j|\ge v_n>0 .                \tag{15}
$$

Choose a unit vector $v_j\perp e_j$. The first order operator
$$
                X_j=\partial_{v_j}-i c_j\cdot v_j
$$
annihilates $P_j$. For every $u\in H^1_0(\Omega_j)$,
$$
             \|u\|_{L^2(\Omega_j)}
                 \le \frac{2L}{\pi}\|X_j u\|_{L^2(\Omega_j)} .     \tag{16}
$$
To see this extend $u$ by zero, multiply by $e^{-ic_j\cdot x}$ and apply the one-dimensional Dirichlet inequality along lines parallel to $v_j$ in the slab $|v_j\cdot x|<L$. Apply (16) to (15) and subtract $w_j=w_j(P_j)$. We obtain
$$
   \|P_j\|_{L^2(\Omega_j)}
       \le \|w_j\|_{L^2(\Omega_j)}
          +\frac{2L}{\pi}\big(\|\nabla w_j\|_{L^2(\Omega_j)}
                                  +\|w_j\|_{L^2(\Omega_j)}\big)
                             \longrightarrow0                    \tag{17}
$$
by (12). This is impossible since the limiting incident function is nonzero almost everywhere on $B_L$ and $|\Omega_j|\ge v_n$. Explicitly, choose $a>0$ so that $|\{|P_*|\le 2a\}\cap B_L|<v_n/2$ and use uniform convergence. This proves Theorem 2.

## 5. From planes to small data

The coefficients of (3) in (4) before normalization are
$$
            A=-\sin(\tau s)/\tau,\qquad B=\cos(\tau s).
$$
Their Euclidean norm is between one and $\sqrt{1+R^2}$. After normalization (14) holds with $\sigma=1/\sqrt{1+R^2}$. Before normalization $|P_s|\le\operatorname{dist}(x,Z_s)$ and the gradient is bounded on $B_{R+1}$ uniformly in all the parameters.

Use a fixed smooth cutoff equal to one on $\overline B_R$ and supported in $B_{R+1}$. Multiply it and $P_s$ by a Lipschitz cutoff $\chi_\delta$ equal to one up to distance $\delta$ from $Z_s$, zero beyond $2\delta$ and with gradient bounded by $2/\delta$. The resulting function has $H^1$ norm at most $C_{n,R}\sqrt{\delta}$, since the support has volume $O_{n,R}(\delta)$ by the spacing of at least $\pi$ and the product gradient is bounded. Under (2) choose a function $h$ of $H^1$ norm at most $\sqrt{2\delta}$ equal to one near the exceptional set after truncation to $[0,1]$. Replace $\chi_\delta$ by $\chi_\delta+(1-\chi_\delta)h$. This adds at most $C_{n,R}\sqrt\delta$ to the norm, since $P_s\nabla\chi_\delta$ is uniformly bounded. The extension now agrees with $P_s$ throughout $D$ up to null sets. Choose $\delta$ sufficiently small and apply (7), proving Theorem 1. $\square$

**What worked.** The zero planes of the limiting incident combination cannot enclose a bounded component. This gives the uniform exterior estimate even for changing obstacles with arbitrarily many pieces. The transverse derivative estimate (16) then works on any bounded shape of disagreement. Identity (14) confines competitors even with only the single coherent pattern in Theorem 1.

**What did not suffice.** Small values of an incident wave on a boundary alone do not provide the small extension norm in (5). Material enclosing a resonating region can obstruct an argument based only on small boundary data. The cutoff in Section 5 controls the extension on the whole solid. The proof does not give a numerical thickness or treat arbitrary obstacles of large extension norm. The [checks](check_parallel_planes.py) verify the wave representation, scalings, energy identity and the conjugation used in (16).
