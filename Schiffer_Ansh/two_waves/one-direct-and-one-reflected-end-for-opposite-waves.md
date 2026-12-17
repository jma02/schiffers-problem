# One direct and one reflected end for opposite waves on a disk array

**Theorem.** Let $D$ be a finite union of pairwise disjoint closed disks in the plane, $k>0$, with sound-soft boundary. Use the two total fields for $d,-d$ and their physical conjugates, complexified from the fluid. Rotate so that $d=1$ in complex notation. Use the continued coordinates of the [disk array proof](every-finite-disk-array.md). Let the first actual coordinate be $T$ near its original infinity. Let the other be $X_l(S)$ with a **nonempty** reduced list of $l$ circle reflections starting at an unfolded infinity $S$. Any fixed accesses are allowed.

Suppose a common zero graph on a sector at infinity on these lifts has
$$
                            T=S+C_0+o(1).                                \tag{1}
$$
Then $l=1$ and $T=S$ identically. Thus the graph is part of the complexified equation of an original circle. The coordinates can be interchanged.

The expansion in (1) need hold only on one open sector. The conclusion requires no regularity of the graph at infinity. We first construct approximations holomorphic on full annuli, using only short final segments of the characteristic integrals. The second illumination permits the [half-turn comparison](carrying-a-zero-graph-through-a-half-turn.md) with a nontrivial field having no incident part.

## 1. Trace bounds on fixed lifts

Write $p=k^2/4$, $\alpha=\pm ik/2$, so $\alpha^2=-p$. The signed incident term is $e^{\alpha(z+w)}$ in independent complex coordinates. The two signs occur as outgoing solutions and as conjugates of the opposite outgoing solutions, with different scattered terms. Use a real exterior point $b$ as anchor in both coordinates. For a reduced list of maps, starting with $X_0(S)=S$, write
$$
 X_i(S)=u_i+v_i/S+w_i/S^2+O(S^{-3}),\qquad i=1,\ldots,l .
$$
In the first step $X_1(S)=u_1+v_1/(S-c)$ with $v_1$ the squared radius and $c$ the source center. Each step is an inversion between the two complex coordinate planes as in (1) of the disk array proof. In particular $v_1>0$ and $0<|v_{i+1}|<|v_i|$, because distinct disks have positive separation.

We need the following quantitative version for **fixed** lists and lifts. On bounded intervals of the final lifted angles the total trace at an end $X_i(S)$ has bound
$$
                       C\exp(C\sqrt{|S|}+\max(0,\Re(\alpha S))).          \tag{2}
$$
With no incident input the last term can be omitted. At an empty list the trace after subtracting its plane has the bound without the last term. More generally, the same bound without that term holds for the difference of traces with a given reduced list on different fixed histories of the same field. Allowing $n$ extra final turns taken at the fixed large cutoff costs at most an additional factor $C e^{Cn}$ for the small terms.

Here is a proof including retraced steps. Use the notation
$$
 J(a,h)=\sum_{j\ge0}\frac{(-pah)^j}{(j!)^2},\qquad
 L_{xy} f(s)= f(s)+\int_{s_0}^s
       J_a(x(s)-x(t),y(s)-b)x'(t)f(t)\,dt ,                               \tag{3}
$$
where $J_a$ is the derivative in the first argument. The variables $x,y$ are successive coordinate maps. At every crossing the characteristic formula (3) in the disk array proof gives
$$
                      L_{xy} f_x+L_{yx} f_y=H.                            \tag{4}
$$
Here $f_x,f_y$ are the traces based at $b$ in the other argument. The native wall identity supplies (4) on the two paired paths. The term $H$ consists of compact histories and the anchor term when $s_0$ is the cutoff. Starting at any path to the end, reflecting the part after its first crossing and conjugating the path up to that crossing removes one crossing for the other trace. Repeat until the starting trace is on the original tile. Thus (4) applies along a finite list that can have retracings. The same unfolded terminal parameter is used in all the integrals.

On fixed prefixes with $n$ extra cutoff turns the compact traces and their variations cost $C e^{Cn}$. On the original tile this follows from the exterior layer representation and its logarithmic periods. At each of the fixed number of crossings the compact paths have length $O(1+n)$ with bounded coordinate images. The Volterra equation there has bounded kernel and costs at most $C e^{Cn}$ by ordered integration, also for derivatives by differentiating it. All turns can be made after the crossings in the end charts. Thus on the ray $s=re^{i\theta}$ the term $H$ in (4) is bounded by $C e^{Cn+C\sqrt r}$, since at most one argument is large.

For detail on the inverses, use the supremum norm with weight $e^{-K\sqrt r-\lambda r}$, $\lambda\ge0$. We can increase the fixed $K$ finitely many times. If $x$ is bounded, the integral kernel at earlier radius $t$ is bounded by
$$
                      C r t^{-2}\exp(C\sqrt{(r-t)/t}).
$$
For $t\le r/2$ choose $K$ large so the weight ratio leaves exponential decay in $\sqrt r$. For $t\ge r/2$ the weighted integral is $O(1/\sqrt r)$ since $\sqrt r-\sqrt t\ge(r-t)/(2\sqrt r)$. With a sufficiently large cutoff the integral norm is less than $1/2$. If $x(s)=s$, then $y(s)=y_\infty+O(1/s)$. Compose (3) on the right with the constant convolution having second argument $-(y_\infty-b)$. The new second argument is $y(s)-y_\infty$ by the series convolution law, using the frozen argument at the output. The new kernel is $O(1/r)$, so the same small-norm estimate holds. Each constant convolution and its inverse send a bound $C e^{K\sqrt r+\lambda r}$ to such a bound with a larger fixed $K$, directly by the series. This proves the required inverse and forward estimates.

The original scattered layer has growth $C e^{Cn+C\sqrt r}$ on the ray. Errors of this size pass through (4) with the same type of bound. In the homogeneous part a retracing cancels exactly since the transfers $-L_{yx}^{-1}L_{xy}$ and $-L_{xy}^{-1}L_{yx}$ are inverse. The terminal input on the original tile is the same plane on every history. Use $\lambda=\max(0,\Re(\alpha e^{i\theta}))$ for this input. This proves (2) and its variants. For comparison between different histories use the same ray and cutoff. Bounds on smaller end charts also hold for derivatives by Cauchy's estimate.

In particular let
$$
         F(T,S)=(U_+-\overline{U_-})(T,X_l(S)),                           \tag{5}
$$
where conjugation is on the physical plane before complexification. This is nonzero as a germ. Otherwise the scattered part of $U_+$ would be both incoming and outgoing, hence zero by Rellich uniqueness, impossible on a sound-soft wall. Nonvanishing as a germ persists by continuation, and $X_l$ is a regular local coordinate for large finite $S$. The estimates just proved and the characteristic formula give
$$
                 F_{TS}=-p X_l'(S)F,\qquad
                 \log^+|F|\le C\sqrt R
                 \quad(R/8<|S|,|T|<8R).                                \tag{6}
$$
Here both lifted angles range in arbitrary fixed bounded intervals. Indeed the actual other coordinate $X_l(S)$ and its whole fixed access followed by the terminal ray stay bounded, so the kernels cost at most $C e^{C\sqrt R}$, with polynomial factors absorbed. This verifies the small-growth hypothesis of the half-turn comparison.

## 2. An annulus of approximations

Shrink the sector in (1) and choose the sign with $\Re(\alpha S)\ge\epsilon |S|$ there. Write $T=S+x$ with $x$ in a fixed bounded disk large enough for the proposed constant. For $R/4<|S|<4R$ use the short segment
$$
             s=S-\theta t,\qquad 0\le t\le\delta R,\qquad
                 \theta=\bar\alpha/|\alpha|,\qquad s_0=S-\theta\delta R,
$$
traversed from $s_0$ to $S$. Fix $\delta>0$ small, in particular $\delta<1/16$ and $|\alpha|\delta<\epsilon/8$. All points of the segment have modulus comparable to $R$, even when $S$ is on the opposite ray. We define approximations by (3) on this segment using the **reduced** list.

Set $f_1,\ldots,f_l$ for this calculation by
$$
 \begin{split}
   L_{X_1,X_0}f_1(s)&=-e^{\alpha(s+X_1(s))},\\
   L_{X_i,X_{i-1}}f_i(s)&=-L_{X_{i-1},X_i}f_{i-1}(s),\qquad 2\le i\le l .
 \end{split}                                                             \tag{7}
$$
These are approximating traces. In the last operation use $y=T=S+x$ as a constant opposite coordinate and define
$$
       B_R(S,x)=e^{-\alpha S}
        \left(e^{\alpha(T+X_l(S))}+(L_{X_l,T}f_l)(S)\right).              \tag{8}
$$
They are holomorphic in the indicated parameters by ordered Volterra integration in fixed segment offsets. In every operator of (7)–(8) the differentiated coordinate is bounded, with derivative $O(R^{-2})$. Its difference over the segment is $O(R^{-1})$, and the other argument is $O(R)$. Thus the kernel is $O(1/R)$, even $O(1/R^2)$ if the other argument stays bounded. After dividing each input and output by $e^{\alpha s}$ the kernel gains $e^{-|\alpha|(t_{\rm old}-t)}$. All integral norms are then $O(1/R)$. In particular throughout the full annulus,
$$
                 B_R(S,x)=e^{\alpha(x+u_l)}
                              +(-1)^l e^{\alpha u_1}+O(1/R).             \tag{9}
$$

On the growing sector with $R<|S|<2R$, (8) approximates $e^{-\alpha S}U_\alpha(T,X_l(S))$ with error at most $e^{-c_1R}$ for a fixed $c_1>0$, on the given determinations. To verify this, take the histories up to $s_0$ on terminal rays with bounded turns, then the displayed segment. This choice is compatible with the lifts by the bounded angular deformation. On those earlier paths (2) bounds all trace contributions by
$$
              C\exp(\Re(\alpha S)-|\alpha|\delta R+C\sqrt R)
$$
including the kernels in (4) since at most one of each pair of arguments is large and $\Re(\alpha s_0)>0$. Integrations cost at most extra polynomial factors. For fixed histories the number of steps, including retracings, is fixed. Unweighted forward and inverse operators on the short segment cost $C e^{C\sqrt R}$ at most. For a bounded differentiated argument the kernel is $O(1/R)$ and Gronwall suffices. For an unbounded one use the constant convolution and its inverse as in Section 1, with residual kernel $O(1/R)$ on the segment. Thus the errors from cutting the histories remain exponentially small after normalization. The homogeneous transfers cancel retracings as before.

For the first step of (7), transfer of the plane from the large argument gives the exact incident solution up to the same error: apply the characteristic formula to the plane itself. Its bounded-coordinate trace and the compact terms cost at most $C e^{C\sqrt R}$ and its earlier large trace has the preceding history bound. The original scattered trace is small by Section 1. The same subtraction of the plane applies in (8) with the direct argument $T$, leaving its small scattered trace and the bounded-coordinate terms of the plane. These estimates justify (7)–(8) including when the original compact paths have extra crossings.

Equation (1) and (9) imply $e^{\alpha(C_0+u_l)}=(-1)^{l+1}e^{\alpha u_1}$. This is a simple root of the limiting equation in $x$. On a small fixed disk about $C_0$, (9) gives a unique holomorphic root $x_R(S)=C_0+O(1/R)$ of $B_R$, by Rouché. Uniformity for derivatives follows by Cauchy's estimate on a larger disk. Shrinking the small disk if necessary the difference quotients there stay bounded away from zero. Consequently $g_R(S)=S+x_R(S)$ approximates the proposed graph as in (3) of the half-turn comparison. Apply that proposition with (5)–(6). On the opposite ray there are arbitrarily large points, $5R/4\le |S|\le7R/4$, at which **all** fields vanish with
$$
                            x=x_R(S)+O(e^{-c_2R}).                        \tag{10}
$$
The scaled approximation $x_R$ is still the one formed with the initial sign. We can compare it with (7)–(8) formed with the other sign, for which this new ray is growing.

## 3. Comparing the two signs

We compute the coefficients directly for (7)–(8). For the trace $f_i$ let
$$
               M_i(y)=\frac{(L_{X_i,y}f_i)(S)}{f_i(S)} .
$$
Only the endpoint value of $y$ matters in this expression. By the preceding estimates $f_i(s)e^{-\alpha s}=(-1)^i e^{\alpha u_1}+O(1/R)$ along the segment, so these ratios exist. Near its final end we use
$$
  f_i(S-d)/f_i(S)=e^{-\alpha d}(1+O((1+|d|)/R^2)),\qquad d=\theta t,
                         \quad 0\le t\le\delta R/4 .                      \tag{11}
$$
Indeed the normalized traces have a constant plus $a_i/s+O(1/R^2)$ uniformly for $0\le t\le\delta R/2$. To see this, substitute the leading estimates into (7). For the first denominator the kernel is $p v_1/s+O((1+|d'|)/R^2)$ at output $s$ and backward displacement $d'$ along the segment, by the series in (3). Integrate against $e^{-\alpha d'}$. The remaining length to the start is at least $\delta R/2$ on this part. All later bounded-coordinate kernels are already $O(1/R^2)$. This gives the asserted first-order expansion and (11). Contributions beyond $\delta R/4$ to the endpoint integrals are exponentially small by the normalized trace bounds.

For $y=y_\infty+O(1/R)$ finite the result is
$$
                 \log M_i(y)=-\alpha v_i(y_\infty-b)/S^2+O(R^{-3}).       \tag{12}
$$
For $y=S+x$ it is
$$
 \log M_i(S+x)=-\frac{\alpha v_i}{S}
     +\frac{-\alpha(v_i(x-b)+2w_i)-2v_i}{S^2}+O(R^{-3}).                  \tag{13}
$$
Use the logarithm near one. To check (13), omitting the index on $v_i,w_i$, the kernel at displacement $d$ is
$$
        \frac{p v}{S}+
        \frac{p v(x-b)+2p(vd+w)+p^2v^2d/2}{S^2}
                                   +O((1+|d|)^2/R^3).
$$
Indeed $X_i(S)-X_i(S-d)=-v d/S^2+O((|d|+|d|^2)/R^3)$ and $X_i'(S-d)=-v/S^2-2(vd+w)/S^3+O((1+|d|)^2/R^4)$. The factorial series controls the remainders since the product of the kernel arguments stays bounded. Integrating with (11) replaces $1,d$ by $1/\alpha,1/\alpha^2$ up to exponentially small errors. The term quadratic in $v$ cancels on taking the logarithm. For (12) the kernel simply starts with $p v(y_\infty-b)/S^2$.

Set $X_{l+1}(S)=S+x$ just in the following product. Telescoping (7) gives the exact root equation for (8),
$$
      e^{\alpha(x+X_l(S))}=(-1)^{l+1}e^{\alpha X_1(S)}
                 \prod_{i=1}^l \frac{M_i(X_{i+1}(S))}{M_i(X_{i-1}(S))}.
                                                                            \tag{14}
$$
For the second sign (10) gives this with an exponentially small error at the very same $S,x_R(S)$, since its approximation is exponentially accurate there and has bounded derivative. The limiting constant relation holds for both signs by inversion. Divide by that relation, take logarithms near one and divide by $\alpha$. Terms (12) and the odd terms of (13) now agree for the two signs, including all dependence on $x_R(S)$. Only the final numerator and the initial denominator involve (13). Subtraction gives
$$
                       \frac{4(v_1-v_l)}{\alpha S^2}=O(R^{-3}).
$$
Hence $v_l=v_1$ and strict contraction forces $l=1$.

For this last case we need one more coefficient. Differentiating in $x$ gives
$$
 \partial_x\log M_1(S+x)=-\frac{\alpha v_1}{S^2}
                    +\frac{-2\alpha w_1-2v_1}{S^3}+O(R^{-4}).             \tag{15}
$$
Indeed the derivative of the kernel is
$$
            \frac{p v_1}{S^2}
            +\frac{2p(v_1d+w_1)+p^2v_1^2d}{S^3}
                       +O((1+|d|)^2/R^4).
$$
Use (11) and divide by $M_1=1-\alpha v_1/S+O(R^{-2})$ to cancel the quadratic term. For $l=1$ the product logarithm in (14) is the integral of (15) from $0$ to $x$, and $X_l=X_1$. Thus at the common points
$$
    x_R-C_0=-v_1 x_R/S^2+(-2w_1-2v_1/\alpha)x_R/S^3+O(R^{-4}).
$$
Comparing signs and passing to the limit gives $C_0=0$, since $v_1>0$.

For $l=1$ the root $x_R=0$ is now exact throughout the annulus, directly by (7)–(8). The final assertion of the half-turn comparison with $g_*(S)=S$ proves $T=S$ on the original graph. This gives $(z-c)(w-\bar c)=v_1$ for an original disk, with the appropriate order of coordinates. The polynomial identity continues back along the common curve. On a physical arc it says the arc is on the circle. This proves the theorem.

**What worked.** The cancellation of the incident terms produces the smaller growth (6). Truncating the ray at a distance proportional to $R$ gives a single holomorphic approximation around the entire annulus. The sign-independent term $-2v_i$ in (13) then detects the contraction, and (15) rules out the residual shift. [Exact checks](check_direct_reflected.py) verify the integral coefficients and their two sign comparisons.

**Remaining requirement for disk arrays.** The theorem starts from (1) on a fixed pair of lifts with the first coordinate direct. A comparison in which both reflection lists are nonempty does not by itself provide this configuration.
