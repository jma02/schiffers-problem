# A logarithmic saving in the planar hidden area

With the hypotheses of the all-size one-wave list theorem, let $A=\max(1,kR)$. There is an absolute constant $C$ such that
\[
      k^2|H_F|+\log_2 L \le C\frac{A^6}{[\log(2+A)]^{1/8}}.
\]
Here $H_F$ is the common hidden set for the full measured complex far field of one prescribed traveling plane, and $L$ counts all matching obstacles. The key quantitative inputs are the angular mean-square bound for the outgoing field and propagation of its modulus along a phase level through a nonisolated zero. [All-size coefficient bounds](191-all-size-planar-list.md) · [Distant-wall localization and directional current](195-distant-walls.md)

Set $k=1$, $d=(1,0)$, $m=64\lceil(64A)^2\rceil$, $t=r/m^2$ and $u=m\theta$ measured from the incidence direction. Use the outgoing envelope $W(t,u)=e^{-ir}w(r,u/m)$ and let $B$ be an absolute constant greater than twice the outer guard radius divided by $m^2$. Put $\eta=(\log m)^{-1/8}$. All estimates below are for sufficiently large $m$, and the sixth-power bound treats the remaining sizes. Constants can depend on the fixed $B$.

## Quantitative angular localization

For $\eta/8\le t\le 2B$, uniformly over real angles,
\[
 |W|+|W_u|\le Ct^{-1/2},\qquad |W_t|\le C(1+t^{-7/2}),\qquad
 \int_{-\pi m}^{\pi m}|W(t,u)|^2du\le C/t.                     \tag{1}
\]
For the first bound, the Hankel estimate $|H_n(r)|\le r^{-1/2}$ applies through $m$ and $\sum_{|n|\le m}|b_n|\le Cm$. Angular differentiation costs at most one per mode after scaling. For the time derivative use the normalized radial approximation and its derivative energy bound. Its dephased error has radial derivative $O(m^2/r^2+m^4/r^3)$, while the leading dephased exponential has derivative $O(m^2/r^2)$. Differentiating the factor $r^{-1/2}$ and multiplying the radial derivative by $m^2$ gives the stated power of $t$. The higher orders are exponentially small after either derivative by the factorial majorant at $m+1$ and its geometric decrease for $r\ge2(m+1)$. Parseval gives the last estimate using $\sum|b_n|^2\le Cm$. [Hankel energy estimate](192-angular-shadow.md) · [Differentiated tails](195-distant-walls.md)

At a nonisolated zero $(t_0,u_0)$ with $\eta\le t_0\le B$ put $D=m\,\mathrm{dist}(u_0/m,2\pi\mathbb Z)$. We claim $D\le C\eta^{-7/2}$. Suppose instead $D$ exceeds a sufficiently large constant times $\max(1,t_0^{-7/2})$. The phase level through the zero is
\[
             m^2t(1-\cos(u/m))+\arg W(t,u)=(2j+1)\pi.
\]
For $t_0/2<t<2t_0$ and $|u-u_0|\le K/t_0$, with $K$ a fixed constant to be chosen, the angular distance to the forward direction stays comparable to $D/m$ if the lower bound for $D$ is sufficiently large. Wherever $|W|\ge1/2$, (1) makes the $t$-derivative of this phase at least $cD^2-C(1+t_0^{-7/2})$ and bounds the absolute $u$-derivative by $C(t_0D+t_0^{-1/2})$. The local level graph $t=T(u)$ has $|T'|\le C t_0/D$. Real analyticity and accumulation of distinct zeros force $|W(T(u),u)|=1$ identically on this graph. It continues up to $u_0+K/t_0$ because the slope keeps $|T-t_0|\le CK/D<t_0/2$, the modulus remains one, and the implicit derivative remains nonzero. Phase branches can be continued along the graph. The time derivative in (1) then gives $|W(t_0,u)|\ge1/2$ on the full interval by increasing the lower bound on $D$ again. Its length is less than the angular period $2\pi m$ for large $m$. Taking $K$ greater than four times the last constant in (1) contradicts that angular integral. This proves the claim, with constants independent of $\eta$.

It follows that the bounded chambers and the material at $r>\eta m^2$ lie in $|u|\le H$ with $H=C_0\eta^{-7/2}$ and sufficiently large absolute $C_0$. Outside this sector the region $r>\eta m^2$ connects to infinity around locally isolated zeros. The rest of $H_F$ there consists of a zero set of area zero. This is the same geometric argument as in the distant-wall proof.

## Uniform small-value estimate on a forward interval

At each $\eta\le t\le B$, let $f(z)=e^{-ir}U(r,z/m)$. On the real interval $[-H,H]$ there is some $z_*$ with $|f(z_*)|\ge1/2$, since otherwise $|W|>1/2$ throughout it, violating (1). For $|z-z_*|\le16H$ there is a holomorphic extension with
\[
                   \log^+ |f(z)|\le C H^2 .                        \tag{2}
\]
The low outgoing modes cost at most $Ct^{-1/2}\exp(16H)$ there, while in the exponentially small tail the factor $\exp(16H|n|/m)$ preserves geometric decrease because $H=o(m)$. For the plane, the absolute imaginary part of $r\cos(z/m)$ is at most $C t H^2$ by the elementary sine and hyperbolic sine bounds. This proves (2).

Here is a real sublevel estimate with absolute constants. Center the variable at $z_*$ and rescale by $2H$ so the interval of interest lies in $|s|\le1$. Jensen's formula on $|s|=8$ gives at most $C H^2$ zeros in $|s|\le4$, using (2) and $|f(0)|\ge1/2$ in the rescaled coordinates. Choose $3<b<4$ with no boundary zero, factor its finitely many zeros in $|s|<b$ by disk Blaschke factors, and denote the zero-free quotient by $g$. On $|s|=b$, $|g|=|f|\le e^{CH^2}$, while $|g(0)|\ge1/2$. Apply Harnack to $CH^2-\log|g|$ to get $|g(s)|\ge e^{-C'H^2}$ on $|s|\le1$. Each Blaschke factor there has modulus at least $|s-\alpha|/5$, where $\alpha$ is its zero. If all distances from the zeros are at least $\delta=5\exp[-c(\log m)/H^2]$, the product lower bound gives $|f|>m^{-1/4}$ for a sufficiently small absolute $c$, since $H^2=o(\log m)$. Cover the remaining real set by intervals of total length at most $2\delta$ times the number of zeros. Restoring the original coordinate gives
\[
  |\{u\in[-H,H]: |f(u)|\le m^{-1/4}\}|
       \le C H^3\exp[-c(\log m)/H^2].                              \tag{3}
\]
This argument also covers a zero-free disk directly by the same Harnack inequality.

## Converting pressure mass to area

Let $D_b$ be the union of the bounded native nonzero chambers, and $J=\Im(\overline U\nabla U)$. The current restricted to $D_b$ is divergence free. Put $s=r+d\cdot x$ and integrate its scalar product with the gradient of $(s-\eta m^2/2)_+$, cut off outside the common guard. On the active region $r\ge\eta m^2/4$, $1+e_r\cdot d=s/r\ge c\eta$. Formula (1) gives $|\nabla w-i e_r w|\le C m^{-1}\eta^{-3/2}$ because $m^{-2}\eta^{-7/2}\le m^{-1}\eta^{-3/2}$ for large $m$. The current identity in the distant-wall proof and Cauchy–Schwarz yield
\[
       \int_{D_b\cap\{s>\eta m^2/2\}}|U|^2\le C m^{-2}\eta^{-5}|H_F|
                                           \le C m\eta^{-5}.
\]
The last bound uses the already proved sixth-power area estimate. At $r>\eta m^2$ the forward sector lies in this active region since $H=o(m)$. The area of the part there with $|U|>m^{-1/4}$ is at most $C m^{3/2}\eta^{-5}$. For the rest integrate (3) with the polar area factor $m^3t\,dt\,du$. Since $H^2=C_0^2(\log m)^{7/8}$, the outer area is at most
\[
   C m^{3/2}\eta^{-5}+ C m^3 H^3 e^{-c(\log m)/H^2}
                     =O(m^3\eta^3).
\]

Finally apply the inner estimate of the distant-wall proof with $Q=4(m+1)$ and $R_*=\eta m^2$. Its inner cutoff costs $O(m^2)$, and the scattered mass plus gradient energy up to $2R_*$ costs $O(mR_*)$. The outer cutoff contribution to the current is bounded by $C\eta^{-1}$ times the bounded chamber area between $R_*$ and $2R_*$, using (1) to bound $|U|+|\nabla U|\le C\eta^{-1/2}$. It therefore costs $O(m^3\eta^2)$. The same Cauchy–Schwarz absorption gives $|H_F|=O(m^2+mR_*+m^3\eta^2)=O(m^3\eta)$. Area scaling and the chamber-volume lower bound give the claimed result. [Current identity](193-radial-current.md) · [Volume cost and comparison tree](../../finite_list_short.tex)
