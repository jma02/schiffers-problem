# Polynomial growth of the two logarithms at a proper annular end

Let \(f\) be a finite Laurent exterior map of negative degree \(p\ge2\). Use the simultaneous zeros of the continued native total for one traveling incident plane and its reflected conjugate, as in [the meromorphic puncture theorem](meromorphic-punctures.md). Suppose \(w,v\) are holomorphic and nonzero in \(r_0<|z|<1\), the zero identities hold on their continued log lifts, and
\[
       |\log |w(z)||+|\log |v(z)||\longrightarrow\infty
                          \quad (|z|\to1).
       \tag{1}
\]
Then for some finite \(A,C\),
\[
             |\log w(z)|+|\log v(z)|
                        \le C(1-|z|)^{-A}                       \tag{2}
\]
near the outer end, with the actual determinations over any one fixed full turn of \(z\). The constants may depend on that turn. An annular end at a positive inner radius is equivalent by inversion.

Write
\[
    g=\log w=a\log z+G(z),\qquad
    h=\log v=b\log z+J(z),
\]
with \(a,b\) integral and \(G,J\) holomorphic and single valued on the annulus. Take
\[
         u(x)=\log\max_{|z|=e^x}\max(|G(z)|,|J(z)|),
                  \qquad \lambda(x)=u'_+(x).
\]
This is convex by three circles. On each fixed bounded interval of unwrapped arguments the removed terms are bounded near the outer end. Thus failure of (2) implies \(u(x)\to\infty\) as \(x\uparrow0\) and there exist \(y_j\uparrow0\) with
\[
                      \lambda(y_j)|y_j|\to\infty.
\]
Indeed a bound on this product would integrate to \(u(x)\le C+A\log(1/|x|)\), which implies (2).

## Choosing a scale before the finite boundary

There are \(x_j\in[y_j,y_j/2]\) with \(\lambda_j=\lambda(x_j)\) such that
\[
    \lambda_j|x_j|\to\infty,\qquad
    \frac{\lambda(x_j+s/\lambda_j)}{\lambda_j}\to1
                      \quad\text{uniformly on bounded real \(s\)-sets}.
 \tag{3}
\]
For fixed \(L>0,\epsilon>0\) partition the values of \(\lambda\) after \(y_j\) into geometric bands with successive endpoints \(m(1+\epsilon)^l\), \(m=\lambda(y_j)\), \(l\ge0\). Each preimage is an interval or empty, by monotonicity. From each nonempty interval discard strips of length \(L/(m(1+\epsilon)^l)\) at its two ends, including any singleton. The total discarded length is \(O_{L,\epsilon}(1/m)=o(|y_j|)\). Every remaining \(x_j\in[y_j,y_j/2]\) stays in the same band under all shifts \(s/\lambda_j\), \(|s|\le L\). Increasing \(L\) and decreasing \(\epsilon\) by a diagonal choice gives (3), including the first condition by \(\lambda_j\ge m\).

Consequently \(u(x_j+s/\lambda_j)=u(x_j)+s+o(1)\) on compact real intervals. Choose maximizing \(z_j\) on the corresponding circles, exchange the names if needed and pass to a subsequence so \(G\) attains this maximum. Put \(T_j=e^{u(x_j)}\). On
\[
                          z=z_j e^{\zeta/\lambda_j}
\]
every fixed \(\zeta\)-disk is available by (3), and \(|z|\to1\) uniformly there. Normal limits of \((G,J)/T_j\) are bounded componentwise by \(e^{\Re\zeta}\) on the whole plane. Multiplication by \(e^{-\zeta}\) and Liouville, then restoration of the bounded logarithmic terms on the lifted disks, give
\[
           (g,h)/T_j\longrightarrow
            (e^{i\theta+\zeta},\,c e^{i\theta+\zeta}),\qquad |c|\le1 .
\]
Choose the starting \(\arg z_j\) on the fixed full turn. The same continued identities hold over the disks, including when they cross the seam of that turn.

## Contradiction

These are precisely the local data from (3) onward in [the puncture proof, §§2–3](meromorphic-punctures.md). For clarity, no arguments past the annular boundary are needed. The local \(g\)-coordinate covers disks of radius a fixed multiple of \(T_j\) about every selected phase, with \(dh/dg\to c\). The dominant exterior test, comparable exterior test and small-companion test there leave only \(c=-1\). Choose the purely imaginary limiting phase, adjust \(g\) by \(o(T_j)\) to a point \(g_j^*\) with \(\Re g_j^*=0\), and put \(D_j=\Re h(g_j^*)\). The properness condition (1) gives \(|D_j|\to\infty\), while \(D_j=o(T_j)\). The shifts \(g=g_j^*-\epsilon D_j+s\), \(0<\epsilon<1/(2p)\), with bounded complex \(s\) therefore stay in those same disks. Section 3 of that proof excludes these shifted disks with **arbitrary** turn counts by comparing the bounded determinations with the measured jump and applying its angular smallness test. This is the contradiction proving (2).

In the variable \(t=\log(1/(1-|z|))\), the two unwrapped arguments on a fixed turn are thus \(O(e^{At})\). In particular the log of one plus their absolute sum is \(O(1+t)\). No injection hypothesis enters this growth estimate.
