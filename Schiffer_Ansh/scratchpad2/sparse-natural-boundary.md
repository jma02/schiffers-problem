# Circular and rough continuation boundaries with sparse large values

The tail in the [circular Smirnov theorem](hardy-natural-boundary.md) or the [rough continuation theorem](rough-continuation-boundary.md) can have maximum modulus growing arbitrarily fast along a sequence of radii. In both results it suffices to have
\[
 \liminf_{l\to\infty} l\,\big|\{\xi\in\mathbb S^1:N_\phi(\xi)>l\}\big|=0,
 \qquad
 N_\phi(\xi)=\sup_{\substack{z\in\mathbb D\\ |z-\xi|\le 3(1-|z|)}}
                           \log^+|\phi(z)|.                         \tag{1}
\]
Here \(\phi\) is the holomorphic tail after the exterior conformal change of variable, and \(|\cdot|\) on subsets of the circle denotes normalized length. All the other hypotheses of the respective theorems remain in force. In particular the prescribed wave and the competing sound-soft solid are arbitrary as there.

Every Smirnov tail satisfies (1) even with a limit. Indeed if \(\log^+|\phi|\le\mathcal P m\) for \(0\le m\in L^1\), the set where \(N_\phi>l\) is contained in the set where the Hardy–Littlewood maximal function of \((m-l/2)_+\) exceeds \(c l\). This follows by the doubled-arc Poisson estimate on each cone. The weak maximal inequality proves the claim. The examples below show that (1) permits much larger tails.

## Proof of the extension

Choose \(l_n\ge 2^n\) tending to infinity so that \(G_n=\{N_\phi>l_n\}\) has length \(o(1/l_n)\). Write
\[
        R(z)=1+\sup_{0\le r\le1}|\phi(rz)| .
\]
There are positive harmonic functions \(P_n\) on the disk such that
\[
       P_n\ge 1\text{ on }\{\log R\ge 2l_n\},
              \qquad P_n(z)=o(1/l_n)\text{ for each fixed }z .       \tag{2}
\]
For such a \(z\) some \(w=rz\) satisfies \(\log^+|\phi(w)|>l_n\). Every \(\xi\) with \(|\xi-z/|z||\le 1-|z|\) has \(|\xi-w|\le 2(1-|w|)\), hence belongs to \(G_n\). This arc has harmonic measure bounded below at \(z\) by an absolute constant. The case \(z=0\) cannot arise for large \(n\). Thus one may take \(P_n=C\mathcal P[1_{G_n}]\), increasing by \(l_n^{-2}\) if needed.

Compose (2) with either disk coordinate \(e^{-\alpha}\) or \(e^{-\beta}\) on the universal covering disk of a putative joint-zero curve, using the reflected version for the second. For the circular case these are \(e^{-A},e^{-B}\). The harmonic functions have summable means. Their angular limits tend to zero almost everywhere by integration and summability. At such an angle choose one index with limiting value less than \(1/2\). The corresponding radial supremum \(R\) remains bounded on each nontangential approach to the angle. The holomorphic coordinates of the continued total field and the chart have the angular limits required in the single-edge argument by the local Fatou theorem, exactly as in [§3 of the circular proof](hardy-natural-boundary.md). In the rough case the length majorant \(S\) of [§1 of that proof](rough-continuation-boundary.md) stays unchanged. Its composition has finite angular limits almost everywhere. The transport estimates in §2 there use the actual radial supremum \(M=R(e^{-\alpha})\) and the path length, so the same argument applies.

For the singular-measure step write \(h=\Re\alpha,\ j=\Re\beta\). In the scattered growth estimate use the size
\[
 D_0=2+|\alpha|+|\beta|+R(e^{-\alpha})+R^\#(e^{-\beta})
                   +S(\alpha)+S^\#(\beta),
\]
omitting the last two terms for a circular boundary. The estimate has right side \(C D_0^{C_1} e^{(h+j)/2}\) on the logarithmic scale when at least one height is sufficiently large. Use (2) for the two radial suprema. For each of the other four variable terms use the logarithm of the modulus of one plus the holomorphic variable or the holomorphic completion of the positive harmonic function. That logarithm has an \(L^2\) density and no singular part, as in [§4 of the circular proof](hardy-natural-boundary.md). Their Poisson truncations give, together with (2), a positive harmonic \(p_n\) satisfying
\[
      p_n\ge1\text{ on }\{\log D_0\ge4l_n\},\qquad
                p_n=o(1/l_n)\text{ at every fixed disk point}.
\]
Indeed at least one term exceeds \(e^{2l_n}\) on this set for large \(n\). In the two bounded subharmonic tests of that section take \(T_n=4l_n/(c_1\delta)\) for each fixed small \(\delta>0\). Only a sequence tending to infinity is needed since the tests bound the same fixed point and \(T_n p_n\to0\) there. They imply \(h=j\), excluding the nonprimary arcs of either type by continuation along a fixed radius.

Finally, in the buried-rival reduction the alternative in which the entire chart misses the competing solid makes almost every angular chart limit lie on its compact wall. Existence of finite angular limits follows from (1) and local Fatou. Free limits on a positive-measure set would force continuation as in either cited proof. Thus the boundary values of \(\log^+|\phi|\) are bounded by some constant \(C_0\). On the open set \(\{\log^+|\phi|<2l_n\}\) use
\[
                  [\log^+|\phi|-C_0-2l_n P_n]_+
\]
and paste by zero outside. This bounded subharmonic function has zero boundary values almost everywhere and must vanish. Letting \(n\to\infty\) at each fixed point proves \(\log^+|\phi|\le C_0\). The bounded conclusion in the respective proofs now applies.

## Examples outside bounded characteristic

Let \(F(r)\) be any finite positive target size for each \(0<r<1\). We construct \(\phi\) satisfying (1) and having a full natural boundary, with
\[
         \log|\phi(r_j)|\ge F(r_j),\qquad r_j\uparrow1 .
\]
We can also require \((1-r_j)\log|\phi(r_j)|\to\infty\), excluding every positive harmonic majorant of \(\log^+|\phi|\) by Harnack's inequality.

Fix a bounded holomorphic function \(b\) with the unit circle as a natural boundary, for example the [dyadic series in §7](every-outer-level-of-a-nowhere-analytic-solid.md). Set
\[
  g(z)=\sum_{j\ge1}\left(\frac{4\delta_j}{1+\delta_j-z}\right)^{p_j},
                 \qquad \phi(z)=e^{g(z)}+b(z).
\]
Choose \(L_j=2^j+2\sum_{i<j}4^{p_i}+2\log(2+\|b\|_\infty)+4\). At stage \(j\) choose \(0<\delta_j<2^{-j}/L_j\), also less than half the previous value, then an integer \(p_j\ge j\) so large that \(2^{p_j}\ge F(1-\delta_j)+j/\delta_j+2\log(2+\|b\|_\infty)+2\). The series converges locally uniformly on the disk and through every circle point other than 1, because the ratios tend uniformly to zero on the corresponding compact neighborhoods. Thus \(b\) forces the full natural boundary. At \(r_j=1-\delta_j\) all terms of \(g\) are positive and its \(j\)-th term equals \(2^{p_j}\), giving the growth claimed.

If \(|1-\xi|\ge32\delta_j\) and \(|z-\xi|\le3(1-|z|)\), then \(|1-z|\ge |1-\xi|/4\) and \(|1+\delta_i-z|\ge |1-z|\). Every term with \(i\ge j\) has modulus at most \(2^{-p_i}\), while each earlier term is bounded by \(4^{p_i}\). Hence \(N_\phi(\xi)\le L_j\) outside an arc of length \(O(\delta_j)\), giving (1). A true exterior map is obtained by using \(t+\epsilon\phi(1/t)\) on and outside any fixed radius greater than one, with \(\epsilon\ne0\) small enough for exterior regularity and univalence by the bounded difference quotient on this region.

Condition (1) still leaves open tails with a persistent concentration of logarithmic size. In particular a reciprocal singular inner factor can have level sets of order \(1/l\).
