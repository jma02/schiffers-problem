# When a measured interval of zero pressure accounts for the entire scattered wave

Consider a fixed smooth planar host \(W\), with \(\lambda_2(W)<\mu=\lambda_3(W)<\lambda_4(W)\). Suppose strictly buried smooth obstacles match its traveling-wave column along a sequence \((k_j,d_j)\to(\sqrt\mu,d)\). Consider the case where the entire limiting real phase \(f\) has two nodal cells. The other limiting real phase \(b\) has a common trace \(g\) on their regular interior interface \(S\). This trace is determined by continuation from a visible cell. At least one interval of \(S\) of positive length has \(g=0\) almost everywhere, even if the number of solid components diverges. [Threshold and physical phases](92-first-pair.md) · [One component and the compulsory interval](125-tracks.md)

Choose a nonempty finite union \(I\) of disjoint closed subarcs of \(S\), compactly contained in \(W\), on which \(g=0\) almost everywhere. Write \(\Omega=W\setminus I\), and take the Dirichlet Laplacian on \(H^1_0(\Omega)\). Any accumulating sequence as above requires
\[
                 \lambda_2(\Omega)\le\lambda_3(\Omega)=\mu.
\]
If **\(\lambda_2(\Omega)=\mu\)**, the outgoing field for the sound-soft screen \(I\) alone must reproduce the host's full complex far field at \((\sqrt\mu,d)\). In particular the conormal jump of the companion, including its strength, must be supported on \(I\). One direct scattering calculation on the specified arcs tests this conclusion. This applies to limits with arbitrarily many small components and a possible hidden nodal cell.

There is a strict version. If even one open interval of zero trace remains outside \(I\), then
\[
                         \lambda_2(W\setminus I)<\mu .
\]
Thus reaching \(\mu\) while a chosen arc can still be lengthened through observed zero pressure excludes such accumulation. At equality the maximal open zero intervals recover exactly the interiors of the specified slits. Every zero in a complementary interval is a simple sign change. This test uses the filled host and the measured trace.

## Why the other material loses its influence at equality

The limiting passive Dirichlet form in \(W\) is the ordinary energy plus a nonnegative capacitary penalty, possibly including hard constraints. Its eigenspace at \(\mu\) contains \(f,b\). Both fields vanish quasi-everywhere on \(I\). On the interior of a smooth zero-trace segment this follows by the Sobolev trace theorem applied on both sides, and the finitely many endpoints have zero planar capacity. Impose the further condition of vanishing on \(I\) in the passive form, obtaining a form \(A\). Both physical fields remain eigenfunctions of \(A\), since its tests are also tests of the original form. The energy of \(A\) dominates the ordinary Dirichlet energy on \(\Omega\), and its domain is contained in \(H^1_0(\Omega)\). [Passive form and lower-mode argument](105-local-wall.md)

The first eigenvalue of \(A\) is strictly below \(\mu\). Otherwise, on a visible cell choose \(c\) strictly between two values of \(b/f\). The field \(b-cf\) would be a ground state changing sign in that cell. Its positive part would also attain the ground energy, by the positive and negative energy decomposition, and solve free Helmholtz throughout the cell. Its vanishing on an open subset and positivity elsewhere there contradict continuation. Independence on the visible cell follows by continuation to the exterior traveling wave. Also \(\lambda_4(A)\ge\lambda_4(W)>\mu\). Thus \(A\) has one lower mode and exactly the two independent modes \(f,b\) at \(\mu\). By ordering the three forms on \(W,\Omega,\operatorname{dom} A\), we get \(\lambda_3(\Omega)=\mu\).

Now suppose \(\lambda_2(\Omega)=\mu\). Let \(L\) be the three-dimensional span of the lowest modes of \(A\). The domain \(\Omega\) is connected since removing finitely many disjoint compact interior arcs leaves paths around their ends. Its normalized ground state \(\psi_1\) is simple and positive. For \(v\in L\) perpendicular to \(\psi_1\),
\[
     \mu\|v\|_2^2\ \le\ \int_{\Omega}|\nabla v|^2
                      \ \le\ A[v]\ \le\ \mu\|v\|_2^2.
\]
On the left equality requires an ordinary \(\mu\)-eigenfunction on \(\Omega\). On the right equality eliminates the lower \(A\)-mode in \(v\). The intersection has dimension at least two, so it is exactly \(\operatorname{span}\{f,b\}\). In particular \(b\) solves free Helmholtz on all of \(W\setminus I\).

Glue \(b\) to its measured exterior phase across the outer wall. The physical continuation strips already give free transmission across every regular outer point of \(f\). The remaining outer points are finite, since \(f\) is a nonzero entire planar Helmholtz field, its critical nodal points are isolated, and the wall is compact. The glued field is locally \(H^1\). Its residual off \(I\) belongs locally to \(H^{-1}\) and cannot charge a point, so it is free through the remaining wall points as well. Together with the entire \(f\) it gives the prescribed plane plus an outgoing scattered field, with zero trace on \(I\). The screen solution is unique by the outgoing flux identity, Rellich's lemma and connectedness of \(\mathbb R^2\setminus I\). Thus a previously undetermined multiple of the ground mode of a hidden cell is fixed as well.

For the strict version, each nonzero linear combination of \(f,b\) is a second Dirichlet eigenfunction on the connected \(\Omega\) and has exactly two sign domains. Indeed it changes sign by ground-state orthogonality. If it had three sign domains, combine two nodal restrictions to be perpendicular to the ground state. This would again attain the second Rayleigh quotient, yet vanish on the third open sign domain, contrary to unique continuation. Such a planar eigenfunction cannot have an interior critical zero. Its local leading harmonic would have at least four alternating sign sectors. The two sign domains would have to supply disjoint paths joining alternating sectors. Choose four short accesses to the zero and then a disk small enough to miss the two compact paths joining points on those accesses. The truncated accesses and paths would connect alternating boundary points in the exterior of the disk, violating planar separation.

Now \(b\) is analytic off \(I\). At a zero of \(g\) on \(S\setminus I\) with zero tangential derivative, \(\nabla b\) would be proportional to the nonzero \(\nabla f\). Some \(b-cf\) would have an interior critical zero there. Thus every zero off the slit is simple, proving the strict version. In particular each tip borders a nonzero free trace. Opening a tip by a square root and applying the same two-sign-domain property gives a leading one-sided power \(1/2\) or \(3/2\) for that trace, as in the [hard-slit tip calculation](119-measured-slit.md). Spectral equality supplies its hypotheses even with unbounded component count.

## A quantitative test before the second eigenvalue reaches the threshold

Suppose \(\lambda_2(\Omega)<\mu=\lambda_3(\Omega)\). Let \(\psi_2\) be the normalized second eigenfunction of \(\Omega\), and put \(E=\mu\|b\|_2^2-\|\nabla b\|_2^2\ge0\). Subtract a combination of \(|f|,f\) from \(b\) to obtain \(w\perp\psi_1,f\). This is unique since \(f\perp\psi_1\) and \((|f|,\psi_1)>0\). Its shifted energy is still \(-E\). Indeed \(|f|\) has zero shifted energy and the source of \(b\) is supported on \(\overline S\), where \(|f|\) vanishes quasi-everywhere. The hidden-cell ambiguity changes \(b\) by an element of \(\operatorname{span}\{f,|f|\}\), so \(w,E\) are independent of it. [Source and energy identity on the filled host](97-interface-source.md)

Take a ball \(P\) in a measured interior collar contained in one cell, with measured companion \(b_P\). Ordered spectral expansion on \(\Omega\) gives
\[
 \begin{split}
  (\mu-\lambda_2(\Omega))|(w,\psi_2)|^2
   &= E+\sum_{j\ge4}(\lambda_j(\Omega)-\mu)|(w,\psi_j)|^2\\
   &\ge E+(\lambda_4(\Omega)-\mu)
       \operatorname{dist}_{L^2(P)}
        \bigl(b_P,\operatorname{span}\{f,\psi_2\}|_P\bigr)^2 .
 \end{split}
\]
The distance is strictly positive. In a hypothetical representation on \(P\), applying \(-\Delta-\mu\) kills \(b_P,f\) and forces the coefficient of \(\psi_2\) to be zero. Proportionality to \(f\) on \(P\) contradicts the exterior phases. This estimates the spectral room the specified slit must leave for the second mode. If all such tests pass below saturation, the remaining material can still affect the companion. Even exact agreement with a limiting hard screen would leave the existence of matching smooth solids undecided.
