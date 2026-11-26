# Material volume raises the spectral threshold for a second one-wave candidate

Fix one traveling incident plane wave at wavenumber \(k>0\) in dimension \(n\ge2\) and an attainable full complex sound-soft far field. Let \(L\) count all matching nonempty bounded \(C^2\) solids with connected exterior. Choose a bounded connected open enclosure \(\Omega\) containing their material and all their bounded nonzero chambers. Suppose the data give a lower bound \(h>0\) for the material volume of every matching solid in \(\Omega\). A [finite search over measured chambers](separating-continuation-sheets-by-material-volume.md) gives such a bound for each exact datum. The bound may concern material in different locations for different candidates.

For an integer \(s\ge1\), let \(\mu=\lambda_{3s}(\Omega)\) with eigenvalues counted with multiplicity, let \(E\) be the real Dirichlet eigenspace at \(\mu\), and let \(\mu_+\) be the next **distinct** eigenvalue. Define the least possible eigenfunction mass on volume \(h\) by
\[
 \beta_E(h)=
 \min_{\substack{\phi\in E\\\|\phi\|_{L^2(\Omega)}=1}}
 \inf_{\substack{S\subset\Omega\ {\rm measurable}\\ |S|\ge h}}
           \int_S |\phi|^2 .
\]
Then
\[
 L>2^{s-1}
 \quad\Longrightarrow\quad
 k^2>\mu+(\mu_+-\mu)\,\beta_E(h),\qquad \beta_E(h)>0 .
 \tag{1}
\]
In particular, at \(s=1\) an experiment satisfying the reverse weak inequality has exactly one candidate. The test uses the measured column and the ordinary Dirichlet modes of the enclosure. It applies to intersecting and disconnected candidates and needs no verified member of the list. At higher \(s\) the same test gives \(L\le 2^{s-1}\).

## The mass lost on one candidate's material

If \(L>2^{s-1}\), a binary comparison of \(2^{s-1}+1\) candidates has a path with at least \(s\) edges. One matching solid \(K\) carries \(s\) distinct bounded nonzero chambers of its own field. In each chamber the two real quadratures are independent Dirichlet eigenfunctions at \(k^2\). Independence follows by continuation to the traveling wave at infinity. The connected chamber has a simple ground state with strictly lower energy. Zero-extend these three modes from each of the \(s\) chambers. Their span in \(H^1_0(\Omega)\) has dimension \(3s\), has Rayleigh quotients at most \(k^2\), and vanishes on \(K\). The zero Dirichlet condition for the quadratures at a possibly nonsmooth chamber frontier follows by truncating their positive and negative parts at small positive levels. [Comparison paths carried by one candidate](one-candidate-carries-a-finite-list-path.md)

There are fewer than \(3s\) enclosure modes strictly below \(\mu\). Choose a unit vector \(v\) in the trial space orthogonal in \(L^2(\Omega)\) to all of them. If \(P_E\) is the orthogonal projection onto \(E\), then
\[
 \|P_E v\|_2^2
 =\sup_{\phi\in E,\ \|\phi\|_2=1}|\langle v,\phi\rangle|^2
 \le \sup_{\phi\in E,\ \|\phi\|_2=1}\int_{\Omega\setminus K}|\phi|^2
 \le 1-\beta_E(h).
\]
The remaining squared norm costs energy at least \(\mu_+\) per unit of mass. Consequently
\[
 k^2\ge\|\nabla v\|_2^2
 \ge \mu+(\mu_+-\mu)(1-\|P_Ev\|_2^2)
 \ge \mu+(\mu_+-\mu)\beta_E(h).
\]
Equality throughout would place \(v\) in the sum of the eigenspaces at \(\mu\) and \(\mu_+\). Such a function is real analytic on connected \(\Omega\). Vanishing on the open material of \(K\) forces it to vanish identically, contrary to its normalization. This gives strictness in (1).

For each unit \(\phi\in E\), its interior zero set has volume zero. Choose \(\delta>0\) with \(|\{|\phi|^2<\delta\}|<h/2\). Every allowed set \(S\) then captures at least \(\delta h/2\) of its mass. The infimum over sets varies continuously with \(\phi\), since its change is bounded by \(\||\phi|^2-|\psi|^2\|_1\). Compactness of the unit sphere in \(E\) gives \(\beta_E(h)>0\). To evaluate the inner infimum, integrate the smallest \(h\) units of volume in the distribution of \(|\phi|^2\), taking a portion of the last level set if needed. The outer minimization is finite dimensional.

## Using the location of measured reserves

Suppose \(G\subset\Omega\) is a known region missing all charged chambers, for example part of the unbounded nonzero chamber. Suppose \(R\subset\Omega\setminus G\) contains at least volume \(h\) of each candidate's material. The proof of (1) applies with
\[
 \min_{\phi\in E,\ \|\phi\|_2=1}
 \left(\int_G |\phi|^2+
  \inf_{S\subset R,\ |S|\ge h}\int_S|\phi|^2\right)
\]
in place of \(\beta_E(h)\), because the same trial function vanishes on both sets. Several disjoint regions with separate volume bounds can be used in the same minimum. If continuation identifies a finite family of allowable material-cell selections, one may minimize the mass over these selections directly. [Measured volume and cell selections](separating-continuation-sheets-by-material-volume.md)

For a verified filled component \(B\), consider a nonempty matching local replacement \(K\Subset B\), with all other components fixed. Its shell in \(B\) supplies the three trials above even if the rest of the configuration is large. Indeed an inner fluid point of nonzero field belongs to a bounded nonzero chamber inside \(B\), since the native field vanishes on the outer wall. With \(\Omega=B\), \(s=1\), and a reserve \(|K|\ge h\) **inside this component**, (1)'s strict energy inequality follows for this single rival. Material in a fixed component outside \(B\) supplies no such reserve. For an isolated filled \(B\) every strictly buried rival has all its material inside \(B\), so a whole-solid reserve suffices. The estimate covers the exceptional incident direction where one measured real quadrature extends to a full \(\lambda_3(B)\)-eigenfunction. [Measured restriction and the exceptional direction](inner-collar-mode-test-for-a-hidden-filling.md)

A uniform reserve over varying experiments gives a uniform increase in the threshold for a fixed enclosure. The exact chamber search produces a reserve for each individual datum and does not supply this uniformity. In particular, for a sequence of matches with \(k_j^2\to\mu\) and paths of depth at least \(s\), the material volumes of their chosen carriers tend to zero. Otherwise a subsequence would satisfy (1) with a common positive \(h\).

## Why a nodal screen can retain the threshold

In the preceding sequence choose the unit witnesses \(v_j\) orthogonal to the lower enclosure modes. Their spectral expansions give
\[
 \sum_{\lambda>\mu}(\lambda-\mu)\|P_\lambda v_j\|_2^2
      \le k_j^2-\mu .
\]
Thus after extraction they converge strongly in \(H^1_0(\Omega)\) to a unit \(\phi\in E\). The carrier materials lose relative Sobolev capacity on each compact subset of \(\{\phi\ne0\}\cap\Omega\). Indeed on a neighborhood of such a compact \(|\phi|\ge\delta>0\), and a localized \(|v_j-\phi|/\delta\) is at least one quasi-everywhere on the compact portion of material and tends to zero in \(H^1_0\). For strictly buried rivals the three measured trials can be used instead. At the exceptional direction their limiting unit mode must be the extending quadrature up to normalization and sign, by the measured restriction cited above.

A screen of positive capacity can retain the ordinary enclosure threshold even under approximation by smooth solids. To see this when \(\lambda_2(\Omega)<\mu=\lambda_3(\Omega)\), choose a small closed disk \(\Sigma\) in a regular interior nodal hypersurface of a real \(\mu\)-eigenfunction \(\phi\), using a smooth local chart. Such a regular patch exists for a sign-changing eigenfunction. Choose the disk small enough that two independent strictly lower trials survive off a ball containing it. This is possible because a point has zero \(H^1\) capacity in dimension at least two, so smooth lower-mode approximants can be cut off near that point with arbitrarily small \(H^1\) cost. The mode \(\phi\) itself belongs to \(H^1_0(\Omega\setminus\Sigma)\) by its zero trace there. Its shifted form pairing with each lower trial is zero by the full eigenfunction equation. Domain monotonicity and this three-dimensional trial space give
\[
                       \lambda_3(\Omega\setminus\Sigma)=\mu .
\]
In the chart, take nested closed ellipsoids flattening onto \(\Sigma\). Their images are smooth solids of positive volume containing the fixed patch, which has positive capacity by the trace inequality. The third eigenvalues of the perforated domains decrease to \(\mu\), since every compactly supported smooth test away from \(\Sigma\) is admissible eventually. This proves that a lower bound on capacity alone cannot raise the third eigenvalue uniformly.

The second eigenvalue imposes a further condition on any physical screen limit. Suppose \(\lambda_2(B)<\mu=\lambda_3(B)<\lambda_4(B)\) and a strictly buried rival matches at \(\mu\le k^2<\lambda_4(B)\). The two physical phases are independent eigenfunctions at \(k^2\) on the **whole shell** \(B\setminus K\). At least one connected fluid component has a strictly lower ground state, since the two phases are independent there by continuation in the physical exterior. As \(\lambda_4(B\setminus K)\ge\lambda_4(B)>k^2\), counting with multiplicity gives
\[
          \lambda_2(B\setminus K)=\lambda_3(B\setminus K)=k^2 .
\]
In particular the small screens just constructed keep two lower trials and cannot realize these physical matches.

More precisely, fix a ball \(Q\) containing \(\bar B\). There exist a compact \(L_0\Subset B\) and \(c>0\) depending only on \(B,Q\) such that every such rival satisfies \({\rm cap}_Q(K\cap L_0)\ge c\). Choose smooth compactly supported approximants to the first two modes of \(B\) whose span still has maximum Rayleigh quotient strictly below \(\mu\). Put their supports in \(L_0\). If the indicated capacity were arbitrarily small, we could take cutoffs \(0\le\theta\le1\) equal to one quasi-everywhere on \(K\cap L_0\) with arbitrarily small \(H^1_0(Q)\) norm. Multiplying the two fixed smooth trials by \(1-\theta\) gives admissible shell trials with arbitrarily small \(H^1\) changes. Their two-dimensional span would still lie strictly below \(\mu\), contradicting the shell's second eigenvalue. Along an endpoint sequence, for every neighborhood \(O\) of \(L_0\cap\{\phi=0\}\) the capacity of \(K_j\cap(L_0\setminus O)\) tends to zero by the strong convergence above. Subadditivity gives \(\liminf_j{\rm cap}_Q(K_j\cap L_0\cap O)\ge c\). Thus a match would have to raise the shell's second eigenvalue by at least \(\mu-\lambda_2(B)\), with positive capacity persisting near the interior nodal set despite vanishing material volume. Existence of such a sequence for the complete measured wave remains open.
