# Five point receivers separate a countable template library under all translations

Fix \(n\ge2,\ k>0,\ d\in S^{n-1}\). Let \(\{F_\ell\}\) be any finite or countable family of nonzero complex, real-analytic receiver columns on \(S^{n-1}\). Suppose distinct columns remain distinct after multiplying one by any physical translation phase \(\chi_a(\omega)=\exp(ik(d-\omega)\cdot a)\). In any prescribed nonempty open receiver aperture there exist **five common ordinary point receivers** such that, for every pair of different library members,
\[
 \inf_{a,b\in\mathbb R^n}
   \Big(\sum_{j=1}^5
    |\chi_a(\omega_j)F_\ell(\omega_j)-\chi_b(\omega_j)F_h(\omega_j)|^2\Big)^{1/2}
       >0 .
\]
For a finite library the smallest such margin over all pairs is positive. In a countable library a pair can have its own margin. All five sites can be taken distinct, with every base value nonzero. The number five is an upper bound.

For a finite or countable prescribed library of pairwise nontranslate sound-soft shapes, any positive frequency admits an identifying individual incidence of this kind in **any specified open subarc of any specified great circle**, in every dimension. Indeed each pair has only finitely many exceptional directions on the circle. Remove the countable union and choose one of the remaining directions; translating the true template multiplies its whole column by the known form of phase and creates no additional exceptional directions. This is deterministic. The construction here then reduces the complete receiver column to five samples for distinguishing the intrinsic shapes. [Great-circle theorem for translated templates](https://github.com/jma02/schiffers-problem/blob/main/scratchpad/translated-columns-on-algebraic-curves.md)

## A family of five receiver sites

Choose three different directions \(p_1,p_2,p_5\) in the aperture, the first two nonparallel, in pairwise disjoint small spherical neighborhoods. For a sufficiently large positive integer \(M>1\), write \(m=(M,M,-M,-M,1)\) and impose
\[
                 \sum_{j=1}^5 m_j\omega_j=d.                     \tag{1}
\]
The map \((p,q)\mapsto p+q\) from two sphere factors has surjective derivative at a nonparallel pair, since \(p^\perp+q^\perp=\mathbb R^n\). It therefore has a local analytic section near \(p_1+p_2\) taking values near \((p_1,p_2)\). With \((\omega_1,\omega_2,\omega_5)=(p_1,p_2,p_5)\), use that section at \(p_1+p_2+(p_5-d)/M\) to obtain \(\omega_3,\omega_4\). Take a small connected regular analytic chart \(V\) of the full constraint manifold about the resulting configuration, keeping both pairs \((\omega_1,\omega_2),(\omega_3,\omega_4)\) nonparallel and in their chosen neighborhoods.

The first, second and fifth sites may vary independently near any configuration of \(V\), with the third and fourth compensating; the reverse exchange of the pairs also holds. In particular each individual site projection is a submersion. By shrinking to an open subchart, all five may be taken distinct. The only possible coincidences in the chosen neighborhoods are \(1=3\) and \(2=4\). If \(1=3\) identically on a chart, then fixing \(1,2\) and varying \(5\) would give \(|\omega_2+(\omega_5-d)/M|=1\) on a spherical patch. Two spheres coinciding on that patch would have equal radius, contrary to \(M>1\). The other coincidence is identical with the roles exchanged.

For \(F_j=F(\omega_j)\), compute the ordinary real intensity \(|F_5|^2\) and the one complex product
\[
                  P(F)=F_1^MF_2^M\overline{F_3}^{\,M}
                                     \overline{F_4}^{\,M}F_5.     \tag{2}
\]
Both are invariant under any translation because \(\sum m_j=1\) and (1) gives \(\sum m_j(d-\omega_j)=0\). The degree may depend on the aperture and the incidence. Each homogeneous measurement is computed from the same five complex readings.

## Why the invariants detect every inequivalent pair

Suppose a pair \(F,G\) has identical values of both invariants everywhere on \(V\). The fifth-site projection is open, so \(|F|=|G|\) on the entire sphere by real analyticity. Some configuration in \(V\) has \(F,G\ne0\) at all five sites: each site's zero set has empty interior by the submersion and the nonzero-column assumption. Work locally about such a configuration, write \(q=F/G\), and let \(h_\omega=(1/i)dq_\omega/q(\omega)\), a real linear functional on the receiver tangent space. The unit modulus of \(q\) and (2) give \(\prod q(\omega_j)^{m_j}=1\). Differentiating on the constraint manifold gives
\[
         \sum_j m_jh_{\omega_j}(\xi_j)=0
         \quad\text{whenever }\xi_j\perp\omega_j,\quad
               \sum_j m_j\xi_j=0 .
\]
The map from the five tangent spaces to \(\sum_j m_j\xi_j\) is surjective. Consequently this last linear functional factors through a unique real covector \(b\) on \(\mathbb R^n\), and \(h_{\omega_j}=b|_{\omega_j^\perp}\) for all five indices. Just the first two restrictions determine \(b\) uniquely, since their tangent spaces span \(\mathbb R^n\).

Fix sites 1 and 2 and vary site 5 in a small whole spherical patch. Adjust sites 3 and 4 by the local section, remaining in the zero-free chart. The covector \(b\) stays fixed, giving \(q(\omega)=\alpha\exp(i b\cdot\omega)\) on this fifth-site patch and \(|\alpha|=1\). Real-analytic continuation of the undivided equation \(F=\alpha e^{ib\cdot\omega}G\) makes it global, including at zeros. Substituting at the initial nonzero configuration gives \(1=\alpha e^{ib\cdot d}\). Therefore \(F=\chi_{-b/k}G\), which is precisely the excluded translation equivalence.

For each inequivalent pair the squared difference of intensities plus the squared absolute difference of products is a nonidentically zero real-analytic function on the one common connected parameter chart. Its zero set is closed with empty interior. There are only countably many pairs and countably many individual receiver nonvanishing requirements. The Baire category theorem gives one configuration avoiding every such zero set. Every translated five-vector of a given column has the same two invariant values; its orbit closure is compact in the product of five circles of fixed radii. For different members their orbit closures have different invariant values and are disjoint compact sets, so have positive Euclidean distance.

**What worked.** Two nonparallel tangent spaces determine the ambient translation phase locally. The unequal total multiplicity in (1) also tests its constant phase. This distinguishes columns even when their receiver magnitudes agree everywhere. The correct template can thus be stable under noise with unbounded unknown translations.

## Position and the sampled margin

The absolute position of a given library member has a different limitation under any finite collection of ordinary readings. For any nonzero vector \(v\), the phases of the displacements \(a=hv,\ h\in\mathbb N\), have a sequence of arbitrarily late recurrences to the identity in the compact coordinate torus. For example, take a convergent subsequence and subtract two subsequence indices with gaps going to infinity. Hence no finite bank gives a uniform positive distance between same-template translations with \(|a|\) arbitrarily large. This recurrence is consistent with exact position identification.

If exact position is wanted along with the positive inter-template margin, add at most \(n\) ordinary receivers. Start with any one of the five nonzero sites different from \(d\); choose \(n-1\) further sites so their \(k(d-\omega)\) together form a real basis, avoiding all library zeros. Any shift which makes these \(n\) phases identical lies in the corresponding full lattice. For each nonzero lattice member, the directions where its phase is one form a closed set with empty interior. One further receiver in the aperture avoids all these and all column zeros. The resulting \(n+1\) phase readings identify every position once the intrinsic member has been recovered. [Translation phase unwrapping](../scratchpad/algebraic-receiver-unwrapping-translations.md)

**Where the experiment stops.** No uniform margin over different pairs follows for an infinite library accumulating in response. A finite receiver bank cannot give uniform error control for spatial recovery over all translations. The common-chart argument chooses receiver sites by existence and supplies no explicit noise threshold or minimum value of \(M\) for a user-specified library.
