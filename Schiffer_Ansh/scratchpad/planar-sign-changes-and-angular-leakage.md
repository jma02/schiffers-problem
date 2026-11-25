# Planar sign changes bound the directivity of a circular residue

The three-dimensional alternating-aperture construction uses a growing ratio between the value in one plane direction and the angular energy norm of a circular-ring radiation profile. The analogous ratio for planar sources has an obstruction independent of geometry and frequency for a given source sign count (the constants depend on frequency and the reporting circle).

## 1. A fixed-index real eigenfunction

Let $G=B_b\setminus K$ be a connected planar fluid domain with a free annular collar inside its outer reporting circle. A real Dirichlet eigenfunction of $G$ with eigenvalue at an index $j$ has at most $2(j-1)$ strict sign changes in its outer conormal around that circle (one may conservatively take $j$ to be the highest index of its eigenspace). Inside the fixed free collar the conormal is real analytic and nonzero as a function, by analytic boundary regularity on the circle and Cauchy uniqueness. Choose $2p$ cyclically alternating positions with positive and negative conormals. At each point the eigenfunction has the corresponding fixed sign on a sufficiently short adjacent inward normal segment, up to the one global sign convention.

Group these terminals by connected nodal domain. Their partition is noncrossing: curves connecting two terminals of one block inside its open nodal domain, with their tiny adjacent segments ending at the circle, preclude interlacing connections in another block by the Jordan separating-arc theorem in the disk. Hidden holes in $G$ cannot undo this separation. Draw a noncrossing chord forest connecting the terminals in each block along their cyclic order, with one chord omitted in each cyclic block. Since successive boundary vertices have opposite colors, all the drawn edges are interior diagonals between like-colored vertices. If $q$ is the number of blocks, the resulting partition of the polygon has $1+2p-q$ faces. Each face uses a positive even number of original boundary edges: those edges flip sign, diagonal edges preserve sign, and a face entirely of diagonals would give a cycle in the forest. Thus the $2p$ original boundary edges give $2p\ge2(1+2p-q)$, or $q\ge p+1$. Courant's nodal domain bound gives $q\le j$. This conclusion concerns one real eigenfunction, including every real linear combination within a single eigenspace.

## 2. Fourier moments from a sign count on the circle

Let $\mu$ be a finite real measure on the unit circle whose sign alternates only at $2p\le N$ specified cyclic locations (point masses at the interfaces are harmless). Includes a smooth density with this many sign changes. Write
\[
 M_N=\max_{|h|\le N}\left|\int z^h\,d\mu(z)\right|.
\]
For fixed $N$ there is a geometry-independent estimate
\[
 \left|\int z^m\,d\mu\right|\le C_N(1+|m|)^N M_N,\qquad m\in\mathbb Z .
\]
In case of constant sign, the zero moment already controls all moments. Otherwise form $P(z)=\prod_{j=1}^{2p}(z-z_j)$ using the alternating sites. On the unit circle $z^{-p}P(z)$ is a constant complex phase times a real trigonometric product with exactly these changes. Hence $\int|P|\,d|\mu|\le2^{2p} M_N$ by expansion of $P$; atoms at a zero contribute zero here. For $m\ge2p$ divide $z^m=P Q_m+R_m$, with $\deg R_m<2p$. Expanding $\prod(1-z_j/w)^{-1}$ at infinity, the quotient coefficients are complete homogeneous symmetric polynomials of $2p$ numbers of modulus one. The coefficient with total degree $s$ is at most $\binom{s+2p-1}{2p-1}$ in modulus. Its sum through $m-2p$ is $O_N((1+m)^N)$, regardless of the locations or their separation. Thus $\|Q_m\|_\infty$ and the sum of absolute coefficients of $R_m$ (use $R_m=z^m-PQ_m$) are each bounded by the same polynomial times a fixed constant. Integrate the division identity and use the estimate for $|P|\,d|\mu|$. Reality handles negative $m$. In particular $M_N=0$ forces $\mu=0$.

For a circle of radius $b$, let $\mathcal R_{k,b}\mu$ denote the outgoing far amplitude of prescribed circular Dirichlet data $\mu$. Its $m$-th Fourier coefficient is a fixed nonzero normalization times $(-i)^{|m|}\widehat\mu(m)/H_{|m|}^{(1)}(kb)$. Each multiplier is nonzero. The high-order multipliers decay faster than any negative power for fixed $k,b$, while the first $2N+1$ modes bound $M_N$ by a constant times the far $L^2$ norm. For every $s\ge0$ one obtains
\[
 \|\mathcal R_{k,b}\mu\|_{C^s(S^1)}\le C(N,s,k,b)
                        \|\mathcal R_{k,b}\mu\|_{L^2(S^1)}
\]
for these signed measures. A positive real density times the conormal of a fixed-index real eigenfunction has the same sign count, and so does any aperture-supported finite positive measure multiplied by that conormal. Every such naked charge profile has a uniformly bounded point-to-energy ratio. This also holds for a complexification within a single eigenspace with real positive aperture weights: apply the estimations of section 2 to its two real density projections and use the positive finite-mode norm before multiplying by the nonzero Hankel factors. Reality identifies the two projections from a pair of opposite Fourier modes with the usual conjugation.

**What worked.** Planar noncrossing bounds the sign variation on a circular outer wall by the physical eigenvalue index. Even collapsing positive and negative atoms with almost complete cancellation are controlled through finitely many moments; their angular point-to-energy ratio stays bounded after the outgoing propagation. **Limit.** A sum of conormals coming from different eigenvalues need not itself be an eigenfunction. A general unknown shape can also insert a nontrivial constrained-resolvent operator between the bare conormal and its radiated image. The argument does not settle the all-geometry planar guard threshold.
