# Symmetry restrictions when the auxiliary obstacles can be asymmetric

Consider the sound-soft comparison $K\cup A$ versus $W\cup A$ at
one frequency in the plane, with $K\Subset W$. All obstacles are
bounded $C^2$ solids with connected exteriors and the auxiliary
material is separated from $\overline W$. Suppose
$C=W\setminus\overline K$ is connected. We ask whether both full
patterns can agree at two distinct prescribed directions. A symmetry
below need only preserve **each of the two central solids** $K,W$.
There is no requirement that it preserve $A$.

**Moving-wall result.** At $k=1$ let $K,W$ tend as $C^2$ radial
graphs to the two disks of the [circular crossing](two-prescribed-annulus.md).
Assume the two actual regular inputs to the center in the smaller
configuration tend, on the fixed disk of that construction, to

$$
    p_j^0=(c_j+i s_j)J_j(\rho)e^{ij\theta},\qquad j=1,20,
$$

where $Z_j=c_jJ_j+s_jY_j$ is real and has zeros at the two radii
$a,b$. The inputs include the radiation from $A$. Write $d_1,d_{20}$
for the two incident directions, fixed or varying with the sequence.
Assume the patterns agree for both waves along the sequence.

* If $A$ consists of disks outside $\overline B_{8a}$, then for all
  sufficiently late members the two central solids have **no common
  nonidentity rotation**. For nonopposite directions, they have
  **no common reflection either**. For opposite directions any
  common reflection must have normal parallel to the incident axis.
  With the displayed phase normalization its axis must tend to the
  horizontal line as the reference pair is approached.
* If the auxiliary obstacles are of arbitrary shape and leave a
  common path to infinity with their transformed copies for each
  symmetry being tested, then **all** nonidentity symmetries are
  excluded, including reflections at opposite incidences. In
  particular this holds for arrays escaping to infinity whose total
  perimeter divided by their minimum distance from the origin tends
  to zero.

These are statements about a neighborhood, proved by excluding
sequences. No expansion, sign or rate condition on the two local
inputs is used. The second conclusion applies to the small-perimeter
method for [matching finitely many measurements](finite-linear-measurements.md)
if one tries to impose exact agreement of both full patterns.

## 1. How the symmetry acts on the four solutions

We first give a test away from the circular limit. Let $E$ be the
real Dirichlet eigenspace of $C$ at $k^2$ and suppose $\dim E=4$.
Let $U_1,U_{20}$ denote the physical total fields in the smaller
configuration. By [real independence](two-prescribed-eigenspaces.md)

$$
              U_1,\ U_{20},\ \overline{U_1},\ \overline{U_{20}}
 \tag{1}
$$

are a complex basis of the complexification of $E$. Any isometry
preserving $K$ fixes its centroid $o$. Write the map as
$T(x)=o+Q(x-o)$, with $Q$ orthogonal. Pullback $f\mapsto f\circ T$
preserves $E$ when both central solids are invariant.

Use coordinates centered at $o$ and multiply each physical wave by
$e^{-ikd_j\cdot o}$, so its incident part in the new coordinates is
exactly $e^{ikd_j\cdot x}$. We use (1) for this normalized basis.
The transformed fields are those for the array $T^{-1}A$ with
incident directions $Q^T d_j$. Let

$$
      (\xi_1,\xi_2,\xi_3,\xi_4)=(d_1,d_{20},-d_1,-d_{20}).
$$

Write $U^{(l)}$ for the $l$-th basis vector and
$U^{(l)}\circ T=\sum_m a_{ml}U^{(m)}$. If either

1. there is a path from $C$ to infinity outside $K$, $A$ and
   $T^{-1}A$, with closures removed, or
2. $\overline K\subset B_r(o)$ and $A$ consists of disks with
   closures outside $\overline B_{7r}(o)$,

then for every unit vector $e$ we have

$$
          \sum_{\{m:\xi_m=e\}} a_{ml}
                  =\mathbf 1_{\{Q^T\xi_l=e\}} .
 \tag{2}
$$

In the first case continue the relation through the common physical
exterior containing $C$ and compare the plane waves at infinity.
In the second case use [the common continuation through two disk
arrays](outer-disks-from-the-fixed-region.md), Sections 2 and 3.
The factor seven is sufficient because only the array and its one
transformed copy are compared at a time. The two arrays need not
have a common physical path. Both arguments give (2) even when some
directions in the list repeat.

For a physical path there is a stronger conclusion. Each of the
first two columns is exactly a coordinate vector among the first two.
Indeed an outgoing field cannot contain a nonzero combination of
the conjugated scattered waves. Such a combination would be both
incoming and outgoing after comparing the incident terms, and the
two scattered waves are independent by the [two-field argument](fixed-region-varying-arrays.md).
The last two columns are given by conjugation.

**Consequences at any fourfold eigenvalue.** Under either hypothesis
the set of signed directions $\{\pm d_1,\pm d_{20}\}$ is invariant
under $Q^T$. For nonopposite waves the entire matrix in (2) is
the corresponding permutation. In particular any nonidentity
rotation has order two or four. A quarter-turn requires perpendicular
incident directions, and its action on the complexified eigenspace
must have eigenvalues $1,-1,i,-i$, each once, since it permutes
the four directions in a cycle. For opposite waves only a half-turn
is possible. With a physical path the two signed incident directions
themselves must be preserved as an unordered pair, so the only
possible nonidentity rotation is a half-turn at opposite incidences.

## 2. Applying the test to moving central walls

At the circular limit the Dirichlet eigenvalue one is isolated with
real multiplicity four. Pullback to the fixed annulus and the
min-max principle show that at most four eigenvalues remain in a
sufficiently small fixed interval about one, counting multiplicities.
The two-wave equality already supplies four independent real
solutions at one. Hence the preceding test applies. In the disk case
the centroid tends to zero, so some $r>a$ close to $a$ works in
condition 2 above for all sufficiently late members.

On any fixed compact subannulus of positive width strictly between
the two radii, (1) tends to the basis

$$
 Z_1 e^{i\theta},\qquad Z_{20} e^{20i\theta},\qquad
 Z_1 e^{-i\theta},\qquad Z_{20} e^{-20i\theta}.
 \tag{3}
$$

This follows from the local inputs and continuity of scattering by
the inner wall. Translation by $o\to0$ and the phase normalization
do not change the limits. The Gram matrix there has an invertible
limit. Consequently the matrices of any sequence of symmetries with
$Q\to Q_*$ converge to the matrix of that action on (3), by taking
the inner products on the subannulus and solving for the coefficients.
One may choose a slightly larger compact subannulus for convergence
of the transformed fields.

Suppose there are nonidentity rotations arbitrarily late. Their angles
are among $\pi/2,\pi,3\pi/2$ by (2), so after taking a subsequence
the angle is constant, say $\beta$. In (3) the first column tends
to $(e^{i\beta},0,0,0)^T$. In (2) take $l=1$ and $e=d_1$ at each
member of the sequence. The right side is zero for a nonidentity
rotation, whereas the left tends to $e^{i\beta}$, even if the label
$d_1$ occurs twice. This is impossible.

Now suppose there are reflections with angles of their fixed lines
tending to $\beta$ modulo $\pi$. In (3) the first column tends to
$(0,0,e^{2i\beta},0)^T$, and the second to
$(0,0,0,e^{40i\beta})^T$. With a physical path the stronger conclusion
of Section 1 immediately contradicts these columns. Otherwise use
(2) first at $e=-d_1$ and then at $e=-d_{20}$. Each sum on the left
has modulus tending to one. For sufficiently late members both
indicators must therefore equal one **exactly**, giving

$$
                    Q^T d_1=-d_1,\qquad Q^T d_{20}=-d_{20}.
$$

Thus both directions are normal to the line, and since they are
distinct they are opposite. The first coefficient also gives
$e^{2i\beta}=1$. Every subsequential limiting line is horizontal,
as claimed. This last orientation refers to the normalization in
(3), not an intrinsic distinction of the horizontal axis.

## 3. A simple sufficient condition for the physical path

Suppose $\overline K\subset B_r(o)$ and the array lies beyond
distance $R>r$ from $o$. If the set of ray directions from $o$ that
meet $\overline A$ has angular length less than $\pi$, some ray
misses both $\overline A$ and $T^{-1}\overline A$. Its part beyond
$r$ is accessible from $C$ by connectedness of the exterior of $K$
and the free annulus between $r$ and $R$. This is the required path.

For arbitrary planar components, the angular length is at most
$|\partial A|/R$, where $|\partial A|$ is total perimeter. Indeed
every ray meeting the obstacle meets its boundary, and on the
boundary the absolute arclength derivative of the polar angle is at
most $1/R$. Thus $|\partial A|<\pi R$ suffices. When measured from
the original origin the minimum distance changes by at most $|o|$,
which tends to zero for the moving walls. This proves the perimeter
assertion.

**What worked and what remains.** The transformation of the four
real solutions is determined in two ways, by the incidence directions
and by the limiting angular orders. Comparing these matrices eliminates
symmetries even when they do not preserve the common array. An
asymmetric moving pair is still possible under these tests. At
opposite directions the reflection case without physical access also
survives (2) in the indicated orientation.
