# Adding disk images to a rational obstacle

The following consequence of the opposite-direction results gives a class described without reflection estimates or an exceptional frequency test. It also allows the number, positions and sizes of added components to vary.

**Theorem.** Let
$$
          f(z)=az+b+\sum_{j=1}^N\frac{c_j}{z-p_j},
       \quad a c_j\ne0,\quad 0<|p_j|<1,\qquad p_i\ne p_j\quad(i\ne j),
$$
where $a\ne0$ and $N\ge0$. Suppose $f$ is regular and injective on $|z|\ge1$, including infinity. Let $D_0$ be the solid enclosed by $f(\{|z|=1\})$. Choose any finite number of pairwise disjoint closed round disks $K_i$ in $|z|>1$ avoiding the finite set
$$
                             \{1/\bar p_j:1\le j\le N\}.
$$
Put
$$
                        D=D_0\cup\bigcup_i f(K_i).
$$
Then for every $k>0$ and every two distinct directions $d_1,d_2$ chosen before measurement, **including opposite directions**,
$$
                    u_D^\infty(\hat x,d_j,k)=u_{D'}^\infty(\hat x,d_j,k)
                      \quad(\hat x\in S^1,\ j=1,2)
                          \quad\Longrightarrow\quad D'=D
$$
for any bounded sound-soft $C^2$ competitor with connected exterior. In particular, for a fixed $f$ and $k$ the two directions need not be changed when the added disks change. The physical images of the added disks can have curved noncircular boundaries.

More generally the disks may contain some of the indicated points if the poles of $f$ and $f^\#$ lie in open reflected tiles and have pairwise distinct projections away from the two infinities, using the double in [the rational image theorem](rational-images-of-several-disks.md). This last version holds also under the apparently weaker assumption that $f$ is regular and injective just on the closed common exterior of all the parameter disks, including the unit disk.

**Proof.** We justify the last assertion first. All finite poles are in the **one** unit disk. Thus $f$ is holomorphic on the finite part of its closed exterior and has just the simple pole at infinity there. Its boundary on the unit circle is a regular Jordan curve. On the exterior the number of preimages of a point off that curve, counted with multiplicity, is one minus the winding number of the counterclockwise image circle about the point, by the argument principle. The image circle is positively oriented about its bounded component. Indeed the common exterior, including infinity, is connected, disjoint in image from the curve except at the boundary, and approaches it on its unbounded side. Local conformality preserves the side on the right of the oriented circle. Therefore points in the bounded component have no exterior preimages and points outside have exactly one. An interior point of the exterior cannot map onto the curve by openness. This proves the asserted regular injectivity on the entire closed unit exterior.

With no added disks apply [the one-component theorem for opposites](opposite-waves-for-rational-exteriors.md) and [the nonparallel result](any-number-of-nonzero-simple-poles.md) if $N\ge1$. If $N=0$, there are only disks, covered even for one wave by [the finite disk theorem](every-finite-disk-array.md). Assume henceforth $N\ge1$ with added disks.

In the first version of the theorem, inversion of $p_j$ in the unit circle gives parameter $1/p_j$ in the conjugate plane, in its open original exterior. These points are distinct and finite. The conjugate poles give the conjugate points in the other half. Hence the required open tiles and separation of projections hold immediately.

It remains to check the neighbor limits in either version. At $p_j$ the first neighbor argument $1/p_j$ is outside the unit disk. Every other neighbor argument is strictly inside the corresponding conjugate added disk, since $p_j$ is outside that disk before inversion. Thus **all** arguments lie in the region of injectivity of $f^\#$. The arguments for different added disks are distinct by disjointness. If the first argument equaled another one, the composition of the two different circle substitutions would fix $p_j$. This cannot happen in an open tile. Indeed iterating that reduced two-letter word and its inverse gives arbitrarily long reduced loops at the same point, whereas the tiles containing the iterates eventually have unbounded depth. Equivalently the two fixed points are the attracting and repelling limit points from Section 1 of [the two-disk proof](two-parameter-disks-and-a-period-relation.md), both in the limit set also for the larger family. In the first version disjointness from $1/p_j$ in the conjugate plane already excludes equality. The same reasoning holds at the conjugate poles. Applying the injective physical maps now gives distinct neighbor values.

For one added disk use the two-disk proof. For any larger number use [the theorem for all distinct directions](all-directions-for-rational-arrays-with-separated-poles.md). In both cases the common exterior maps onto exactly the exterior of $D$ by the initial conformality assertion. This proves the result.

**Example.** Take $f(z)=z+1/(16(z-1/4))$. The added term has Lipschitz constant at most $1/9$ on the closed unit exterior, by subtraction. We may add the images of any finite family as in the theorem avoiding just the point $4$. This includes disks centered at the positive integers $6,7,\ldots,M$ of any radii strictly between zero and $1/2$, with no lower bound on their mutual separation as the radii vary. Also $f'(0)=0$, so a nonzero derivative at the center would exclude the example.

**What worked.** The winding count shows that filling in all the added parameter disks preserves injectivity. Thus the neighbor test is automatic for this class. [Checks](check_added_disk_images.py) verify explicit separation, the example, and a sufficient univalence bound with more than one pole.

**Limits.** The added components must be images under the same exterior map. This does not assert that uniqueness is preserved by adjoining arbitrary physical components.
