# A convexity-deficit gap on an open set of smooth walls

There is a \(C^{2,\alpha}\) neighborhood of the planar radial graph \(\rho_0=1+.12\cos(3\theta)\) and an open frequency interval around \(8\) with the following property. For every single incident direction, every distinct sound-soft obstacle with the same full far field has

\[
                   |\operatorname{conv}K\setminus K|>0.10 .
\]

The true wall may have any smooth perturbation in this neighborhood, including nonanalytic perturbations. Every admissible smooth rival is tested with its own component count and boundary regularity. The same proof gives any fixed threshold strictly below the reference bound
\[
     (3\sqrt3/4)c^2+9\pi j_{0,1}^2/64-\pi(1+.12^2/2),
     \qquad c=0.743349\ldots .
\]
The true bodies themselves have deficit less than \(0.10\) after shrinking the neighborhood. Hence each is identified within this class. [Reference area and convex envelope](trilobe-convexity-deficit.md)

## Why the fields stay bounded with arbitrarily many fragments

Suppose the assertion fails for a sequence \(D_j\to D_0,\ k_j\to8,\ d_j\to d\). The strict accessible pressure paths and finite alternating conormal samples persist, uniformly in the incident direction, by compactness and continuous dependence of the outgoing field and its boundary gradient. Below the first reporting circle use the divided radial field on each spoke down to its moving base. On the remaining fixed compact paths ordinary pressure convergence suffices. The common nonzero far exterior follows from uniform outgoing decay on a fixed outer source contour. The strict sector-area and annular radial eigenvalue tests also persist. Consequently every rival \(K_j\) lies inside \(D_j\), and for a distinct rival same-sided Dirichlet contact gives strict nesting. The sixteen alternating samples imply at least nine scalar shell sign domains. Thus
\[
                    |K_j|\le |D_j|-9\pi j_{0,1}^2/k_j^2.
\]
[All-direction access](trilobe-exterior-network.md) · [Conormal samples and scalar domains](trilobe-convexity-deficit.md)

Assume \(|C_j\setminus K_j|\le\eta\), where \(C_j=\operatorname{conv}K_j\) and \(\eta=0.10\). After a subsequence \(C_j\) converges in Hausdorff distance to a compact convex set \(C\subset\overline B_{1.12}\), with \(|C_j\mathbin{\triangle} C|\to0\). This also holds if \(C\) is a segment or a point, by the area of its shrinking neighborhoods.

On \(B_2\), extend the native soft field \(u_j\) by zero throughout the material \(K_j\). Its \(H^1\) norm stays bounded. Indeed, if these norms \(s_j\) tend to infinity, the normalized fields \(v_j=u_j/s_j\) have weak \(H^1\) and strong \(L^2\) limit \(v\) on \(B_2\). In an outer collar and on \(\partial B_2\) their values and first derivatives tend uniformly to zero, because there they agree with the normalized native fields of the convergent smooth true walls. On compact subsets of \(B_2\setminus C\), their Helmholtz equation passes to the limit. The open annular region \(B_2\setminus C\) is connected and so \(v=0\) there. The area of the nonzero set of \(v\) is at most \(\eta\): for each positive \(t\), its subset \(\{x\in C: |v(x)|>t\}\) is covered, up to null sets, by \(C\setminus C_j\), \(C_j\setminus K_j\), and \(\{|v-v_j|>t/2\}\). The first and third areas vanish as \(j\to\infty\); now let \(t\) decrease to zero.

Green's real energy identity, using the exact zero trace on all material and the vanishing outer Cauchy data, gives
\[
            \|\nabla v_j\|_2^2-k_j^2\|v_j\|_2^2=o(1).
\]
Since \(\|v_j\|_{H^1}=1\), the limit has positive \(L^2\) norm. Lower semicontinuity yields \(\|\nabla v\|_2^2\le64\|v\|_2^2\). But \(v\in H^1_0(B_2)\) and its nonzero set has area at most \(\eta<\pi j_{0,1}^2/64\). Schwarz rearrangement of \(|v|\), or Faber–Krahn for Sobolev functions of prescribed support measure, contradicts the energy inequality. This establishes boundedness without taking a variational limit of the rival geometries or supposing they have well-behaved limiting exterior domains.

## What the limiting exterior field forces

The unnormalized fields now have a weakly convergent subsequence. Its limit \(u\) solves Helmholtz on \(B_2\setminus C\), and agrees with the native field of \((D_0,8,d)\) on the outer annulus. Patching that native field near infinity gives a single outgoing scattered correction to the original incident plane on \(\mathbb R^2\setminus C\). We require no boundary condition on \(C\). A smooth curve closely enclosing this convex set represents the correction in its exterior by the usual Green formula.

If \(C\) misses the radial segment \([c,1.12]e_j\) for one of \(e_j=\exp(2\pi ij/3)\), it misses the entire closed ray \([c,\infty)e_j\), since \(C\subset\overline B_{1.12}\). The ray has positive distance from \(C\). Take the enclosing source curve close enough to avoid it. At its outward true wall tip \(1.12 e_j\), the field \(u\) is analytic in a ball and agrees with the true native field from the outside, by the open path along the ray to infinity. Its zero trace on an arc of the true wall therefore continues onto the complexified wall there. Both characteristic paths along the lobe stay on the missed half-ray; the comparison between incident growth of order four and outgoing growth of at most order three gives the same contradiction as for the original soft competitor. In this step the algebraic wall is the **limiting true reference**. No analytic continuation of any perturbation \(D_j\) is used. [Positive-spoke proof](trilobe-critical-spokes-and-carrier.md)

Thus \(C\) hits all three spokes, giving \(|C|\ge(3\sqrt3/4)c^2>0.7177\). Yet area convergence and the shell estimate give
\[
          |C|\le \pi(1+.12^2/2)-9\pi j_{0,1}^2/64+\eta
                 <0.710 .
\]
This proves the assertion. The general threshold stated above also lies strictly below the one-cell area \(\pi j_{0,1}^2/64\), as required for the normalized-field bound.

**What worked.** A large normalized pressure in a sequence of poorly controlled obstacles would have to concentrate in the area missing from their convex hulls. Faber–Krahn rules that out even when new cavities and arbitrarily many material components develop. The limiting exterior field then supplies the carrier estimate on the unperturbed reference. The argument gives an existential neighborhood; no explicit radius in a boundary norm is derived.
