# One prescribed soft wave can identify arbitrarily large, dilute clouds

This is a componentwise alternative to the [capacity test](capacity-control.md).
At one fixed \(k,d\), a 3D sound-soft reference may consist of arbitrarily
many small components, with **arbitrarily large total capacity as well
as diameter**, and still be identified against every admissible soft
rival by the following sufficient condition. The type is assumed known;
the rival is not assumed to be dilute, to be disconnected, or to obey
any known bound.

Take as reference \(D=\bigcup_{i=1}^m D_i\), with nonempty, mutually
separated admissible soft pieces \(D_i\subset B(x_i,a)\) (closed balls
may be used). Their shapes and number are not fixed. Write
\(L_{ij}=|x_i-x_j|\). One explicit set of conditions is
\[
     ka\le 1/10,\qquad
     \max_i\sum_{j\ne i}\frac{a}{L_{ij}}\le 1/50 .                 \tag{1}
\]
Then the reference is the only admissible soft obstacle with its full
one-wave pattern. This is not a resolution-independent algorithm for
locating the centers: it is a uniqueness theorem when the true shape
happens to have such a cover. It also works when the enclosing balls
and the pieces are unknown to the person collecting the pattern.

## 1. Estimating interactions at a physical component

Extend the scattered field by \(-I\) inside the soft obstacle, exactly
as in the [static energy proof](capacity-control.md). Split its
single-layer source by the disjoint physical pieces, \(\mu=\sum_i\mu_i\),
and set \(s_i=G_k*\mu_i,\ v_i=G_0*\mu_i,\ M_i=\|\nabla v_i\|_2\).
These are **coupled physical charges**, not independent scatterers.
Use the cutoff for the containing ball, \(\eta_i=1\) on \(B(x_i,a)\),
\(\eta_i=(2a/|x-x_i|-1)_+\) outside. It has energy \(2C\) with
\(C=4\pi a\), and is supported on \(B(x_i,2a)\) of volume \(V=8Ca^2/3\).
The charge decomposition and the self-interaction bound (2) in the
capacity proof apply unchanged with this cutoff, \(\kappa=ka\), and
\(M_i\) in place of \(M\): their derivation uses only the support,
trace and energy of the cutoff. On the \(i\)-th physical wall,
\[
                     s_i=-I-\sum_{j\ne i}s_j .
\]
To bound the new cross terms, let \(\Phi_i=\sum_{j\ne i}s_j\) and set
\[
  m_*=\max_i M_i/\sqrt C,\qquad
  \alpha=\max_i\sup_{B(x_i,2a)}\sum_{j\ne i}|s_j|,\qquad
  \beta=a\max_i\sup_{B(x_i,2a)}\sum_{j\ne i}|\nabla s_j|.
\]
Test the trace by \(\eta_i(I+\Phi_i)\). The incident extension has
energy norm \(\le\sqrt C\sqrt{2+8\kappa^2/3}\); for the other term
use \(\|\nabla(\eta_i\Phi_i)\|_2\le\sqrt{2C}\alpha+
\sqrt V\beta/a\). By the self bound and division by \(M_i\) when it
is nonzero, this gives
\[
   (1-\theta)m_*\le \sqrt{2+8\kappa^2/3}
                     +\sqrt2\,\alpha+\sqrt{8/3}\,\beta,\qquad
   \theta=2\kappa+(4+4/\sqrt3)\kappa^2.                            \tag{2}
\]

For a point at distance at least \(R\) from \(B(x_j,2a)\) put \(t=a/R\).
In the \(q_j,F_j\) decomposition of \(\mu_j\) bound \(|G_k|\) by
\(1/(4\pi R)\), \(|\nabla G_k|\) by \((k+1/R)/(4\pi R)\) and
\(\|\nabla^2G_k\|_{\rm op}\) by
\((k^2+2k/R+2/R^2)/(4\pi R)\), by radial differentiation. This yields
\[
 \begin{split}
 |s_j|&\le m_* t[\sqrt2+\sqrt{8/3}(\kappa+t)],\\
 a|\nabla s_j|&\le m_*t[\sqrt2(\kappa+t)
                 +\sqrt{8/3}(\kappa^2+2\kappa t+2t^2)] .
 \end{split}                                                        \tag{3}
\]
This use of distributional charges is valid at positive separation,
where the kernels at issue are smooth, and does not depend on the area
or regularity constants of any physical wall.

The row sum already implies \(L_{ij}\ge50a\). For \(x\in B(x_i,2a)\)
and \(j\ne i\), take \(R=L_{ij}-4a\ge
4L_{ij}/5\). Thus \(t\le1/16\), \(\sum_{j\ne i}t\le1/40\).
With \(\sqrt2<3/2,\sqrt{8/3}<5/3,\kappa\le1/10\), the first bracket
in (3) is \(<2\) and the second is \(<1/3\). Consequently
\(\alpha\le m_*/20,\ \beta\le m_*/120\).
Now \(\theta<0.27\), \(\sqrt2/20+\sqrt{8/3}/120<0.09\),
\(\sqrt{2+8\kappa^2/3}<1.43\). Equation (2) implies
\(m_*\le1.43/0.64<9/4\). All constants are independent of \(m\).

## 2. Use a union of balls, not a ball enclosing the union

Let \(K=\bigcup_i\bar B(x_i,10a)\) and \(x\notin K\). Choose a nearest
center \(x_i\). For its own field in (3), \(R\ge8a,\ t\le1/8\);
the first bracket is \(<1.9\). For the other centers,
\(|x-x_j|\ge L_{ij}/2\) by the nearest-center inequality, so
\(R=|x-x_j|-2a\ge(2/5)L_{ij}\). Thus \(t\le1/8\) for all and
\(\sum_{j\ne i}t\le1/20\). We get
\[
  |s(x)|\le\sum_j |s_j(x)|<
   \tfrac94\,1.9\,(1/8+1/20)<0.75 .
\]
In particular the total field is nonzero on \(G=\mathbb R^3\setminus K\).
Since \(L_{ij}\ge50a\), the closed \(10a\)-balls are pairwise
**disjoint with positive gaps**. \(G\) is
connected (paths can detour around finitely many disjoint balls).
The path-from-infinity argument in the capacity proof confines even the
filled comparison hull inside \(K\). Each *connected* discrepancy must
belong to a single \(10a\)-ball, not merely to a set of total volume
\(m|B_{10a}|\). Its Dirichlet eigenfunction at \(k^2\) contradicts
\(10ka\le1<\pi\). This proves the assertion without restricting the rival.

The geometric step is useful separately: for **any** soft reference,
if a compact enclosing set with connected complement has nonzero total
field everywhere in its complement, it contains the whole comparison
hull. It suffices that each component has too little room for a Dirichlet
eigenfunction at \(k^2\), however large the total set is. A statement for
all data with a small norm only at infinity would not justify the
nonvanishing in the passages between the components.

## 3. Total capacity really can be arbitrarily large

Take \(a=1/(10k)\), balls of radius \(a\) on a line at spacing \(50ma\).
The row sum is at most \((m-1)/(50m)<1/50\), even without using the
extra distance to nonadjacent centers. To lower-bound total capacity,
put the isolated equilibrium measure of mass \(4\pi a\) on each sphere.
Its normalized self potential is one throughout that closed ball and
its exterior potential is exactly \(a/|x-x_i|\). On any one ball the
potential of the sum is therefore at most
\[
          1+\sum_{j\ne i}\frac{a}{L_{ij}-a}
                 \le 1+\frac{50}{49}\frac1{50}=\frac{50}{49}.
\]
By the energy characterization of capacity (or Cauchy-Schwarz against
the total conductor's equilibrium potential), a charge of mass \(Q\)
and Newtonian energy \(E\) supported there gives
\(\operatorname{cap}(\bar D)\ge Q^2/E\).
The sum has energy at most \((50/49)Q\); hence
\(\operatorname{cap}(\bar D)/(4\pi)\ge(49/50)ma\).
Thus \(kc\to\infty\) along actual admissible obstacles covered by (1).
The extension is not a restatement of the single-conductor test.

**Worked:** controlling the interactions in a maximum over the local
static energies keeps the enclosure estimate uniform in the number of
pieces. **What failed:** treating the charges as independent would impose
the wrong Dirichlet trace on each component. Checking just the distance
to the nearest piece without the row-sum bound also fails to control the
sum of all the other radiated fields. The result does not cover an
arbitrary dense obstacle, and does not address Neumann rivals.
