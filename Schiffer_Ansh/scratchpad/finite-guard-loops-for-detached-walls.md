# A finite set of guard loops for detached soft components

Suppose a one-wave test has already proved that the true filled planar Jordan obstacle \(D\) is a component of every admissible matching solid, and all additional components lie inside a known guard loop or have been excluded outside it. A detached component \(G\) is a filled Jordan domain disjoint from \(D\). Its whole wall is in true fluid and the continued native field \(U\) vanishes on that wall, by agreement with the physical data in the connected rival exterior. Thus \(U\) restricts to a nonzero Dirichlet eigenfunction on \(G^\circ\) at energy \(k^2\).

Assume \(D\) is star-shaped about an interior point chosen as polar origin. Between its radial graph and an enclosing guard, choose finitely many nested radial graphs \(\Gamma_j:r=r_j(\theta)\). A sufficient test for each intermediate \(\Gamma_j\) is that the **complex native total field has at most one zero on that loop for the prescribed incidence**. Its nonzero subset is then connected. If it met \(G^\circ\), the entire nonzero subset would lie in \(G^\circ\) since it avoids the ghost's wall. By closure \(G\) would contain the whole guard curve. A filled Jordan domain containing a loop around the origin contains its interior, contrary to \(G\cap D=\varnothing\). This argument needs no connector from the intermediate loop to infinity. The same conclusion holds by direct accessibility if a different test proves all nonzero components on a loop accessible from infinity.

Consequently every possible ghost is confined to one band between consecutive guard curves. Suppose \(\inf_{\theta,j}r_j(\theta)\ge a_0>0\) and \(\sup_{\theta,j}(r_{j+1}(\theta)-r_j(\theta))\le h\). Zero extend a ghost eigenfunction into the band and on each radial line let \(v=\sqrt r\,U\). At fixed angle
\[
  \int r|\partial_r U|^2\,dr
   =\int (|\partial_r v|^2-|v|^2/(4r^2))\,dr
   \ \ge\ [\pi^2/h^2-1/(4a_0^2)]\int r|U|^2\,dr .
\]
This extends by density to every \(H_0^1\) test function. The angular gradient is nonnegative. A band lower bound strictly above \(k^2\) rules out the ghost. The selected levels may depend on the incidence. Any finite bank with a successful subset respecting the maximum width works at that incidence.

## Geometric calculation for the unmodified benchmark

The asymmetrical oval is given by the [occupied-component theorem](cubic-all-directions-occupied-component.md) at \(k=16\). Let the outer loop be \(r=2.7\), and use \(r_j(\theta)=(1-j/6)r_D(\theta)+(j/6)2.7\). Direct Arb evaluation at 2048 equally spaced conformal angles, subtracting the bound \(2.775\pi/2048\) for between-node variation, gives \(r_D>1.60152378\). The radial ordering uses the known star-shaped wall. Using only \(a_0=1.6\) gives \(h\le1.1/6\) and a band lower bound greater than **293.54**, above \(k^2=256\). Thus five intermediate loops suffice geometrically. For this calculation take the exterior of \(r=2.7\) to be independently excluded; absent that exclusion an extra ghost could still lie wholly outside the last loop. [Width verifier](cubic-guard-layer-width.py)

**What worked.** Radial Dirichlet energy bounds remove the need for a continuum positivity check on each intermediate layer. For an all-incidence proof it suffices on each of five selected loops to enclose the zeros in the two variables of wall angle and incident azimuth, then verify that a fixed incident azimuth meets at most one zero. **What remains.** The width check alone says nothing about how many field zeros lie on each chosen loop. Separate verifiers are testing that condition and whether the levels need adjustment. A nonzero field at finitely many nodes by itself cannot certify a whole loop.
