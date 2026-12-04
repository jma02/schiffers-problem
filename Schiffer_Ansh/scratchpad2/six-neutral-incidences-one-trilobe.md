# Six neutral-zero directions for one fixed obstacle

Consider the fixed analytic planar sound-soft obstacle with polar wall \(\rho(\theta)=1+(3/25)\cos3\theta\), at \(k=8\). Each of the six open arcs between consecutive multiples of \(\pi/3\) contains an incident traveling-wave direction for which the native pressure has an isolated exterior zero but **no isolated exterior zero has nonzero winding**. Each of these six individual columns confines every sound-soft or sound-hard componentwise mixed matching competitor to the true obstacle. A single sufficiently small smooth perturbation with a nonanalytic wall mark has six such directions as well and is uniquely determined among all mixed rivals at each of them. The same perturbed obstacle may be chosen without any Euclidean symmetry. Dilation restores any prescribed positive frequency.

For incidence angle zero the true column has a charged zero, by the loop winding in the [endpoint proof](first-neutral-vortex-transition.md). For incidence \(\pi\) the total pressure is nonzero throughout the exterior by the [reverse-incidence certificate](trilobe-reverse-exterior.py). Rotation by \(2\pi/3\) gives the charged endpoint condition at the even multiples of \(\pi/3\) and the zero-free condition at the odd ones. The missing condition for a shape-fixed argument is a uniformly zero-free pressure collar during steering between the axes. The certificate below proves the joint estimate

\[
  \inf_{\theta,\delta\in\mathbb R}|\partial_r U_\delta(\rho(\theta),\theta)|>0.00716.
\]

Here \(U_\delta\) denotes the native field for \(\exp(8i r\cos(\theta-\delta))\). Continuous boundary gradients and uniform radiation tails give a fixed near-wall and remote exterior exclusion for zeros. Charged zeros persist under small parameter changes even if compact one-dimensional real-analytic zero components appear. Thus the first transition from each zero-free endpoint toward its charged neighbor has a genuine interior zero and no charged zeros. The graph-and-stream argument for connected solids excludes the possibility that all the first zeros instead lie on a joint nodal arc. These transition parameters lie in disjoint open arcs, giving six distinct directions. [First-transition lemma](first-neutral-vortex-transition.md) · [Mixed containment and marked uniqueness](anchored-wall-width-and-signed-pockets.md)

The endpoint, conormal and exterior margins are strict. They all persist under one sufficiently small fixed \(C^{2,\alpha}\) normal perturbation, uniformly during angular steering by compactness and the boundary scattering estimates. For the zero-free endpoints retain the collar and far margins as well as the compact annular margin. The fixed perturbation can be a smooth bump flat at the endpoint of its support so the new analytic radial graph plus this bump is nonanalytic there. Localizing generic unequal bumps at distinct angular locations breaks all symmetries, while retaining such a mark. One can, for example, use three nonanalytic points with pairwise different adjacent bump flatness orders and not collinear; every symmetry must preserve these distinguishable germs and so fix three noncollinear points. Marks of distinct orders can be produced by mollifier-style bumps \(\exp[-1/(\theta-a)^p-1/(b-\theta)^q]\) on separated angular intervals, zero outside, assigning all endpoint orders \(p,q\) different positive integers. The order is intrinsic under local analytic isometries in smooth regular tangential coordinates, as seen by comparing the logarithmic vanishing rate against the analytic arc on the other side of the mark. The asymmetric perturbation uses the six original endpoint conditions and the complete conormal cylinder, independently of any symmetry after perturbation. The containment and one-mark contact theorem then give the six full mixed singletons.

## The outgoing trials for all incident directions

With \(h_n(r)=(22/25)^n H_n^{(1)}(8r)/H_n^{(1)}(8)\), use the trial for incidence angle \(\delta\)

\[
 T_\delta=e^{8ir\cos(\theta-\delta)}+
  \sum_{n=0}^{108}\sum_{m=0}^{38} h_n(r)
    [C_{nm}\cos n\theta\cos m\delta+S_{nm}\sin n\theta\sin m\delta].
\]

The coefficients are exact dyadics from a fixed file. The incident plane in this formula is exact. The singularities of the outgoing part lie in the true solid. The solver uses the regular incident-mode expansion only for evaluating the real parameter cylinder, with the following verified tails. [Frozen coefficients](trilobe-incidence-coeffs.json) · [Coefficient selection](trilobe_incidence_coefficients.py) · [Verifier](trilobe-all-incidences-conormal.py)

Let \(f=T_\delta(\rho,\theta)\), \(Q=\partial_rT_\delta(\rho,\theta)\) and \(F_j=\sup|\partial_\theta^jf|\). At each real wall grid angle, expand the incident field in \(\cos m\delta,\sin m\delta\) and add the selected outgoing terms. The absolute sum of the retained residual coefficients, plus the incident tail, is \(<10^{-9}\) for every wall node. Thus the nodal residual is bounded *uniformly in all real* \(\delta\). With \(x=4(1+3/25)\), Sonine's inequality \(|J_j(8\rho)|\le x^j/j!\) and \(J_j'=(J_{j-1}-J_{j+1})/2\) give residual and radial-derivative incidence tails below \(2.773\times10^{-21}\) and \(1.080\times10^{-19}\), respectively. On \(|\Im\theta|\le1/2\) and all real \(\delta\), apply the Schläfli-integral and order-recurrence majorant for the Hankel factors. This gives the tails in \(\theta\), for \(f\) and its first two derivatives and for \(Q\). A discrete de la Vallée Poussin truncation at \(a=325\) in \(\theta\), followed by the uniform star-shaped residual comparison, gives

\[
              |\partial_r U_\delta-Q|<0.000462.
\]

For \(P=S_\theta^{325}S_\delta^{38}Q\), the two tails and \(\|S_\theta^{325}\|\le651\) give \(\|P-Q\|_\infty<10^{-12}\). [Physical residual and Schläfli bounds](three-lobe-uniform-conormal.md) · [Angular interpolation](trilobe-neutral-pressure-zero.md)

## Fixed-point evaluation and the positive margin

Use steps \(h=\pi/1152\) in wall angle and \(g=\pi/1320\) in incidence. A simultaneous reflection \(Q(-\theta,-\delta)=Q(\theta,\delta)\) follows exactly from the cosine/sine formula. It suffices to test all \(1153\) half-period wall nodes and all \(2640\) distinct incidence nodes, totaling **3,043,920** pairs. The reflected neighbor with reversed incidence gives the missing angular second-difference stencil at \(\theta=0,\pi\).

At each wall angle the code evaluates the pressure and radial-derivative coefficients using 140-bit Arb. The incidence trigonometric functions and both real and imaginary parts of the radial coefficients are quantized to multiples of \(2^{-27}\) with rigorously checked one-unit error for every quantization. Let \(B=2^{27}\). For each quadrature of the pressure derivative the sum of absolute quantized coefficient numerators is below \(200B\). The resulting quantized incidence sum has error in each real component below

\[
                 E=281/B,
\]

including the omitted incident tail. Indeed at most 78 coefficient roundings each cost \(1/B\) times a true trigonometric factor bounded by one, and the trigonometric rounding costs at most \(200/B\) using the quantized coefficient sum. The final sum, divided by \(B^2\), is computed by signed 64-bit **integer** dot products; every partial sum has magnitude below \(200B(B+1)<2^{63}\). The accepted samples have both component magnitudes below \(52B^2\). Consequently the Manhattan norms of centered second differences fit inside signed 64 bits as \(416B^2<2^{63}\). Converting the projections and second differences back to real intervals explicitly includes the rounding errors.

In every grid cell the corner values share a projection greater than \(0.010-2E\). The only projections used are \(\pm\Re\), \(\pm\Im\), and \((7/10)(\pm\Re\pm\Im)\), each of norm at most one. Their minima and the largest certified option per cell use integer comparisons. The normalized centered second differences of the actual trial \(Q\) are bounded by 1250 in both variables. For either stencil the four coefficient weights in absolute value sum to four; the code adds \(8E\) to the quantized Manhattan norm. Passing from the trial to its rectangular truncation and applying the tensor-product Bernstein difference argument gives

\[
   \|Q-\operatorname{bilinear}_{h,g}(Q)\|_\infty<0.002375.
\]

Specifically the two squared-frequency factors are \(a^2h^2,38^2g^2\) and the derivative estimate for a central quotient in a variable uses factor \(5/24\) there and \(1/8\) in the other variable, exactly as in the [variable-trilobe proof](trilobe-neutral-pressure-zero.md). The resulting physical lower bound using the unrounded constants is \(0.010-2E-0.002374385-0.000461379>0.00716\). The rectangular common projection preserves its lower bound under bilinear interpolation. [Rows 0–390](trilobe-incidence-a.log) · [Rows 388–782](trilobe-incidence-b.log) · [Rows 780–1152](trilobe-incidence-c.log)

Run `python trilobe-all-incidences-conormal.py` with NumPy and python-flint. The three logged runs use `--start 0 --stop 390`, `--start 388 --stop 782` and `--start 780 --stop 1152`; two rows of overlap verify every cross-block centered difference. The reverse exterior and forward winding have independent verifiers. Their conjunction yields the six incidence directions without selecting one numerically or assuming a generic transition.

**Experiment outcome.** An all-incidence boundary certificate at one fixed wall connects six pairs of contrasting actual endpoint fields. The proof gives one neutral-bearing column in each of six prescribed arcs; it does not assert that those are the only transition directions, or that the neutral zeros have exactly quadratic degeneracy.
