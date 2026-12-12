# Prescribing the exceptional inputs of one planar obstacle

## A. Verdict

**Complete argument in a research draft, subject to expert review.** Read the [paper](../../counterexample/one_wave_exceptions.pdf) or [LaTeX](../../counterexample/one_wave_exceptions.tex). A small example is on page 11 of the [walkthrough](../../counterexample/one_wave_walkthrough.pdf). This builds on the [one-wave construction and checks](343-one-wave.md). The full PDE and transversality arguments have no end-to-end formal certificate. The [frequency separation](../../verification/lean/OneWaveFrequency.lean) and [finite rounding and opposite-wave identities](../../verification/lean/OneWaveRing.lean) passed Lean 4.24.0 with standard axioms. See the [replay instructions](../../verification/README.md).

## B. Statement

Let \(K_*>0\), \(\eta>0\) and \(\mathcal I\subset\{\xi\in\mathbb R^2:0<|\xi|\le K_*\}\) be finite, with an integer \(q_\xi\ge1\) for each member. Here each experiment uses \(P_\xi(x)=e^{i\xi\cdot x}\) and the full complex far field. There exists a fixed bounded nonempty planar sound-soft solid \(D\) of scaled perimeter \(K_*\mathcal H^1(\partial D)<\eta\). It has finitely many strictly convex real-analytic components and connected exterior. Across all bounded solids with one-sided \(C^2\) walls and connected exterior, its complete list at \(\xi\) has length

\[
  \begin{cases}
     2^{q_\xi} & \xi\in\mathcal I,\\
     1 & 0<|\xi|\le K_*,\ \xi\notin\mathcal I .
  \end{cases}
\]

The lists have different sets of independently fillable shells for each input. Any two distinct wave vectors in the band identify this particular reference among all rivals. Neither a pair of solids agreeing at two inputs nor general two-input injectivity follows.

## C. Proof strategy and dependencies

1. Give each designated wave its own group of sites. At an assigned site fit the two near-circular walls by [Construction §2](../../counterexample/one_wave_construction.pdf). Use the [high harmonic perturbation](../../counterexample/one_wave_exact_count.pdf) to break any further zero circles locally. For the other designated waves choose high angular orders whose radial equations give strictly positive radial factors from the small wall out to the reporting circle.
2. Use two remote polygons as in [Ring](../../counterexample/one_wave_ring.pdf), with one radial offset \(B\) chosen to avoid \(e^{2ik_l B}=1\) at every assigned frequency. Two real occupancy functions on the polygons separate the desired coefficients even at antipodal inputs. Choose site separation first, ring accuracy second. The actual regular fields at every site for every assigned vector solve one coupled contraction. This accounts for the moving small wall seen by all other waves.
3. Reserve a small ball for two rounds of additional tiny disks. With each new disk, refit the original walls by the implicit function theorem. The derivative at zero disk parameter \(t\), for radius \(e^{-1/t}\) and center \(y\), is a direct term \(-2\pi U_\xi(y)G_k(x,y)\) plus a fixed real linear function of the assigned loads \(U_{\xi_l}(y)\Phi_{k_l}(\cdot,y)\). Only the direct term has a logarithmic singularity as \(y\to x\) outside all design disks. Its coefficient cannot have fixed real phase. This gives both real value directions at designated inputs and lets us make all additional exterior zeros simple.
4. At two points on each assigned outer wall, take the wave-vector derivatives of the remaining imaginary quadrature after following the real zero graph. The matrix of these derivatives has four independently controllable real entries. In the disk-center variable \(y=r\omega\), differentiating the direct oscillatory phase gains a factor \(r\). An annihilator would give a radiating sum of monopoles and dipoles with vanishing far field. The distinct dipole singularities force its coefficients to vanish. Make these matrices invertible in the same first round. The inverse function theorem isolates the designated vectors. The strict bounds survive a second, smaller perturbation.
5. On the remaining compact input set, direct frequencies \(k+\xi\cdot\omega\) separate from all assigned frequencies and their negatives for almost every direction. Rellich and a cutoff Green formula give surjectivity onto the full compatible complex spatial second jet. A zero arc imposes \(U=U_t=U_{tt}+\kappa U_n=0\). These are six independent real equations in six variables besides the disk parameters, namely \(x,\xi\), tangent angle and curvature. For almost every parameter the joint solutions in these six variables are isolated. An entire arc would contradict this. Finite subcovers and Sard's theorem avoid taking uncountable unions of null sets.
6. Low frequencies are controlled uniformly in fixed enclosing radius by a logarithmic lift and the small-circle outgoing variational form. At positive frequencies away from zero use uniform far decay. Tiny disks stay in disjoint subcritical regions, including one region for the entire reserve. Outside the designated shells and these regions the zeros are locally discrete. Paths, the zero-free shell gaps and the Dirichlet eigenvalue test classify arbitrary competing solids, including nonnested ones.

## D. Verification record

Independent checks addressed the mixed-frequency ring, the differentiated small-disk series, separation of the direct and recomputation terms, the two dipoles, submersion on compact sets, near-zero frequency and the quantifiers over rivals. A reconstruction starting with the proposed statement and the earlier papers supplied an economical second-derivative argument. Checking \(U,U_t,U_{tt}+\kappa U_n\) along a hypothetical arc also covers points with zero spatial derivative. No nonvanishing-gradient division is needed there. A third-derivative version with eight equations and seven variables was the initial route.

We corrected the perimeter allocation to four separate budgets, removed a thin zero-free collar from the compact observation set at the reporting radii, and specified why eliminating the first set of new trace variables leaves an invertible reduced derivative for the next round. The latter uses the Schur complement of a block that starts at the identity. These checks and the blind reconstruction were internal.

## E. Rejected inferences and controls

- The finite-pair argument cannot control a union in which the rival depends on the input.
- Distinct positive frequencies are used only after choosing a generic observation ray. At the antipode a frequency can be zero. In the illumination step equal-frequency opposite incidence gives a stationary conjugate term that requires the second polygon.
- A rank argument at each input separately would leave an uncountable union. Dimensions of the joint manifold matter.
- Inverting a two-point wave-vector Jacobian at the designated walls alone gives local isolation. Away from them the additional spatial argument is essential.
- The area of the design and the number of disks may grow. Small total perimeter gives no common bound on the diameter.

## F–H. Relation to the local corpus and remaining questions

The independently developed [planar exceptional-directions argument](../../Schiffer_Ansh/scratchpad2/planar-finite-directions.md) concerns an arbitrary fixed planar obstacle and a single fixed wavenumber. That separate chain of lemmas has not been audited here. Our existence proof uses none of its conclusions. If its upper theorem holds, finiteness at a fixed frequency is qualitatively sharp, since every finite subset is realizable. No originality claim is made.

Open directions include the exact scale cost for prescribed exceptions, whether one fixed obstacle can have infinitely many exceptional inputs across an entire bounded frequency band, and whether any fixed pair can agree at two distinct directions at one frequency. The first matters even for one exception because the remote illumination construction gives a large enclosing disk.
