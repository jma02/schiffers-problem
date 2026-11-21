# Checkpoint for the proposed individual-center growth test

The reported target is a sharp lower exponential bound at each collinear disk center obtained from the logarithmic radial Volterra reflection of the total field. The detailed argument was not yet located in the continuation worktree at this checkpoint. The previously verified carrier proof gives an upper bound for the convex hull, and an anisotropic growth contradiction when a whole carrier is strictly separated from a vertex. Those conclusions do not establish a lower asymptotic at an individual center hidden between others.

To verify the proposed stronger result, check all of the following on its actual continuation path.

1. Identify exactly which evaluation parameter and angular direction are complex and which remain real in the Goursat kernel \(K(t,s)\). Its nonnegativity on a real log-radius simplex gives no sign on a complex integration contour by itself.
2. Decompose the reflected total into the incident contribution and the multiple-scattered contribution before using any lower bound. Even for real nonnegative kernel weights, a complex scattered trace can oscillate or cancel a leading incident term; positivity of a scalar kernel is insufficient without a common phase sector or modulus estimate.
3. Establish a strict exponential gap or a controlled relative-error bound on the *full integrated multiple-scattered part*, uniformly near any dominating integral endpoint and for every positive disk separation. An additive estimate at the endpoint alone does not control a long integral with rapidly growing weights. Verify the kernel term cannot supply an opposite phase of equal indicator.
4. Verify that every source layer stays on the selected sheet and the physical zero identity is accessible along the full path. Distinguish a directional limsup lower bound along a subsequence from an asymptotic lower bound on every sufficiently small radius. The required precision depends on what the data indicator actually recovers.

**Status.** The sharp individual-center lower growth claim remains unverified in this audit. The stopping point is the prescribed five-percent usage checkpoint.
