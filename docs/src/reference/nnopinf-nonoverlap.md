# Experimental work-conjugate NN OpInf DN coupling

Use Schwarz DN nonoverlap with matching: displacement on both sides,
FOM Dirichlet and neural network OpInf ROM Neumann. Disable swapping.
The ROM basis includes the interface DOFs and must be mass-normalized.
Train the autonomous operator on reduced acceleration minus the known
projected Neumann force, not on raw acceleration and not with a learned
boundary operator. This branch implements the online path only.

At the shared interface, the FOM receives T Phi_Gamma q, and the ROM
receives -Phi_Gamma' T' r_F, with r_F the full d'Alembert reaction.
Their continuous-time work cancels at convergence. Nonlinear Newmark
does not in general preserve total mechanical energy exactly.

Initial scope: two elastic domains, no external BCs, fixed equal time
steps, average-acceleration Newmark, one step per stop, iterative
matching, no role swapping or window-end matching. This is experimental;
integration tests with trained models are required before use.

Set `model: basis inner product: mass` in the ROM deck (as a nested model key).
For training FOM subdomains set `mass matrix file: mass.npz` in the
single-domain YAML. The exported sparse mass uses node-major ordering.
The optional PyTorch extension remains unchanged as a dependency boundary.

The exact DN path rejects incompatible initial displacement/velocity and
unconverged initial acceleration matching. Set both `unconverged step action`
and `stalled interface jump action` to `abort`. With `energy output: true`,
the multidomain CSV distinguishes learned Hamiltonian and reconstructed
physical energy and records the endpoint interface power defect and its
trapezoidal integral. Only SPSD operators with consistent physical scaling
admit the learned energy diagnostic.
