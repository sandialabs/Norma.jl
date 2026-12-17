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
