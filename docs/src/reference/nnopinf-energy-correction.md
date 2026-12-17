# Experimental NN OpInf Schwarz energy correction

Set a positive `energy correction epsilon` on the ROM's existing
`OpInf Schwarz overlap` boundary entry to opt in. The default zero disables it.
The value has units of squared reduced velocity; choose it as a dimensionless
regularization factor times the squared characteristic reduced velocity.

The feature is limited to an unforced elastic two-domain FOM/NN-ROM pair,
strong overlapping Schwarz, Newmark on both sides, and direct Newton without
line search. The FOM target power is minus the energy rate on its exclusive
reference region, evaluated from the interpolated displacement, velocity and
acceleration used for boundary transfer. Cut elements are classified at
quadrature points. The ROM boundary force is corrected along the trial reduced
velocity; the exact derivative of this correction is included in Newton.
The enabled path uses the nonlinear NN force itself in the residual.

This is an experimental continuous-time power-matching proxy, not an exact
physical or discrete energy conservation guarantee. In particular the existing
learned ROM energy omits prescribed boundary DOFs, and feature-wise neural
normalization and mass normalization need to be verified for physical energy
interpretation. The disabled path retains the legacy NN residual.
No retraining is required. Test on an unforced case before production use.
