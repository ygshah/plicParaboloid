# Formulation and conventions

Reference: Z. Jibben, N. N. Carlson and M. M. Francois, “A paraboloid fitting
technique for calculating curvature from piecewise-linear interface
reconstructions on 3D unstructured meshes”, *Computers & Mathematics with
Applications* 78 (2019), 643–653.
[Author manuscript](https://arxiv.org/pdf/1712.05467).
[Published article](https://doi.org/10.1016/j.camwa.2018.09.009).

Use the target polygon's area centroid as origin and its outward normal as the
local z direction. The fitted graph is

    z = c0 + c1*x + c2*y + c3*x*x + c4*x*y + c5*y*y.

For every neighbouring cell, project its PLIC polygon onto the local x-y plane.
Let S_r contain the six integrals of (1, x, y, x², xy, y²), and let B_r be the
integral of the PLIC plane height over that same projection. Minimize

    E(c) = sum_r (S_r dot c - B_r)^2.

This implements equations (4), (8), (9) and (10) of the manuscript. Each cell
contributes one residual. When a cell has several coplanar polygon pieces,
sum their moments before constructing its row. Dividing each row by its area
would change the objective; this implementation does not do that. Signed edge
moments implement the same polynomial integrals as equation (7).

The constant coefficient remains a free unknown. The paraboloid is NOT forced
through the target centroid, and the target cell's volume fraction is NOT
constrained exactly by this least-squares fit.

The kernel normalizes all three coordinates by one length L, defaulting to the
square root of target polygon area. The OpenFOAM adapter supplies cbrt(cellVolume).
It solves the original rectangular least-squares problem using OpenFOAM's
`QRMatrix` with column scaling and column-pivoted Householder QR. This avoids
squaring the matrix condition number through explicit normal equations. The
column scaling preserves the minimizer. Jibben's paper
describes a 6-by-6 normal-equation solve; QR is an implementation choice here.

At local x=y=0, the sum of principal curvatures with respect to the specified
normal is

    kappa = -[2*c3*(1+c2²) + 2*c5*(1+c1²) - 2*c4*c1*c2]
              / [(1+c1²+c2²)^(3/2) * L].

The kernel stores coefficients for the normalized graph z/L. An outward-oriented
sphere has +2/R. This is the *sum* of principal curvatures, not half that sum.
The OpenFOAM adapter requires normals from alpha=1 toward alpha=0, so its output
has the usual OpenCFD convention K=-div(grad(alpha)/|grad(alpha)|).

Safeguards beyond the paper's basic fit:

- By default reject a stencil if any supplied normal has dot(n_r,n_target)<=0.05.
  The paper identifies failure when this dot product is nonpositive; the positive
  threshold is a configurable numerical guard, not a method prescribed there.
- Optional omission of oblique neighbours is available, with counts recorded by
  the kernel. Omission is a modified stencil and should be reported in studies.
- Reject nonplanar input, nonfinite coordinates, small projected target area,
  insufficient independent rows, and an ill-conditioned triangular QR factor.
- Keep the caller's fallback curvature on fit failure. Never label fallback values
  as successful paraboloid fits.

The condition diagnostic is ||R||_inf * ||R^-1||_inf after column equilibration
and pivoting. It is not the 2-norm condition number of the original matrix.
The residual diagnostic is max_r |S_r*c-B_r|/area_r, converted to physical length.
The kernel also returns the RMS volume residual in physical length cubed.

The paper's reported convergence depends on the upstream interface reconstruction.
A gradient-alpha normal estimator alone does not establish that accuracy.
