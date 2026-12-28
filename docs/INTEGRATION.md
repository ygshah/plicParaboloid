# Integrating the routines with a VOF solver

## Compilation

In your solver's Make/options, add the source library's `lnInclude` directory to
EXE_INC and `-L$(FOAM_USER_LIBBIN) -lplicParaboloid` to EXE_LIBS. Run the package's
Allwmake first. Construct `plicParaboloid` with your fvMesh and coefficients
dictionary, and retain the object while advancing the solution.

## Reconstruction source

The preferred path for studying curvature independently is:

1. Reconstruct the VOF interface using the solver's existing accurate method.
2. Extract ordered polygon vertices and a phase-1-to-phase-0 normal for each cell.
3. Pass those data to `correctFromPolygons` with your existing curvature as fallback.
4. Inspect `status`, `samples`, `condition` and `heightResidual` alongside K.

Supply one `plicParaboloidFit::InterfacePolygons` entry per local mesh cell. Its `polygons`
member contains one `pointField` per coplanar piece, and its `normal` member is
the phase-1-to-phase-0 normal. Leave the polygon list empty for pure cells. The
adapter assembles and communicates the stencil itself; do not pre-duplicate
remote polygons in the local list. Global coordinates must be used for all
polygon vertices, even on a decomposed mesh.

The adapter rebuilds stencils per call. All processors must call
`correctFromReconstruction` or `correctFromPolygons` in the same collective
order, even if a processor currently has no interface cells.

## Curvature sign

The library's normals point out of phase 1. A phase-1 spherical droplet therefore
has K=+2/R. The OpenFOAM adapter normalizes and negates
`reconstructionSchemes::normal()` to obtain the outward normal.

If your existing reconstruction exports a face-area vector from high alpha to
low alpha, that direction is suitable. If it exports grad(alpha), negate it.
Do not apply an extra factor of 1/2 when using this curvature for capillary pressure.

## Surface-tension integration is a separate operation

The inspected v2606 `interfaceProperties::calculateK()` forms K from negative
divergence of the alpha-gradient normal. Its `surfaceTensionForce()` interpolates
sigmaK to faces and multiplies by snGrad(alpha). The class's curvature member is
private; the standalone library does not silently modify it.

For a custom solver, call this library after current-time interface reconstruction
and before forming capillary force. Use the existing solver K as fallback.
To replace native interfaceProperties behaviour, create a user-owned modified
interface-properties class (with a unique class/library name) or explicitly
construct your solver's capillary face term from the returned curvature. This
package does not provide a runtime-selection entry in stock interfaceProperties.

A mixed-cell curvature estimate does not by itself define a suitable face
curvature. A force stencil can touch pure cells. Here `plicParaboloidK` contains the
conventional fallback in those cells, so simply interpolating it mixes the two
estimators. Before assessing capillary dynamics:

- Extend accepted interface curvature to the cells needed by the face-force stencil,
  or construct a face curvature directly from interface information.
- Preserve consistency of the pressure-gradient and surface-tension discretizations.
- Decide how to treat failed fits and discontinuities between reconstructed sheets.
- Supply contact-angle-aware geometry at walls when that physics is present.

No extension, wall ghost geometry or pressure-force balance is claimed here.
A static-droplet pressure-jump/spurious-current test and a capillary-wave test are
necessary after the actual solver integration.

## Geometry and mesh restrictions

The mathematical moment routine accepts simple convex or concave planar polygons.
Several disjoint coplanar pieces may be supplied per cell; they contribute one
summed residual. Overlaps must not be passed as separate pieces.

`correctFromReconstruction` uses the polygons supplied by the selected OpenFOAM
reconstruction scheme. Use `correctFromPolygons` when an external reconstruction
must supply several disjoint pieces for one cell.

The processor map streams `InterfacePolygons` objects in global coordinates.
Cyclic/AMI and processor-cyclic patches are explicitly rejected because the
coordinate and normal transforms have not been implemented. Non-coupled physical
boundaries do not receive fabricated PLIC data; the stencil can fail there.

The utility requires three geometric dimensions. A one-cell-thick 2-D case with
empty patches needs a different three-coefficient curve-fitting formulation.
