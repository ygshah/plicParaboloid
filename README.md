# Jibben-style PLIC paraboloid curvature for OpenCFD OpenFOAM v2606

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25763732.svg)](https://doi.org/10.5281/zenodo.25763732)

This package estimates interface curvature by fitting a paraboloid to
reconstructed PLIC polygons using polygon-integral least squares. It provides
an OpenFOAM library for solver integration and a post-processing utility for
existing geometric-VoF cases. See [method notes](docs/METHOD.md) and
[source references](docs/SOURCES.md) for the formulation and attribution.

## Build

Source your OpenCFD OpenFOAM v2606 installation and run the build script from
this directory:

```sh
source /path/to/OpenFOAM-v2606/etc/bashrc
./Allwmake
```

This builds `libplicParaboloid.so` and `plicParaboloidFoam` in the OpenFOAM
user library and application directories.

## Run on an existing case

Copy [the sample dictionary](examples/plicParaboloidDict) into the case's
`system` directory. It selects `isoAlpha` for interface reconstruction.
Run the utility on a three-dimensional case with saved volume-fraction and
velocity fields:

```sh
cp examples/plicParaboloidDict /path/to/case/system/
plicParaboloidFoam -case /path/to/case -latestTime -alpha alpha.water
```

The utility reads `U` by default and computes a flux from it when a saved
`phi` field is absent. Use `-U` or `-phi` to specify alternate field names.

Set `nAlphaSmoothCurvature` to the number of cell-to-face-to-cell smoothing
passes used for the fallback curvature. The default is zero. The transported
alpha field is used for interface reconstruction.

Set `writePlicPolygons true` to write the reconstructed polygons and fit
coefficients to `<case>/<time>/plicPolygons.vtk`. Parallel runs write the file
in each processor's time directory.

## Solver API

Use one object per mesh and call it again after alpha/reconstruction changes:

```cpp
#include "plicParaboloid.H"

Foam::plicParaboloid curvature(mesh, coefficients);
curvature.correctFromReconstruction(reconstruction, fallbackK);
const Foam::volScalarField& K = curvature.K();
```

`fallbackK` must have dimensions 1/length and belong to the same mesh. It remains
in place in pure cells and wherever polygon extraction or fitting fails.

To use your own PLIC polygons:

```cpp
Foam::List<Foam::plicParaboloidFit::InterfacePolygons> interfaces(mesh.nCells());
// For each reconstructed cell i:
// interfaces[i].polygons.setSize(numberOfCoplanarPieces);
// interfaces[i].polygons[p] = orderedVerticesOfPieceP;
// interfaces[i].normal = normalFromPhase1ToPhase0;
curvature.correctFromPolygons(interfaces, fallbackK);
```

Each piece must be a simple planar polygon with ordered vertices, either winding.
Pieces within one cell must be coplanar, have disjoint interiors, and use the same
normal. They are aggregated into a single observation. Do not pass overlapping
polygons or a self-intersecting vertex sequence. Self-intersection is an input
contract, not exhaustively checked by the kernel.

The direct polygon API supports multiple pieces. The OpenFOAM reconstruction
adapter supplies the polygons exposed by `reconstructionSchemes::surface()`.

## Output fields

| Field | Meaning |
|---|---|
| `plicParaboloidK` | Successful fits in reconstructed cells; supplied fallback elsewhere |
| `plicParaboloidStatus` | -1 inactive/no polygon; 0 successful; positive codes below |
| `plicParaboloidSamples` | Number of accepted cell rows (may be zero on an early geometry failure) |
| `plicParaboloidCondition` | Infinity-norm condition of scaled QR factor; zero if not reached |
| `plicParaboloidHeightResidual` | Maximum cell volume residual divided by projected area, in length units |
| `fallbackK` | Conventional finite-volume curvature supplied as the failure fallback |

| Status | Meaning |
|---|---|
| 1 | Invalid target geometry |
| 2 | Fewer than six accepted cells |
| 3 | Invalid/nonplanar geometry |
| 4 | Oblique or opposed normal in stencil |
| 5 | Rank-deficient system |
| 6 | Condition limit exceeded |
| 7 | Nonfinite numerical result |

Use `plicParaboloidStatus == 0` when measuring the fit's error. Also report
failure counts; excluding them without reporting would hide loss of method
coverage.

## Scope

- Three-dimensional planar PLIC geometry on regular or unstructured meshes.
- OpenFOAM 2-D meshes are not supported. Future support requires a separate
  three-coefficient curve fit for one-dimensional interface geometry.
- Point-sharing neighbouring cells, with the target included exactly once.
- Processor-boundary exchange uses OpenFOAM's native compact distribution map.
- Cyclic, processor-cyclic, AMI and other transformed coupled boundaries fail
  explicitly. Raw polygon coordinates need transform-aware exchange there.
- Physical boundary cells use available interior neighbours. There are no wall
  ghost polygons or contact-angle reconstruction. Failure retains the fallback.
- This is a callable library and utility; adding a dictionary entry alone does
  **not** replace stock `interfaceProperties` curvature.
- Face extension, balanced-force coupling and dynamic capillary validation remain
  solver integration work. See `docs/INTEGRATION.md` before changing surface tension.

The native stencil is rebuilt on each call for correctness as mesh connectivity
changes. A future optimization may cache it with proper topology invalidation.
No large-scale MPI timing or arbitrary polyhedral-mesh study has been performed.

License: GPL-3.0-or-later. See `COPYING`.

## Author

Yash Girish Shah

ORCID: https://orcid.org/0000-0002-8025-489X

## Citation

If you use this software in your research, please cite
the software using the metadata in [CITATION.cff](CITATION.cff)
and acknowledge the original method by Jibben et al. (2019).
