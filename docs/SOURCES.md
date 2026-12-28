# Source references inspected

## Method

Jibben, Carlson and Francois (2019), *Computers & Mathematics with Applications*
78, 643–653. DOI: [10.1016/j.camwa.2018.09.009](https://doi.org/10.1016/j.camwa.2018.09.009).

The implementation was developed from equations (3)–(11) in the
[author manuscript](https://arxiv.org/pdf/1712.05467), particularly the grouped
polygon residual for non-convex-cell subdivisions. It is an independent
implementation, not a port of author-supplied source code.

## OpenCFD OpenFOAM v2606

Official [release page](https://www.openfoam.com/news/main-news/openfoam-v2606).
Official [source tag](https://gitlab.com/openfoam/core/openfoam/-/tree/OpenFOAM-v2606).

All paths below are relative to that tag:

| Source | Interface/behaviour used |
|---|---|
| `src/transportModels/geometricVoF/reconstructionSchemes/reconstructionSchemes.H` | Reconstructed surface and normal interfaces |
| `src/transportModels/geometricVoF/reconstructionSchemes/reconstructionSchemes.C` | Surface polygon assembly and mesh-cell addressing |
| `src/transportModels/geometricVoF/Make/files` | Library name libgeometricVoF |
| `src/finiteVolume/fvMesh/extendedStencil/cellToCell/globalIndexStencils/CPCCellToCellStencil.H` | Point-connected cell stencil; target first |
| `src/finiteVolume/fvMesh/extendedStencil/cellToCell/extendedCentredCellToCellStencil.H` | map() and stencil() accessors |
| `src/finiteVolume/fvMesh/extendedStencil/cellToCell/extendedCentredCellToCellStencil.C` | Native compact global-to-local distribution map |
| `src/finiteVolume/fvMesh/extendedStencil/cellToCell/globalIndexStencils/cellToCellStencil.C` | Global cell and boundary-face numbering |
| `src/transportModels/interfaceProperties/interfaceProperties.H` | Curvature member and public interface |
| `src/transportModels/interfaceProperties/interfaceProperties.C` | K sign, face capillary-force construction, and the alpha smoothing and finite-volume curvature adapted in `applications/plicParaboloidFoam/createFields.H` |
| `src/OpenFOAM/matrices/QRMatrix/QRMatrix.H` | Pivoted Householder QR interface, factors and least-squares solve |
| `src/OpenFOAM/matrices/QRMatrix/QRMatrix.C` | Pivot bookkeeping and least-squares implementation |

API documentation pages returned access errors during development; the source
files above were obtained directly from the official tagged GitLab repository.
The complete src archive supplied the real headers used for object compilation.
