/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Yash Girish Shah
-------------------------------------------------------------------------------
License
    This file is part of plicParaboloid, an extension for OpenFOAM.

    plicParaboloid is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    plicParaboloid is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License

    for more details.

    You should have received a copy of the GNU General Public License
    along with plicParaboloid. If not, see <http://www.gnu.org/licenses/>.

    SPDX-License-Identifier: GPL-3.0-or-later

Namespace
    Foam::plicParaboloidFit

Description
    OpenFOAM-native polygon-integral paraboloid fitting and curvature
    evaluation after Jibben, Carlson and Francois (2019).

    Reference:
    \verbatim
        Z. Jibben, N. N. Carlson and M. M. Francois,
        A paraboloid fitting technique for calculating curvature from
        piecewise-linear interface reconstructions on 3D unstructured meshes,
        Computers & Mathematics with Applications, 78 (2019), 643-653.
        doi:10.1016/j.camwa.2018.09.009
    \endverbatim

\*---------------------------------------------------------------------------*/

#include "plicParaboloidFit.H"
#include "DynamicList.H"
#include "IOstreams.H"
#include "QRMatrix.H"
#include "scalarMatrices.H"

#include <algorithm>
#include <cmath>

namespace Foam
{
namespace plicParaboloidFit
{

Istream& operator>>(Istream& is, InterfacePolygons& interface)
{
    is >> interface.normal >> interface.polygons;
    return is;
}


Ostream& operator<<(Ostream& os, const InterfacePolygons& interface)
{
    os << interface.normal << token::SPACE << interface.polygons;
    return os;
}


bool operator==
(
    const InterfacePolygons& lhs,
    const InterfacePolygons& rhs
)
{
    return lhs.normal == rhs.normal && lhs.polygons == rhs.polygons;
}


bool operator!=
(
    const InterfacePolygons& lhs,
    const InterfacePolygons& rhs
)
{
    return !(lhs == rhs);
}


const char* statusName(Status s)
{
    switch (s)
    {
        case success: return "success";
        case invalidTarget: return "invalidTarget";
        case tooFewCells: return "tooFewCells";
        case badGeometry: return "badGeometry";
        case obliqueStencil: return "obliqueStencil";
        case rankDeficient: return "rankDeficient";
        case illConditioned: return "illConditioned";
        default: return "nonFinite";
    }
}


bool finite(const vector& a)
{
    return
        std::isfinite(a.x())
     && std::isfinite(a.y())
     && std::isfinite(a.z());
}


bool unit(const vector& a, vector& n)
{
    const scalar magnitude = mag(a);

    if (!finite(a) || !std::isfinite(magnitude) || magnitude <= 0)
    {
        return false;
    }

    n = a / magnitude;
    return true;
}

// * * * * * * * * * * * * * * * Geometry Functions * * * * * * * * * * * //

void frame
(
    const vector& n,
    vector& e1,
    vector& e2
)
{
    vector axis(1, 0, 0);

    // Choose the axis least aligned with the normal to avoid near-zero cross products with the normal.
    if
    (
        mag(n.y()) <= mag(n.x())
     && mag(n.y()) <= mag(n.z())
    )
    {
        axis = vector(0, 1, 0);
    }
    else if (mag(n.z()) <= mag(n.x()))
    {
        axis = vector(0, 0, 1);
    }

    e1 = axis ^ n;
    e1 /= mag(e1);
    e2 = n ^ e1;
}

// Signed triangle centroid: also valid for simple concave planar polygons.
bool centroid
(
    const InterfacePolygons& interface,
    point& center,
    scalar& area
)
{
    vector n;

    if (!unit(interface.normal, n) || interface.polygons.empty())
    {
        return false;
    }

    point ref(point::zero);
    vector total(vector::zero);
    area = 0.0;

    forAll(interface.polygons, polygoni)
    {
        const pointField& p = interface.polygons[polygoni];

        if (p.size() < 3)
        {
            // Return false if the polygon is not at least a triangle.
            return false;
        }

        if (polygoni == 0)
        {
            // reference point for centroid calculation; can be any vertex of the first polygon. The reference stays the same for all polygons in the interface.
            ref = p[0];
        }

        scalar areai = 0;
        // Signed area-weighted center offset from ref.
        vector centeri(vector::zero);
        const point anchori = p[0];

        for (label j = 1; j + 1 < p.size(); ++j)
        {
            const scalar triangleArea =
                0.5 * (((p[j] - anchori) ^ (p[j + 1] - anchori)) & n);
            areai += triangleArea;
            centeri +=
                ((anchori - ref) + (p[j] - ref) + (p[j + 1] - ref))
              * (triangleArea / 3);
        }

        total += centeri * (areai > 0 ? 1 : -1); // Multiply by sign of area to remove the effect of current polygon orientation on the centroid calculation, when adding to another disjoint polygon's centroid.
        area += mag(areai);
    }

    center = ref + total / area;

    return finite(center) && std::isfinite(area);
}

// Exact integrals of [1,x,y,x^2,xy,y^2] over a projected polygon.
bool moments
(
    const pointField& p,
    const point& origin,
    const vector& e1,
    const vector& e2,
    scalar L,
    FixedList<scalar, 6>& m
)
{
    m.fill(0);

    if (p.size() < 3)
    {
        return false;
    }

    forAll(p, i)
    {
        const vector a = (p[i] - origin) / L,
                  b = (p[(i + 1) % p.size()] - origin) / L;
        const scalar x = a & e1;
        const scalar y = a & e2;
        const scalar u = b & e1;
        const scalar v = b & e2;
        const scalar d = x * v - u * y;
        m[0] += d / 2.0;
        m[1] += (x + u) * d / 6.0;
        m[2] += (y + v) * d / 6.0;
        // This shoelace form of integral(x^2 dA) equals Eq. (7)'s edge form:
        // their per-edge difference, u^3*v - x^3*y, telescopes to zero.
        // By symmetry, the same applies to m[5] as well.
        m[3] += (x * x + x * u + u * u) * d / 12.0;
        m[4] += (2.0 * x * y + x * v + u * y + 2.0 * u * v) * d / 24.0;
        m[5] += (y * y + y * v + v * v) * d / 12.0;
    }

    if (m[0] < 0)
    {
        forAll(m, i)
        {
            m[i] = -m[i];
        }
    }

    forAll(m, i)
    {
        if (!std::isfinite(m[i]))
        {
            return false;
        }
    }

    return m[0] > 0;
}

// * * * * * * * * * * * * * * Least-Squares Solver * * * * * * * * * * * //

namespace
{

// Infinity-norm condition number of a nonsingular 6-by-6 upper-triangular
// matrix. The caller is responsible for validating the diagonal first.
scalar conditionNumber(const scalarRectangularMatrix& R)
{
    scalar rNorm = 0;
    FixedList<scalar, 6> inverseRowSum(Zero);

    forAll(inverseRowSum, i)
    {
        scalar rowSum = 0;

        forAll(inverseRowSum, j)
        {
            rowSum += mag(R(i, j));
        }

        rNorm = max(rNorm, rowSum);
    }

    for (label col = 0; col < 6; ++col)
    {
        FixedList<scalar, 6> x(Zero);

        for (label i = 5; i >= 0; --i)
        {
            scalar value = (i == col ? 1 : 0);

            for (label j = i + 1; j < 6; ++j)
            {
                value -= R(i, j) * x[j];
            }

            x[i] = value / R(i, i);
            inverseRowSum[i] += mag(x[i]);
        }
    }

    const UList<scalar> rowSums(inverseRowSum.data(), inverseRowSum.size());
    return rNorm * Foam::max(rowSums);
}

} // End anonymous namespace

// OpenFOAM's QRMatrix supplies Householder QR with column pivoting. Column
// equilibration improves scaling without changing Jibben's unweighted
// objective.
Status solve
(
    const UList<FixedList<scalar, 6>>& rows,
    const UList<scalar>& rhsValues,
    const Options& opt,
    FixedList<scalar, 6>& coefficients,
    scalar& condition
)
{
    const label nRows = rows.size();
    FixedList<scalar, 6> scale;

    scalarRectangularMatrix matrix(nRows, 6, Zero);
    scalarField rhs(nRows, Zero);

    // Copy rows and rhsValues into matrix and rhs, respectively.
    forAll(rows, i)
    {
        rhs[i] = rhsValues[i];

        forAll(rows[i], j)
        {
            matrix(i, j) = rows[i][j];
        }
    }

    // Scale matrix columns by the column norm to improve conditioning
    forAll(scale, j)
    {
        const scalar columnScale = matrix.columnNorm(j);

        if (!(columnScale > 0) || !std::isfinite(columnScale))
        {
            return rankDeficient;
        }

        scale[j] = columnScale;

        // Scale the jth column of the matrix to improve conditioning.
        forAll(rows, i)
        {
            matrix(i, j) /= columnScale;
        }
    }

    typedef QRMatrix<scalarRectangularMatrix> QR;
    QR qr(matrix, QR::modes::ECONOMY, QR::outputs::BOTH_QR, QR::pivoting::TRUE);
    const scalarRectangularMatrix& R = qr.R();

    forAll(scale, i)
    {
        if (
            !std::isfinite(R(i, i))
           || mag(R(i, i)) <= opt.rankTolerance
           )
        {
            return rankDeficient;
        }
    }

    condition = conditionNumber(R);

    if (!std::isfinite(condition))
    {
        return nonFinite;
    }

    if (condition > opt.maxCondition)
    {
        return illConditioned;
    }

    const tmp<scalarField> tPivoted = qr.solve(rhs);
    const scalarField& pivoted = tPivoted();
    const labelList& permutation = qr.p();

    forAll(coefficients, i)
    {
        coefficients[permutation[i]] = pivoted[i] / scale[permutation[i]];
    }

    for (scalar value : coefficients)
    {
        if (!std::isfinite(value))
        {
            return nonFinite;
        }
    }

    return success;
}

// * * * * * * * * * * * * * * Curvature Evaluation * * * * * * * * * * * //

// Stencil contains the target at index target, exactly once. No duplicated
// mesh-cell interfaces.
template<class InterfaceList>
Result fitImpl
(
    const InterfaceList& interfaces,
    label target,
    scalar lengthScale,
    const Options& opt
)
{
    Result out;

    if
    (
        target < 0
     || target >= interfaces.size()
     || !centroid(interfaces[target], out.origin, out.area)
     || !unit(interfaces[target].normal, out.normal)
    )
    {
        return out;
    }

    out.lengthScale = lengthScale > 0 ? lengthScale : std::sqrt(out.area);
    const scalar L = out.lengthScale;

    if (!std::isfinite(L) || L <= 0)
    {
        return out;
    }

    frame(out.normal, out.e1, out.e2);
    DynamicList<FixedList<scalar, 6>> rows(interfaces.size());
    DynamicList<scalar> rhs(interfaces.size());
    const scalar minNormalDot = std::max(scalar(0), opt.minNormalDot);

    forAll(interfaces, r)
    {
        const InterfacePolygons& interface = interfaces[r];
        vector n;

        if (!unit(interface.normal, n) || interface.polygons.empty())
        {
            out.status = badGeometry;

            return out;
        }

        const scalar nz = n & out.normal;

        if (nz <= minNormalDot)
        {
            ++out.rejectedCells;

            if (opt.rejectObliqueStencil || r == target)
            {
                out.status = obliqueStencil;

                return out;
            }

            continue;
        }

        if (interface.polygons[0].empty())
        {
            out.status = badGeometry;

            return out;
        }

        const point p0 = interface.polygons[0][0];
        const scalar b0 = (n & ((p0 - out.origin) / L)) / nz;
        const scalar b1 = -(n & out.e1) / nz;
        const scalar b2 = -(n & out.e2) / nz;
        FixedList<scalar, 6> sum{ { 0, 0, 0, 0, 0, 0 } };

        forAll(interface.polygons, polygoni)
        {
            const pointField& p = interface.polygons[polygoni];

            forAll(p, pointi)
            {
                const point& q = p[pointi];

                if (!finite(q)
                    || std::abs(n & ((q - p0) / L)) > opt.planeTolerance)
                {
                    out.status = badGeometry;

                    return out;
                }
            }

            FixedList<scalar, 6> m;

            if (!moments(p, out.origin, out.e1, out.e2, L, m))
            {
                out.status = badGeometry;

                return out;
            }

            for (label j = 0; j < 6; ++j)
            {
                sum[j] += m[j];
            }
        }

        if (sum[0] <= opt.minArea)
        {
            ++out.rejectedCells;

            if (r == target)
            {
                out.status = invalidTarget;

                return out;
            }

            continue;
        }

        rows.append(sum);
        rhs.append(b0 * sum[0] + b1 * sum[1] + b2 * sum[2]);
    }

    out.usedCells = rows.size();

    if (rows.size() < 6)
    {
        out.status = tooFewCells;

        return out;
    }

    out.status = solve(rows, rhs, opt, out.coefficients, out.condition);

    if (out.status != success)
    {
        return out;
    }

    const auto& c = out.coefficients;
    const scalar den = 1 + c[1] * c[1] + c[2] * c[2];
    out.curvature =
        -
        (
            2 * c[3] * (1 + c[2] * c[2])
          + 2 * c[5] * (1 + c[1] * c[1])
          - 2 * c[4] * c[1] * c[2]
        )
       /(den * std::sqrt(den) * L);
    scalar residualNorm = 0;

    for (label i = 0; i < label(rows.size()); ++i)
    {
        scalar d = -rhs[i];

        for (label j = 0; j < 6; ++j)
        {
            d += rows[i][j] * c[j];
        }

        residualNorm = std::hypot(residualNorm, d);
        out.maxHeightResidual =
            max(out.maxHeightResidual, std::abs(d) / rows[i][0] * L);
    }

    out.rmsVolumeResidual =
        residualNorm / std::sqrt(scalar(rows.size())) * L * L * L;

    if (!std::isfinite(out.curvature) || !std::isfinite(out.rmsVolumeResidual))
    {
        out.status = nonFinite;
    }

    return out;
}


Result fit
(
    const UList<InterfacePolygons>& interfaces,
    label target,
    scalar lengthScale,
    const Options& opt
)
{
    return fitImpl(interfaces, target, lengthScale, opt);
}


Result fit
(
    const UIndirectList<InterfacePolygons>& interfaces,
    label target,
    scalar lengthScale,
    const Options& opt
)
{
    return fitImpl(interfaces, target, lengthScale, opt);
}

} // End namespace plicParaboloidFit
} // End namespace Foam

// ************************************************************************* //
