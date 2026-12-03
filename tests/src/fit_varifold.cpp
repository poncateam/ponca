/*
 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

/*!
 * \file tests/src/fit_varifold.cpp
 * \brief Test validity of the varifold curvature estimator (VarifoldImpl, Varifold, OrientedVarifold)
 */

#include "../common/testing.h"
#include "../common/testUtils.h"

#include <Ponca/Fitting>

#include <vector>

using namespace std;
using namespace Ponca;

template <typename DataPoint, typename Fit>
void testSphere(bool _inwardNormals, bool _bAddNoise = false)
{
    using Scalar     = typename DataPoint::Scalar;
    using VectorType = typename DataPoint::VectorType;

    const Scalar radius     = Eigen::internal::random<Scalar>(1, 10);
    const VectorType center = VectorType::Random() * Eigen::internal::random<Scalar>(1, 100);
    const Scalar sign       = _inwardNormals ? Scalar(-1) : Scalar(1);

    const int nbPoints = 20000;
    vector<DataPoint> points(nbPoints);
    for (auto& p : points)
    {
        // Noise (when requested) is applied on both positions and normals
        p = getPointOnSphere<DataPoint>(radius, center, _bAddNoise, _bAddNoise, false);
        p.normal() *= sign;
    }

    const Scalar t = Scalar(0.2) * radius;
    const Scalar k = sign / radius;

    const Scalar epsilonMean      = Scalar(0.15) / radius;
    const Scalar epsilonPrincipal = Scalar(0.4) / radius;

    const int size = QUICK_TESTS ? 1 : 20;
    for (int s = 0; s < size; ++s)
    {
        const int i = Eigen::internal::random<int>(0, nbPoints - 1);

        Fit fit;
        fit.setNeighborFilter({points[i].pos(), t});
        VERIFY(fit.compute(points) == STABLE);

        VERIFY(std::abs(fit.kMean() - k) < epsilonMean);
        VERIFY(std::abs(fit.kmin() - k) < epsilonPrincipal);
        VERIFY(std::abs(fit.kmax() - k) < epsilonPrincipal);
    }
}

template <typename Scalar>
void callSubTests()
{
    using Point = PointPositionNormal<Scalar, 3>;

    using SmoothFilter = DistWeightFilter<Point, SmoothWeightKernel<Scalar>>;
    using BumpFilter   = DistWeightFilter<Point, BumpWeightKernel<Scalar>>;

    using VarifoldSmooth         = Basket<Point, SmoothFilter, Varifold>;
    using OrientedVarifoldSmooth = Basket<Point, SmoothFilter, OrientedVarifold>;
    using VarifoldBump           = Basket<Point, BumpFilter, Varifold>;

    static_assert(ProvidesWeingartenMap<VarifoldSmooth>);
    static_assert(ProvidesTangentPlaneBasis<VarifoldSmooth>);
    static_assert(ProvidesPrincipalCurvatures<VarifoldSmooth>);
    static_assert(ProvidesPrincipalCurvatures<OrientedVarifoldSmooth>);

    cout << "Testing with sphere..." << endl;
    for (int i = 0; i < g_repeat; ++i)
    {
        CALL_SUBTEST((testSphere<Point, VarifoldSmooth>(false)));
        CALL_SUBTEST((testSphere<Point, VarifoldSmooth>(true)));
        CALL_SUBTEST((testSphere<Point, OrientedVarifoldSmooth>(false)));
        CALL_SUBTEST((testSphere<Point, OrientedVarifoldSmooth>(true)));
        CALL_SUBTEST((testSphere<Point, VarifoldBump>(false)));
    }
    cout << "Ok!" << endl;

    cout << "Testing with noisy sphere..." << endl;
    for (int i = 0; i < g_repeat; ++i)
    {
        CALL_SUBTEST((testSphere<Point, VarifoldSmooth>(false, true)));
        CALL_SUBTEST((testSphere<Point, VarifoldSmooth>(true, true)));
        CALL_SUBTEST((testSphere<Point, OrientedVarifoldSmooth>(false, true)));
        CALL_SUBTEST((testSphere<Point, OrientedVarifoldSmooth>(true, true)));
        CALL_SUBTEST((testSphere<Point, VarifoldBump>(false, true)));
    }
    cout << "Ok!" << endl;
}

int main(int argc, char** argv)
{
    if (!init_testing(argc, argv))
    {
        return EXIT_FAILURE;
    }

    cout << "Test varifold curvature estimation..." << endl;

    callSubTests<float>();
    callSubTests<double>();
    callSubTests<long double>();
}
