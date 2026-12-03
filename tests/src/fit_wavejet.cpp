/*
 Copyright (C) 2014 Nicolas Mellado <nmellado0@gmail.com>

 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

/*!
 * \file tests/src/fit_wavejet.cpp
 * \brief Test validity of WaveJet curvatures (sign and values) on spheres
 */

#include "../common/testing.h"
#include "../common/testUtils.h"

#include <Ponca/Ponca>

#include <vector>

using namespace std;
using namespace Ponca;

template <typename DataPoint, typename Fit>
void testFunction(bool _bAddNoise = false)
{
    using Scalar     = typename DataPoint::Scalar;
    using VectorType = typename DataPoint::VectorType;

    const Scalar radius     = Eigen::internal::random<Scalar>(1, 10);
    const VectorType center = VectorType::Random() * Eigen::internal::random<Scalar>(1, 100);

    const int nbPoints = 20000;
    vector<DataPoint> points(nbPoints);
    for (auto& p : points)
    {
        // Noise (when requested) is applied on both positions and normals
        p = getPointOnSphere<DataPoint>(radius, center, _bAddNoise, _bAddNoise, false);
    }

    const Scalar t = Scalar(0.2) * radius;

    const Scalar relativeMean      = _bAddNoise ? Scalar(0.6) / radius : Scalar(0.02);
    const Scalar relativePrincipal = _bAddNoise ? Scalar(0.8) / radius : Scalar(0.02);
    const Scalar epsilonMean       = relativeMean / radius;
    const Scalar epsilonPrincipal  = relativePrincipal / radius;

    const int size = QUICK_TESTS ? 1 : 20;
    for (int s = 0; s < size; ++s)
    {
        const int i = Eigen::internal::random<int>(0, nbPoints - 1);

        Fit fit;
        fit.setNeighborFilter({points[i].pos(), t});
        VERIFY(fit.compute(points) == STABLE);

        const VectorType n0      = fit.tangentPlaneBasisMat().row(0).transpose();
        const bool outwardNormal = n0.dot(points[i].pos() - center) > Scalar(0);
        const Scalar k           = (outwardNormal ? Scalar(1) : Scalar(-1)) / radius;

        VERIFY(std::abs(fit.kMean() - k) < epsilonMean);
        VERIFY(std::abs(fit.kmin() - k) < epsilonPrincipal);
        VERIFY(std::abs(fit.kmax() - k) < epsilonPrincipal);
    }
}

template <typename Scalar, int Dim>
void callSubTests()
{
    using Point = PointPositionNormal<Scalar, Dim>;

    using WeightSmoothFunc   = DistWeightFilter<Point, SmoothWeightKernel<Scalar>>;
    using WeightConstantFunc = DistWeightFilter<Point, ConstantWeightKernel<Scalar>>;

    using CovFitSmooth   = Basket<Point, WeightSmoothFunc, WaveJet>;
    using CovFitConstant = Basket<Point, WeightConstantFunc, WaveJet>;

    cout << "Testing with perfect sphere..." << endl;
    for (int i = 0; i < g_repeat; ++i)
    {
        CALL_SUBTEST((testFunction<Point, CovFitSmooth>()));
        CALL_SUBTEST((testFunction<Point, CovFitConstant>()));
    }
    cout << "Ok!" << endl;

    cout << "Testing with noise on positions and normals..." << endl;
    for (int i = 0; i < g_repeat; ++i)
    {
        CALL_SUBTEST((testFunction<Point, CovFitSmooth>(true)));
        CALL_SUBTEST((testFunction<Point, CovFitConstant>(true)));
    }
    cout << "Ok!" << endl;
}

int main(int argc, char** argv)
{
    if (!init_testing(argc, argv))
    {
        return EXIT_FAILURE;
    }

    cout << "Test WaveJet fitting on spheres for different baskets..." << endl;

    callSubTests<float, 3>();
    callSubTests<double, 3>();
    callSubTests<long double, 3>();
}
