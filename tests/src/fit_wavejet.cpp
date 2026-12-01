/*
 Copyright (C) 2014 Nicolas Mellado <nmellado0@gmail.com>

 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

/*!
 * \file tests/src/fit_monge_patch.cpp
 * \brief Test validity of monge patch fitting procedure(s)
 */

#include "../common/testing.h"
#include "../common/testUtils.h"

#include <Ponca/Ponca>

#include <vector>
#include <fstream>

using namespace std;
using namespace Ponca;

template <typename DataPoint, typename Fit>
void testFunction(bool _bAddPositionNoise = false)
{
}

template <typename Scalar, int Dim>
void callSubTests()
{
    using Point = PointPositionNormal<Scalar, Dim>;

    using WeightSmoothFunc   = DistWeightFilter<Point, SmoothWeightKernel<Scalar>>;
    using WeightConstantFunc = DistWeightFilter<Point, ConstantWeightKernel<Scalar>>;

    using CovFitSmooth   = Basket<Point, WeightSmoothFunc, WaveJet>;
    using CovFitConstant = Basket<Point, WeightConstantFunc, WaveJet>;

    cout << "Testing with perfect plane..." << endl;
    for (int i = 0; i < g_repeat; ++i)
    {
        CALL_SUBTEST((testFunction<Point, CovFitSmooth>()));
        CALL_SUBTEST((testFunction<Point, CovFitConstant>()));
    }
    cout << "Ok!" << endl;

    cout << "Testing with plane noise on position" << endl;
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

    cout << "Test Monge Patch fitting for different baskets..." << endl;

    callSubTests<float, 3>();
    callSubTests<double, 3>();
    callSubTests<long double, 3>();
}
