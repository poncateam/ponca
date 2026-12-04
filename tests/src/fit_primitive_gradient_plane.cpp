/*
 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

/*!
 * \file tests/src/fit_primitive_gradient_plane.cpp
 * \brief Test validity of PrimitiveGradientPlaneFit, stacked on top of a sphere fit
 *
 * Points are sampled on a sphere. At each evaluation point, the plane must:
 *  - pass through the evaluation point,
 *  - have the (normalized) gradient of the underlying sphere fit as normal,
 *  - for noise-free data, be the tangent plane of the sphere (normal = (p - c) / r),
 *  - provide an orthonormal tangent basis whose first axis is the normal.
 */

#include "../common/testing.h"
#include "../common/testUtils.h"

#include <Ponca/Fitting>

#include <vector>

using namespace std;
using namespace Ponca;

template <typename DataPoint, typename Fit, typename SphereFit>
void testFunction(bool _bAddPositionNoise = false, bool _bAddNormalNoise = false)
{
    using Scalar     = typename DataPoint::Scalar;
    using VectorType = typename DataPoint::VectorType;
    using MatrixType = typename Fit::MatrixType;

    // generate sampled sphere
    int nbPoints = Eigen::internal::random<int>(100, 1000);

    Scalar radius = Eigen::internal::random<Scalar>(1., 10.);

    Scalar analysisScale = Scalar(10.) * std::sqrt(Scalar(4. * M_PI) * radius * radius / nbPoints);
    Scalar centerScale   = Eigen::internal::random<Scalar>(1, 10000);
    VectorType center    = VectorType::Random() * centerScale;

    Scalar epsilon = testEpsilon<Scalar>();

    vector<DataPoint> vectorPoints(nbPoints);
    for (unsigned int i = 0; i < vectorPoints.size(); ++i)
        vectorPoints[i] = getPointOnSphere<DataPoint>(radius, center, _bAddPositionNoise, _bAddNormalNoise, false);

    // Quick testing is requested for coverage
    int size = QUICK_TESTS ? 1 : int(vectorPoints.size());

#ifdef NDEBUG
#    pragma omp parallel for
#endif
    for (int i = 0; i < size; ++i)
    {
        const VectorType& p = vectorPoints[i].pos();

        Fit fit;
        fit.setNeighborFilter({p, analysisScale});
        const FIT_RESULT res = fit.compute(vectorPoints);

        // Reference: the same sphere fit, without the plane on top
        SphereFit sphere;
        sphere.setNeighborFilter({p, analysisScale});
        VERIFY(sphere.compute(vectorPoints) == res);

        if (res != STABLE)
            continue;

        const VectorType n = fit.primitiveGradient(p);

        // The plane passes through the evaluation point
        VERIFY(std::abs(fit.potential(p)) < epsilon * radius);
        VERIFY(fit.project(p).isApprox(p, epsilon));

        // The plane normal is the normalized gradient of the sphere at the evaluation point
        VERIFY(n.isApprox(sphere.primitiveGradient(p).normalized(), epsilon));

        if (!_bAddPositionNoise && !_bAddNormalNoise)
        {
            // Without noise, normal and "true normal" must match
            const VectorType trueNormal = (p - center).normalized();
            VERIFY(n.dot(trueNormal) > Scalar(1) - epsilon);
            VERIFY(n.dot(vectorPoints[i].normal()) > Scalar(1) - epsilon);
        }
        else
        {
            // With noise, at least the same orientation
            VERIFY(n.dot(vectorPoints[i].normal()) > Scalar(0));
        }

        // Check basis (and that normal is the first component)
        const MatrixType B = fit.tangentPlaneBasisMat();
        VERIFY((B * B.transpose()).isApprox(MatrixType::Identity(), epsilon));
        VERIFY(std::abs(B.row(0).dot(n) - Scalar(1)) < epsilon);

        // The origin is the the evaluation point
        VERIFY(fit.worldToTangentPlane(p).isZero(epsilon * radius));

        // Verify functions are the inverses of each other
        const VectorType q = p + VectorType::Random() * radius;
        VERIFY(fit.tangentPlaneToWorld(fit.worldToTangentPlane(q)).isApprox(q, epsilon));
    }
}

template <typename Scalar, int Dim>
void callSubTests()
{
    using Point = PointPositionNormal<Scalar, Dim>;

    using WeightSmoothFunc   = DistWeightFilter<Point, SmoothWeightKernel<Scalar>>;
    using WeightConstantFunc = DistWeightFilter<Point, ConstantWeightKernel<Scalar>>;

    using SphereSmooth   = Basket<Point, WeightSmoothFunc, OrientedSphereFit>;
    using SphereConstant = Basket<Point, WeightConstantFunc, OrientedSphereFit>;

    using FitSmooth   = Basket<Point, WeightSmoothFunc, OrientedSphereFit, PrimitiveGradientPlaneFit>;
    using FitConstant = Basket<Point, WeightConstantFunc, OrientedSphereFit, PrimitiveGradientPlaneFit>;

    cout << "Testing with perfect sphere (oriented)..." << endl;
    for (int i = 0; i < g_repeat; ++i)
    {
        CALL_SUBTEST((testFunction<Point, FitSmooth, SphereSmooth>()));
        CALL_SUBTEST((testFunction<Point, FitConstant, SphereConstant>()));
    }
    cout << "Ok!" << endl;

    cout << "Testing with noise on position and normals..." << endl;
    for (int i = 0; i < g_repeat; ++i)
    {
        CALL_SUBTEST((testFunction<Point, FitSmooth, SphereSmooth>(true, true)));
        CALL_SUBTEST((testFunction<Point, FitConstant, SphereConstant>(true, true)));
    }
    cout << "Ok!" << endl;
}

int main(int argc, char** argv)
{
    if (!init_testing(argc, argv))
    {
        return EXIT_FAILURE;
    }

    cout << "Test PrimitiveGradientPlaneFit on a sphere..." << endl;

    callSubTests<float, 3>();
    callSubTests<double, 3>();
    callSubTests<long double, 3>();
}
