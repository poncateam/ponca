/*
 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once
#include "../../defines.h"
#include "../concepts.h"

#include "../primitive/parabolicCylinder.h"
#include "./mongePatch.h"
#include "./covariancePlaneFit.h"
#include "../extensions/heightField.h"
#include "../extensions/weingarten.h"
#include "../utils.h"

#include PONCA_MULTIARCH_INCLUDE_STD(cmath)

#include <Eigen/Dense>

#define PARABOLIC_CYLINDER_FIT_REQUIREMENTS \
    ProvidesImplicitPrimitive<T>&& ProvidesMongePatch<T>&& ProvidesParabolicCylinder<T>&& Is3D<DataPoint>

namespace Ponca
{
    /*!
     * \brief Fit a ParabolicCylinder on points (PC-MLS)
     */
    template <class DataPoint, class _NFilter, typename T>
        requires PARABOLIC_CYLINDER_FIT_REQUIREMENTS
    class ParabolicCylinderFitImpl : public MultipassStatus<DataPoint, _NFilter, T>
    {
        PONCA_FITTING_DECLARE_MULTIPASS_TYPES

    public:
        using HeightFieldCoefficients = typename Base::HeightFieldCoefficients;
        using Matrix2                 = Eigen::Matrix<Scalar, 2, 2>;
        using Vector2                 = typename Base::Vector2;

    private:
        using SampleMatrix = Eigen::Matrix<Scalar, 6, 6>;

    protected:
        SampleMatrix m_A;
        HeightFieldCoefficients m_b;

        HeightFieldCoefficients m_fullQuadric;
        Scalar m_alpha{0}; 

    public:
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(ParabolicCylinderFitImpl, parabolicCylinderFit)
        PONCA_FITTING_DECLARE_INIT_ADD_FINALIZE

        PONCA_MULTIARCH [[nodiscard]] inline Scalar alpha() const { return m_alpha; }

        PONCA_MULTIARCH [[nodiscard]] inline const HeightFieldCoefficients& fullQuadricCoefficients() const
        {
            return m_fullQuadric;
        }

        PONCA_MULTIARCH [[nodiscard]] inline bool operator==(
            const ParabolicCylinderFitImpl<DataPoint, _NFilter, T>& _other) const
        {
            return Base::operator==(_other) && internal::isApprox(m_A, _other.m_A) &&
                   internal::isApprox(m_b, _other.m_b) && internal::isApprox(m_alpha, _other.m_alpha);
        }
    }; 

    template <class DataPoint, class _NFilter, typename T>
    using ParabolicCylinderFit = WeingartenCurvatureEstimator<
        DataPoint, _NFilter,
        FundamentalFormWeingartenEstimator<
            DataPoint, _NFilter,
            ParabolicCylinderFitImpl<
                DataPoint, _NFilter,
                MongePatch<DataPoint, _NFilter,
                           ParabolicCylinder<
                               DataPoint, _NFilter,
                               QuadraticHeightField<
                                   DataPoint, _NFilter,
                                   HeightField<DataPoint, _NFilter, CovariancePlaneFit<DataPoint, _NFilter, T>>>>>>>>;
#include "parabolicCylinderFit.hpp"

} // namespace Ponca
