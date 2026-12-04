/*
 Copyright (C) 2018 Nicolas Mellado <nmellado0@gmail.com>

 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once
#include "../../defines.h"
#include "../../Filters/concepts.h"
#include "../concepts.h"

#include "../extensions/weingarten.h"
#include "../utils.h"
#include "covariancePlaneFit.h"
#include "meanPlaneFit.h"

#define VARIFOLD_REQUIREMENTS                                                                                      \
    ProvidesTangentPlaneBasis<T>&& ProvidesPlane<T>&& ProvidesNormal<DataPoint>&& ProvidesWeightKernel<_NFilter>&& \
        KernelProvidesFirstOrderDerivative<typename _NFilter::WeightKernel>

namespace Ponca
{
    /*!
        \brief Weingarten map estimated from the approximate second fundamental form of a point cloud varifold
        [Buet 2022].

        \warning The kernel derivative is used as weight: kernels with vanishing derivative (e.g.
        ConstantWeightKernel) lead to an #UNDEFINED state.
    */
    template <class DataPoint, class _NFilter, typename T>
        requires VARIFOLD_REQUIREMENTS
    class VarifoldImpl : public MultipassStatus<DataPoint, _NFilter, T>
    {
        PONCA_FITTING_DECLARE_MULTIPASS_TYPES
        PONCA_FITTING_DECLARE_MATRIX_TYPE

        static constexpr int Dim = DataPoint::Dim;

    public:
        // Second fundamental form type, expressed in the tangent basis
        using TangentMatrix = Eigen::Matrix<Scalar, Dim - 1, Dim - 1>;

    protected:
        // Tangent plane data, cached after the first pass
        MatrixType m_P{MatrixType::Zero()};           // Tangent basis, rows
        VectorType m_planeNormal{VectorType::Zero()}; // Plane normal (m_P.row(0).transpose())

        // Accumulation
        MatrixType m_Bnum{MatrixType::Zero()};
        Scalar m_Bdenom{0};
        Scalar m_normalAgreement{0};

        // Results
        MatrixType m_B{MatrixType::Zero()};        // Second fundamental form (in ambient space)
        TangentMatrix m_II{TangentMatrix::Zero()}; // Second fundamental form (in the tangent basis)

    public:
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(VarifoldImpl, varifold)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(VarifoldImpl, tangentPlaneBasis)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(VarifoldImpl, firstFondamentalFormComponent)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(VarifoldImpl, secondFondamentalFormComponent)

        PONCA_FITTING_DECLARE_INIT_ADD_FINALIZE
        PONCA_MULTIARCH inline void startNewPass();

        PONCA_MULTIARCH [[nodiscard]] inline const MatrixType& secondFundamentalFormAmbient() const { return m_B; }

        /// \brief First fundamental form components: identity, as the tangent basis is orthonormal
        PONCA_MULTIARCH inline void firstFundamentalFormComponents(Scalar& E, Scalar& F, Scalar& G) const
            requires Is3D<DataPoint>
        {
            E = G = Scalar(1);
            F     = Scalar(0);
        }

        /// \brief Second fundamental form components, in the tangent basis
        PONCA_MULTIARCH inline void secondFundamentalFormComponents(Scalar& L, Scalar& M, Scalar& N) const
            requires Is3D<DataPoint>
        {
            L = m_II(0, 0);
            M = (m_II(0, 1) + m_II(1, 0)) / Scalar(2);
            N = m_II(1, 1);
        }

        PONCA_MULTIARCH [[nodiscard]] inline VectorType worldToTangentPlane(const VectorType& _q,
                                                                            bool _isPositionVector = true) const
        {
            // The normal might change, we reimplement this here
            return m_P * Base::getNeighborFrame().convertToLocalBasis(_q, _isPositionVector);
        }

        PONCA_MULTIARCH [[nodiscard]] inline VectorType tangentPlaneToWorld(const VectorType& _q,
                                                                            bool _isPositionVector = true) const
        {
            // The normal might change, we reimplement this here
            return Base::getNeighborFrame().convertToGlobalBasis(m_P.transpose() * _q, _isPositionVector);
        }

        PONCA_MULTIARCH [[nodiscard]] inline MatrixType tangentPlaneBasisMat() const { return m_P; }
    }; // class VarifoldImpl

    template <class DataPoint, class _NFilter, typename T>
    using Varifold = WeingartenCurvatureEstimator<
        DataPoint, _NFilter,
        FundamentalFormWeingartenEstimator<
            DataPoint, _NFilter, VarifoldImpl<DataPoint, _NFilter, CovariancePlaneFit<DataPoint, _NFilter, T>>>>;

    template <class DataPoint, class _NFilter, typename T>
    using OrientedVarifold = WeingartenCurvatureEstimator<
        DataPoint, _NFilter,
        FundamentalFormWeingartenEstimator<DataPoint, _NFilter,
                                           VarifoldImpl<DataPoint, _NFilter, MeanPlaneFit<DataPoint, _NFilter, T>>>>;

#include "varifolds.hpp"
} // namespace Ponca
