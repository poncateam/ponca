/*
 Copyright (C) 2018 Nicolas Mellado <nmellado0@gmail.com>

 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once
#include "../../defines.h"
#include "../concepts.h"

#include "../primitive/plane.h" // used to define MeanPlaneFit
#include "../tools/mean.h"      // used to define MeanPlaneFit

#define MEAN_PLANE_REQUIREMENTS ProvidesMeanPosition<T>&& ProvidesMeanNormal<T>&& ProvidesPlane<T>

namespace Ponca
{

    /*!
        \brief Plane fitting procedure computing the mean position and orientation
        from oriented points

        \inherit Concept::FittingProcedureConcept

        \see Plane

        \todo Add local frame computation to enable ProvidesTangentPlaneBasis
    */
    template <class DataPoint, class _NFilter, typename T>
        requires MEAN_PLANE_REQUIREMENTS
    class MeanPlaneFitImpl : public T
    {
        PONCA_FITTING_DECLARE_DEFAULT_TYPES
        PONCA_FITTING_DECLARE_MATRIX_TYPE
    protected:
        MatrixType m_planeBasis;

    public:
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(MeanPlaneFitImpl, meanPlaneFit)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(MeanPlaneFitImpl, tangentPlaneBasis)

        PONCA_FITTING_APIDOC_FINALIZE
        PONCA_MULTIARCH [[nodiscard]] inline FIT_RESULT finalize()
        {
            // handle specific configurations
            if (Base::finalize() == STABLE)
            {
                if (Base::plane().isValid())
                    Base::m_eCurrentState = CONFLICT_ERROR_FOUND;

                const VectorType n = (Base::m_sumN / Base::getWeightSum()).normalized();

                Base::setPlane(n, Base::barycenterLocal());
                m_planeBasis = Eigen::HouseholderQR<VectorType>(n).householderQ().transpose();
                if (m_planeBasis.row(0).dot(n) < Scalar(0))
                    m_planeBasis.template topRows<2>() *= Scalar(-1);
            }
            return Base::m_eCurrentState;
        }

        PONCA_MULTIARCH inline VectorType worldToTangentPlane(const VectorType& _q, bool _isPositionVector = true) const
        {
            return m_planeBasis * Base::getNeighborFrame().convertToLocalBasis(_q, _isPositionVector);
        }

        PONCA_MULTIARCH inline VectorType tangentPlaneToWorld(const VectorType& _q, bool _isPositionVector = true) const
        {
            // The basis is from QR decomposition, we have Q^-1 = Q^T.
            return Base::getNeighborFrame().convertToGlobalBasis(m_planeBasis.transpose() * _q, _isPositionVector);
        }

        PONCA_MULTIARCH inline MatrixType tangentPlaneBasisMat() const { return m_planeBasis; }

        PONCA_FITTING_IS_SIGNED(true)
    }; // class MeanPlaneFitImpl

    /// \brief Helper alias for Plane fitting on points using MeanPlaneFitImpl
    //! [MeanPlaneFit Definition]
    template <class DataPoint, class _NFilter, typename T>
    using MeanPlaneFit = MeanPlaneFitImpl<
        DataPoint, _NFilter,
        MeanNormal<DataPoint, _NFilter, MeanPosition<DataPoint, _NFilter, Plane<DataPoint, _NFilter, T>>>>;
    //! [MeanPlaneFit Definition]
} // namespace Ponca
