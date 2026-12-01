/*
 Copyright (C) 2014 Nicolas Mellado <nmellado0@gmail.com>
 Copyright (C) 2015 Gael Guennebaud <gael.guennebaud@inria.fr>

 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once
#include "../../defines.h"
#include "../concepts.h"

#include "../primitive/plane.h"  // used to define CovariancePlaneFit
#include "../tools/mean.h"       // used to define CovariancePlaneFit
#include "../tools/covariance.h" // used to define CovariancePlaneFit

#include <Eigen/Eigenvalues>

#define COVARIANCE_PLANE_FIT_REQUIREMENTS ProvidesPlane<T>
#define COVARIANCE_PLANE_DER_REQUIREMENTS ProvidesPlane<T>&& Is3D<DataPoint>

namespace Ponca
{

    /*!
        \brief Plane fitting procedure using only points position

        This class can also computes the surface variation measure introduced in
        \cite Pauly:2002:PSSimplification.

        \inherit Concept::FittingProcedureConcept

        \see Plane
    */
    template <class DataPoint, class _NFilter, typename T>
        requires COVARIANCE_PLANE_FIT_REQUIREMENTS
    class CovariancePlaneFitImpl : public T
    {
        PONCA_FITTING_DECLARE_DEFAULT_TYPES
        PONCA_FITTING_DECLARE_MATRIX_TYPE
    public:
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(CovariancePlaneFitImpl, covariancePlaneFit)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(CovariancePlaneFitImpl, tangentPlaneBasis)
        PONCA_FITTING_DECLARE_FINALIZE
        PONCA_FITTING_IS_SIGNED(false)

        /**************************************************************************/
        /* Results                                                                */
        /**************************************************************************/

        /*!
         * \brief Express a point in ambient space relatively to the tangent plane.
         *
         * Output vector is: [h, u, v]^T, where u, v are 2d coordinates on the plane,
         * and h the height of the sample.
         * \param _q Vector expressed in ambient space
         * \param _isPositionVector Indicate if the input vector `_q` is a position that is influenced by translations
         *        (e.g., in contrast to displacement or normal vectors)
         * \return Vector expressed in local tangent frame
         */
        PONCA_MULTIARCH inline VectorType worldToTangentPlane(const VectorType& _q,
                                                              bool _isPositionVector = true) const;

        /*!
         * \brief Transform a point from the tangent plane [h, u, v]^T to ambient space
         *
         * \param _q Vector expressed in local tangent frame
         * \param _isPositionVector Indicate if the input vector `_q` is a position that is influenced by translations
         *        (e.g., in contrast to displacement or normal vectors)
         * \return Vector expressed in ambient space
         */
        PONCA_MULTIARCH inline VectorType tangentPlaneToWorld(const VectorType& _q,
                                                              bool _isPositionVector = true) const;

        PONCA_MULTIARCH inline MatrixType tangentPlaneBasisMat() const;
    }; // class CovariancePlaneFitImpl

    /// \brief Helper alias for Plane fitting on 3D points using CovariancePlaneFitImpl
    //! [CovariancePlaneFit Definition]
    template <class DataPoint, class _NFilter, typename T>
    using CovariancePlaneFit = CovariancePlaneFitImpl<
        DataPoint, _NFilter,
        CovarianceBase<DataPoint, _NFilter, MeanPosition<DataPoint, _NFilter, Plane<DataPoint, _NFilter, T>>>>;
    //! [CovariancePlaneFit Definition]

    /*!
        \brief Internal generic class computing the derivatives of covariance plane fits
        \inherit Concept::FittingExtensionConcept

        \warning Defined in 3D only
    */
    template <class DataPoint, class _NFilter, int DiffType, typename T>
        requires COVARIANCE_PLANE_DER_REQUIREMENTS
    class CovariancePlaneDerImpl : public T
    {
        PONCA_FITTING_DECLARE_DEFAULT_TYPES
        PONCA_FITTING_DECLARE_MATRIX_TYPE
        PONCA_FITTING_DECLARE_DEFAULT_DER_TYPES
    private:
        VectorArray m_dNormal{VectorArray::Zero()}; /*!< \brief Derivatives of the hyper-plane normal */
        ScalarArray m_dDist{ScalarArray::Zero()};   /*!< \brief Derivatives of the MLS scalar field */

    public:
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS_DER(CovariancePlaneDerImpl, covariancePlaneDer)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS_DER(CovariancePlaneDerImpl, implicitPrimitiveDer)

        PONCA_MULTIARCH inline void init()
        {
            Base::init();

            // Reset vectors to avoid dirty sharing
            m_dNormal.setZero();
            m_dDist.setZero();
        }

        /*! \see Concept::FittingProcedureConcept::finalize() */
        PONCA_MULTIARCH [[nodiscard]] FIT_RESULT finalize();

        /**************************************************************************/
        /* Use results                                                            */
        /**************************************************************************/

        // \brief Returns the derivatives of the scalar field at the evaluation point
        //! \see method `#isSigned` of the fit to check if the sign is reliable
        PONCA_MULTIARCH [[nodiscard]] inline ScalarArray dPotential() const { return m_dDist; }

        /*! \brief Returns the derivatives of the primitive normal */
        PONCA_MULTIARCH [[nodiscard]] inline VectorArray dNormal() const { return m_dNormal; }

        PONCA_MULTIARCH [[nodiscard]] inline bool operator==(
            const CovariancePlaneDerImpl<DataPoint, _NFilter, DiffType, T>& _other) const
        {
            return Base::operator==(_other) && internal::isApprox(m_dNormal, _other.m_dNormal) &&
                   internal::isApprox(m_dDist, _other.m_dDist);
        }

    }; // class CovariancePlaneDer

    /// \brief Helper alias for Plane fitting on 3D points using CovariancePlaneFitImpl
    template <class DataPoint, class _NFilter, int DiffType, typename T>
    using CovariancePlaneDer = CovariancePlaneDerImpl<
        DataPoint, _NFilter, DiffType,
        CovarianceDer<DataPoint, _NFilter, DiffType, MeanPositionDer<DataPoint, _NFilter, DiffType, T>>>;

#include "covariancePlaneFit.hpp"

} // namespace Ponca
