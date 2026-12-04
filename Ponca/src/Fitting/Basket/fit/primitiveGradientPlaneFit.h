/*
 Copyright (C) 2021 aniket agarwalla <aniketagarwalla37@gmail.com>

 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once
#include "../../defines.h"
#include "../concepts.h"

#include "../primitive/plane.h" // used to define PrimitiveGradientPlaneFit

#include <Eigen/Dense>
#include <type_traits>

#define PRIMITIVE_GRADIENT_PLANE_FIT_REQUIREMENTS ProvidesPlane<T>

namespace Ponca
{
    /*!
        \brief Plane passing through the evaluation point, whose normal is the gradient of a previously fitted
        primitive (e.g. a sphere) at the evaluation point.

        The primitive providing the gradient must be the layer below the Plane, as set up by the
        PrimitiveGradientPlaneFit alias: `Plane` shadows `primitiveGradient()`, so the gradient is queried
        on `Plane::Base`.

        \see Plane
    */
    template <class DataPoint, class _NFilter, typename T>
        requires PRIMITIVE_GRADIENT_PLANE_FIT_REQUIREMENTS
    class PrimitiveGradientPlaneFitImpl : public T
    {
        PONCA_FITTING_DECLARE_DEFAULT_TYPES
        PONCA_FITTING_DECLARE_MATRIX_TYPE

        using GradientProvider = Base::Base;

        // Checked here rather than in the requirements, because Base::Base is protected
        static_assert(std::is_same_v<Base, Plane<DataPoint, _NFilter, GradientProvider>>,
                      "PrimitiveGradientPlaneFitImpl must be stacked directly on top of a Plane");
        static_assert(ProvidesImplicitPrimitive<GradientProvider>,
                      "PrimitiveGradientPlaneFit: the fit below the Plane must provide an implicit primitive");

    protected:
        MatrixType m_planeBasis;

    public:
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(PrimitiveGradientPlaneFitImpl, primitiveGradientPlaneFit)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(PrimitiveGradientPlaneFitImpl, tangentPlaneBasis)
        PONCA_FITTING_DECLARE_FINALIZE
        PONCA_FITTING_IS_SIGNED(false)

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
    }; // class PrimitiveGradientPlaneFitImpl

    /// \brief Helper alias: plane fitted from the gradient of the primitive fitted by T (e.g. OrientedSphereFit)
    //! [PrimitiveGradientPlaneFit Definition]
    template <class DataPoint, class _NFilter, typename T>
    using PrimitiveGradientPlaneFit = PrimitiveGradientPlaneFitImpl<DataPoint, _NFilter, Plane<DataPoint, _NFilter, T>>;
    //! [PrimitiveGradientPlaneFit Definition]

#include "primitiveGradientPlaneFit.hpp"

} // namespace Ponca
