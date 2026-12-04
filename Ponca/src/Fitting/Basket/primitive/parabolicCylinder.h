/*
 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once

#include "../../defines.h"
#include "../concepts.h"

#include "../extensions/heightField.h"

#include <Eigen/Dense>

#define PARABOLIC_CYLINDER_REQUIREMENTS ProvidesHeightField<T>&& ProvidesTangentPlaneBasis<T>&& Is3D<DataPoint>

namespace Ponca
{
    /*!
     * \brief Parabolic cylinder primitive, defined as a height field over a tangent plane
     * [Ridel et al 2015]
     *
     * \f[
     *   f(\mathbf{q}) = c + \mathbf{l}^T\mathbf{q} + a\,(u^T\mathbf{q})^2,
     *   \quad \mathbf{q} = (u,v) \text{ in the tangent plane}
     * \f]
     */
    template <class DataPoint, class _NFilter, typename T>
        requires PARABOLIC_CYLINDER_REQUIREMENTS
    class ParabolicCylinder : public T
    {
        PONCA_FITTING_DECLARE_DEFAULT_TYPES

    public:
        using HeightFieldCoefficients = typename Base::HeightFieldCoefficients;
        using Vector2                 = Eigen::Matrix<Scalar, 2, 1>;

    protected:
        Scalar m_c{0};                 // Constant term
        Vector2 m_l{Vector2::Zero()};  // Linear term, in tangent plane coordinates
        Scalar m_a{0};                 // Quadratic coefficient along m_u 
        Vector2 m_u{Vector2::UnitX()}; // Unit bending direction, in tangent plane

    public:
        /*! \brief Default constructor */
        PONCA_MULTIARCH inline ParabolicCylinder() : Base() { init(); }

        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(ParabolicCylinder, parabolicCylinder)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(ParabolicCylinder, heightField)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(ParabolicCylinder, quadraticHeightField)

        PONCA_MULTIARCH inline void init()
        {
            Base::init();

            m_c = Scalar(0);
            m_l.setZero();
            m_a  = Scalar(0);
            m_u = Vector2::UnitX();
        }

        /*!
         * \brief Set the parabolic cylinder parameters
         * 
         * \param _c Constant term
         * \param _l Linear term, in tangent plane coordinates \f$(u,v)\f$
         * \param _a Quadratic coefficient along the bending direction
         * \param _eu Bending direction, in tangent plane coordinates (normalized internally, must be non-zero)
         */
        PONCA_MULTIARCH inline void setParabolicCylinder(Scalar _c, const Vector2& _l, Scalar _a, const Vector2& _eu)
        {
            m_c  = _c;
            m_l  = _l;
            m_a  = _a;
            m_u = _eu.normalized();

            HeightFieldCoefficients coeffs;
            coeffs << m_a * m_u(0) * m_u(0), m_a * m_u(1) * m_u(1), Scalar(2) * m_a * m_u(0) * m_u(1), m_l(0),
                m_l(1), m_c;
            Base::setQuadric(coeffs);
        }

        PONCA_MULTIARCH [[nodiscard]] inline bool operator==(
            const ParabolicCylinder<DataPoint, _NFilter, T>& _other) const
        {
            return Base::operator==(_other) && internal::isApprox(m_c, _other.m_c) &&
                   internal::isApprox(m_l, _other.m_l) && internal::isApprox(m_a, _other.m_a) &&
                   internal::isApprox(m_u, _other.m_u);
        }

    private:
        PONCA_MULTIARCH [[nodiscard]] inline VectorType tangentToWorld(const Vector2& _d) const
        {
            VectorType local;
            local(0)                       = Scalar(0); // height
            local.template bottomRows<2>() = _d;
            return Base::tangentPlaneToWorld(local, false);
        }
    }; // class ParabolicCylinder

} // namespace Ponca
