/*
This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once

#include "../../defines.h"
#include "../concepts.h"

#include "../../../Common/Solver/Eigen2x2Solver.h"

#define FUNDAMENTAL_FORM_WEINGARTEN_ESTIMATOR_REQUIREMENTS \
    ProvidesFirstFondamentalFormComponents<T>&& ProvidesSecondFondamentalFormComponents<T>&& Is3D<DataPoint>
#define NORMAL_DERIVATIVE_WEINGARTEN_ESTIMATOR_REQUIREMENTS Is3D<DataPoint>&& ProvidesSpaceDerivative<T>
#define WIENGARTEN_CURVATURE_ESTIMATOR_REQUIREMENTS \
    ProvidesTangentPlaneBasis<T>&& ProvidesWeingartenMap<T>&& Is3D<DataPoint>

namespace Ponca
{
    /*!
        \brief Compute a Weingarten map from fundamental forms.

        The Weingarten map is defined in its matrix form as
        \f[ \text{W} = -\text{F}_\text{I}^{-1}\text{F}_\text{II}, \f]
        with \f$\text{F}_\text{I}, \text{F}_\text{II}\f$ the first and second fundamental forms,
        respectively.

        \note \f$\text{F}_\text{I}^{-1}\text{F}_\text{II}\f$ is the classical shape operator, which equals
        \f$-dN\f$. It is negated to follow the convention of the other curvature estimators of Ponca
        (\f$\text{W} = dN\f$, eg. NormalDerivativeWeingartenEstimator): a sphere with outward normals has positive
        curvatures.

        \see WeingartenCurvatureEstimator and WeingartenCurvatureEstimatorDer to compute curvatures from the
        weingarten map

        This class also provides mean and Gaussian curvature directly from the fundamental forms.

        This primitive provides:
        \verbatim PROVIDES_WEINGARTEN_MAP \endverbatim

        This primitive requires:
        \verbatim ProvidesFirstFondamentalFormComponents, ProvidesSecondFondamentalFormComponents \endverbatim
        */
    template <class DataPoint, class _NFilter, typename T>
        requires FUNDAMENTAL_FORM_WEINGARTEN_ESTIMATOR_REQUIREMENTS
    class FundamentalFormWeingartenEstimator : public T
    {
        PONCA_FITTING_DECLARE_DEFAULT_TYPES
        using Matrix2 = Eigen::Matrix<Scalar, 2, 2>;

    public:
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(FundamentalFormWeingartenEstimator, fundamentalFormWeingartenEstimator)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(FundamentalFormWeingartenEstimator, firstFondamentalFormComponent)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(FundamentalFormWeingartenEstimator, secondFondamentalFormComponent)

        /// \brief Assembles and returns the first fundamental form from the base class
        ///
        /// \return first fundamental form
        /// \see firstFundamentalForm(Matrix2& first) for an in-place version
        PONCA_MULTIARCH [[nodiscard]] inline Matrix2 firstFundamentalForm() const;

        /// \copybrief firstFundamentalForm()
        /// \tparam Matrix2Derived Input matrix type that must have same interface than Matrix2
        template <typename Matrix2Derived>
        PONCA_MULTIARCH inline void firstFundamentalForm(Matrix2Derived& first) const;

        /// \brief Assembles and returns the second fundamental form from the base class
        ///
        /// \return second fundamental form
        /// \see secondFundamentalForm(Matrix2& second) for an in-place version
        PONCA_MULTIARCH [[nodiscard]] inline Matrix2 secondFundamentalForm() const;

        /// \copybrief secondFundamentalForm()
        /// \tparam Matrix2Derived Input matrix type that must have same interface than Matrix2
        template <typename Matrix2Derived>
        PONCA_MULTIARCH inline void secondFundamentalForm(Matrix2Derived& second) const;

        //! \brief Returns the Weingarten Map
        ///
        /// \return Weingarten Map
        /// \see weingartenMap(Matrix2& w) for an in-place version
        PONCA_MULTIARCH [[nodiscard]] inline Matrix2 weingartenMap() const;

        //! \copybrief weingartenMap()
        /// \tparam Matrix2Derived Input matrix type that must have same interface than Matrix2
        template <typename Matrix2Derived>
        PONCA_MULTIARCH inline void weingartenMap(Matrix2Derived& w) const;

        /// \brief Returns an estimate of the mean curvature directly from the fundamental forms
        PONCA_MULTIARCH inline Scalar kMean() const;

        //! \brief Returns an estimate of the Gaussian curvature directly from the fundamental forms
        PONCA_MULTIARCH inline Scalar GaussianCurvature() const;
    };

    /*!
        \brief Compute a Weingarten map from the spatial derivatives of the normal field \f$ N \f$.

        \see WeingartenCurvatureEstimator and WeingartenCurvatureEstimatorDer to compute curvatures from the
            weingarten map

        A tangent plane aligned with the map is also computed during the process.

        \note Computations are marked as `UNSTABLE` if the computed basis does not properly align with the gradient of
       the fitted primitive.

        This primitive provides:
        \verbatim PROVIDES_WEINGARTEN_MAP, ProvidesTangentPlaneBasis\endverbatim

        This primitive requires:
        \verbatim ProvidesNormalDerivative \endverbatim
        */
    template <class DataPoint, class _NFilter, int DiffType, typename T>
        requires NORMAL_DERIVATIVE_WEINGARTEN_ESTIMATOR_REQUIREMENTS
    class NormalDerivativeWeingartenEstimator : public T
    {
        PONCA_FITTING_DECLARE_DEFAULT_TYPES
        PONCA_FITTING_DECLARE_MATRIX_TYPE
        PONCA_FITTING_DECLARE_DEFAULT_DER_TYPES
        using Matrix2 = Eigen::Matrix<Scalar, 2, 2>;

    private:
        MatrixType m_tangentBasis{MatrixType::Zero()};

    public:
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS_DER(NormalDerivativeWeingartenEstimator,
                                                 normalDerivativeWeingartenEstimator)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS_DER(NormalDerivativeWeingartenEstimator, tangentPlaneBasis)
        PONCA_FITTING_DECLARE_FINALIZE

        PONCA_MULTIARCH inline void init()
        {
            Base::init();

            // Reset basis to avoid dirty sharing
            m_tangentBasis.setZero();
        }

        //! \brief Returns the Weingarten Map
        ///
        /// \return Weingarten Map
        /// \see weingartenMap(Matrix2& w) for an in-place version
        PONCA_MULTIARCH [[nodiscard]] inline Matrix2 weingartenMap() const;

        //! \copybrief weingartenMap()
        /// \tparam Matrix2Derived Input matrix type that must have same interface than Matrix2
        template <typename Matrix2Derived>
        PONCA_MULTIARCH inline void weingartenMap(Matrix2Derived& w) const;

        /// \copydoc CovariancePlaneFitImpl::worldToTangentPlane
        PONCA_MULTIARCH inline VectorType worldToTangentPlane(const VectorType& _q,
                                                              bool _isPositionVector = true) const;

        /// \copydoc CovariancePlaneFitImpl::tangentPlaneToWorld
        PONCA_MULTIARCH inline VectorType tangentPlaneToWorld(const VectorType& _q,
                                                              bool _isPositionVector = true) const;

        PONCA_MULTIARCH inline MatrixType tangentPlaneBasisMat() const;

        PONCA_MULTIARCH [[nodiscard]] inline bool operator==(
            const NormalDerivativeWeingartenEstimator<DataPoint, _NFilter, DiffType, T>& _other) const
        {
            return Base::operator==(_other) && internal::isApprox(m_tangentBasis, _other.m_tangentBasis);
        }
    };

    namespace internal
    {

        /*!
            \brief Compute principal curvatures from a base class providing fundamental forms

            Since the weingarten map is self-adjoint, a basis exists consisting of the eigenvectors of W.
            The eigenvectors, combined with their eigenvalues, define the principal curvature directions and
            values.
            The Gaussian and mean curvatures can be retrieved as \f$\text{K} = \text{det}(\text{W})\f$
            and \f$\text{H} = \frac{1}{2}\text{trace}(\text{W})\f$, respectively.


            \warning To map from the tangent plane to ambiant space, we assume that the patch is represented as
            (h(u,v), u, v) because CovariancePlaneFitImpl::worldToTangentPlane() wraps up coordinates in this order
           (height, u and v).

            This primitive requires:
            \verbatim ProvidesTangentPlaneBasis, PROVIDES_WEINGARTEN_MAP, ProvidesPrincipalCurvatures \endverbatim
            */
        template <class DataPoint, class _NFilter, typename T>
            requires WIENGARTEN_CURVATURE_ESTIMATOR_REQUIREMENTS
        class WeingartenCurvatureEstimatorBase : public T
        {
            PONCA_FITTING_DECLARE_DEFAULT_TYPES
            using Matrix2 = Eigen::Matrix<Scalar, 2, 2>;

        private:
            Eigen2x2Solver<Scalar> m_solver; // W is not necessarily symmetric, see Eigen2x2Solver

        public:
            PONCA_FITTING_DECLARE_FINALIZE

            PONCA_MULTIARCH inline void init()
            {
                Base::init();

                // Reset solver to avoid dirty sharing
                m_solver.computeDirect(Matrix2::Zero());
            }

            //! \brief Returns an estimate of the minimal principal curvature value
            PONCA_MULTIARCH [[nodiscard]] inline Scalar kmin() const { return m_solver.eigenvalues().x(); }

            //! \brief Returns an estimate of the maximal principal curvature value
            PONCA_MULTIARCH [[nodiscard]] inline Scalar kmax() const { return m_solver.eigenvalues().y(); }

            //! \brief Returns an estimate of the minimal principal curvature direction
            PONCA_MULTIARCH [[nodiscard]] inline VectorType kminDirection() const
            {
                VectorType vmin;
                vmin(0)                       = Scalar(0); // set height
                vmin.template bottomRows<2>() = m_solver.eigenvectors().col(0);
                vmin                          = Base::tangentPlaneToWorld(vmin, false);
                return vmin;
            }

            //! \brief Returns an estimate of the maximal principal curvature direction
            PONCA_MULTIARCH [[nodiscard]] inline VectorType kmaxDirection() const
            {
                VectorType vmax;
                vmax(0)                       = Scalar(0); // set height
                vmax.template bottomRows<2>() = m_solver.eigenvectors().col(1);
                vmax                          = Base::tangentPlaneToWorld(vmax, false);
                return vmax;
            }

            //! \brief Returns an estimate of the mean curvature
            PONCA_MULTIARCH [[nodiscard]] inline Scalar kMean() const { return (kmin() + kmax()) / Scalar(2); }

            //! \brief Returns an estimate of the Gaussian curvature
            PONCA_MULTIARCH [[nodiscard]] inline Scalar GaussianCurvature() const { return kmin() * kmax(); }

            PONCA_MULTIARCH [[nodiscard]] inline bool operator==(
                const WeingartenCurvatureEstimatorBase<DataPoint, _NFilter, T>& _other) const
            {
                return Base::operator==(_other) && m_solver == _other.m_solver;
            }
        };
    } // namespace internal

    /// \copydoc internal::WeingartenCurvatureEstimatorBase
    template <class DataPoint, class _NFilter, typename T>
    struct WeingartenCurvatureEstimator : public internal::WeingartenCurvatureEstimatorBase<DataPoint, _NFilter, T>
    {
        PONCA_FITTING_DECLARE_DEFAULT_TYPES
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(WeingartenCurvatureEstimator, meanCurvature)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(WeingartenCurvatureEstimator, curvatureTensor)
    };

    /// \copydoc internal::WeingartenCurvatureEstimatorBase
    template <class DataPoint, class _NFilter, int DiffType, typename T>
    struct WeingartenCurvatureEstimatorDer : public internal::WeingartenCurvatureEstimatorBase<DataPoint, _NFilter, T>
    {
        PONCA_FITTING_DECLARE_DEFAULT_TYPES
        PONCA_FITTING_DECLARE_DEFAULT_DER_TYPES
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS_DER(WeingartenCurvatureEstimatorDer, meanCurvature)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS_DER(WeingartenCurvatureEstimatorDer, curvatureTensor)
    };

} // namespace Ponca

#include "weingarten.hpp"

