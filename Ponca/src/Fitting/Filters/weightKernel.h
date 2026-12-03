/*
 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/
#pragma once

#include "../defines.h"
#include PONCA_MULTIARCH_INCLUDE_CU_STD(cmath)

/*!
    \file weightKernel.h Define 1D weight kernel functors
*/

namespace Ponca
{
    /*!
        \brief Concept::WeightKernelConcept returning a constant value

        \inherit Concept::WeightKernelConcept
    */
    template <typename _Scalar>
    class ConstantWeightKernel
    {
    public:
        /*! \brief Scalar type defined outside the class */
        using Scalar = _Scalar;

        /// \brief The kernel is compact and shall not be evaluated outside of the scale bounds.
        /// \see #NoWeightFilter and #NoWeightFilterGlobal for alternative way to use uniform weight.
        static constexpr bool isCompact = true;

        // Init
        //! \brief Default constructor that could be used to set the returned value
        PONCA_MULTIARCH inline ConstantWeightKernel(const Scalar& _value = Scalar(1.)) : m_y(_value) {}
        //! \brief Set the returned value
        PONCA_MULTIARCH inline void setValue(const Scalar& _value) { m_y = _value; }

        // Functor
        //! \brief Return the constant value
        PONCA_MULTIARCH [[nodiscard]] inline Scalar f(const Scalar&) const { return m_y; }
        //! \brief Return \f$ 0 \f$
        PONCA_MULTIARCH [[nodiscard]] inline Scalar df(const Scalar&) const { return Scalar(0.); }
        //! \brief Return \f$ 0 \f$
        PONCA_MULTIARCH [[nodiscard]] inline Scalar ddf(const Scalar&) const { return Scalar(0.); }

        //! \brief #df is defined and valid on the definition interval
        static constexpr bool isDValid = true;
        //! \brief #ddf is defined and valid on the definition interval
        static constexpr bool isDDValid = true;

    private:
        Scalar m_y; /*!< \brief Constant value returned by the kernel */
    }; // class ConstantWeightKernel

    /*!
        \brief Compact smooth WeightKernel of 2nd degree, defined in \f$\left[0 : 1\right]\f$
        Special case of PolynomialSmoothWeightKernel<Scalar, 2, 2>

        \inherit Concept::WeightKernelConcept
    */
    template <typename _Scalar>
    class SmoothWeightKernel
    {
    public:
        /*! \brief Scalar type defined outside the class*/
        using Scalar = _Scalar;

        /// \brief The kernel is compact and shall not be evaluated outside of the scale bounds.
        static constexpr bool isCompact = true;

        // Functor
        /*! \brief Defines the smooth weighting function \f$ w(x) = (x^2-1)^2 \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar f(const Scalar& _x) const
        {
            Scalar v = _x * _x - Scalar(1.);
            return v * v;
        }
        /*! \brief Defines the smooth first order weighting function \f$ \nabla w(x) = 4x(x^2-1) \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar df(const Scalar& _x) const
        {
            return Scalar(4.) * _x * (_x * _x - Scalar(1.));
        }
        /*! \brief Defines the smooth second order weighting function \f$ \nabla^2 w(x) = 12x^2-4 \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar ddf(const Scalar& _x) const
        {
            return Scalar(12.) * _x * _x - Scalar(4.);
        }
        //! \brief #df is defined and valid on the definition interval
        static constexpr bool isDValid = true;
        //! \brief #ddf is defined and valid on the definition interval
        static constexpr bool isDDValid = true;
    }; // class SmoothWeightKernel

    /*!
        \brief Compact generalised version of SmoothWeightKernel with arbitrary degrees : \f$ w(x)=(x^n-1)^m \f$

        \inherit Concept::WeightKernelConcept
    */
    template <typename _Scalar, unsigned int m, unsigned int n>
    class PolynomialSmoothWeightKernel
    {
    public:
        /*! \brief Scalar type defined outside the class*/
        using Scalar = _Scalar;

        /// \brief The kernel is compact and shall not be evaluated outside of the scale bounds.
        static constexpr bool isCompact = true;

        // Functor
        /*! \brief Defines the smooth weighting function \f$  w(x)=(x^n-1)^m \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar f(const Scalar& _x) const
        {
            PONCA_MULTIARCH_STD_MATH(pow);
            return pow(pow(_x, Scalar(n)) - Scalar(1.), Scalar(m));
        }
        /*! \brief Defines the smooth first order weighting function \f$ \nabla w(x) = m n x^{n-1}
         * \left(x^n-1\right)^{m-1} \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar df(const Scalar& _x) const
        {
            PONCA_MULTIARCH_STD_MATH(pow);

            // Check special values that could cause problems at x=0 or x=1
            if constexpr (m == 0 || n == 0)
                return Scalar(0);

            return Scalar(m * n) * pow(_x, Scalar(n - 1)) * pow(pow(_x, Scalar(n)) - Scalar(1), Scalar(m - 1));
        }
        /*! \brief Defines the smooth second order weighting function \f$ \nabla^2 w(x) = (m-1) m n^2 x^{2 n-2}
         * \left(x^n-1\right)^{m-2}+m (n-1) n x^{n-2} \left(x^n-1\right)^{m-1} \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar ddf(const Scalar& _x) const
        {
            PONCA_MULTIARCH_STD_MATH(pow);

            // Check special values that could cause problems at x=0 or x=1
            if constexpr (m == 0 || n == 0)
                return Scalar(0);

            if constexpr (m == 1)
            {
                if constexpr (n == 1)
                    return Scalar(0);
                else
                    return n * (n - 1) * pow(_x, Scalar(n - 2));
            }
            else if constexpr (n == 1)
                return m * (m - 1) * pow(_x - Scalar(1), Scalar(m - 2));

            return Scalar((m - 1) * m * n * n) * pow(_x, Scalar(2 * n - 2)) *
                       pow(pow(_x, Scalar(n)) - Scalar(1), Scalar(m - 2)) +
                   Scalar(m * (n - 1) * n) * pow(_x, Scalar(n - 2)) *
                       pow(pow(_x, Scalar(n)) - Scalar(1), Scalar(m - 1));
        }
        //! \brief #df is defined and valid on the definition interval
        static constexpr bool isDValid = true;
        //! \brief #ddf is defined and valid on the definition interval
        static constexpr bool isDDValid = true;
    }; // class PolynomialSmoothWeightKernel

    /*!
        \brief Compact Wendland WeightKernel defined in \f$\left[0 : 1\right]\f$

        \inherit Concept::WeightKernelConcept

        Weight function is an implementation of equation 2 in \cite Alexa:2009:Hermite
    */
    template <typename _Scalar>
    class WendlandWeightKernel
    {
    public:
        /*! \brief Scalar type defined outside the class*/
        using Scalar = _Scalar;

        /// \brief The kernel is compact and shall not be evaluated outside of the scale bounds.
        static constexpr bool isCompact = true;

        // Functor
        /*! \brief Defines the Wendland weighting function \f$ w(x) = (1-x)^4(4x+1) \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar f(const Scalar& _x) const
        {
            const Scalar v = Scalar(1.) - _x;
            return v * v * v * v * ((Scalar(4.) * _x) + Scalar(1.));
        }
        /*! \brief Defines the Wendland first order weighting function \f$ \nabla w(x) = 20x * (x−1)^3 \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar df(const Scalar& _x) const
        {
            const Scalar v = _x - Scalar(1.);
            return Scalar(20.) * _x * v * v * v;
        }
        /*! \brief Defines the Wendland second order weighting function \f$ \nabla^2 w(x) = (x−1)^2 * (80x−20) \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar ddf(const Scalar& _x) const
        {
            const Scalar v = _x - Scalar(1.);
            return v * v * (Scalar(80.) * _x - Scalar(20));
        }
        //! \brief #df is defined and valid on the definition interval
        static constexpr bool isDValid = true;
        //! \brief #ddf is defined and valid on the definition interval
        static constexpr bool isDDValid = true;
    }; // class WendlandWeightKernel

    /*!
        \brief Compact singular WeightKernel defined in \f$\left]0 : 1\right]\f$

        \inherit Concept::WeightKernelConcept

        Weight function is an implementation of an unnumbered equation but defined in the Appendices in \cite
       Alexa:2009:Hermite
    */

    template <typename _Scalar>
    class SingularWeightKernel
    {
    public:
        /*! \brief Scalar type defined outside the class*/
        using Scalar = _Scalar;

        /// \brief The kernel is compact and shall not be evaluated outside of the scale bounds.
        static constexpr bool isCompact = true;

        // Functor
        /*! \brief Defines the Singular weighting function \f$ w(x) = 1 / (x^2) \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar f(const Scalar& _x) const { return Scalar(1.) / (_x * _x); }
        /*! \brief Defines the Singular first order weighting function \f$ \nabla w(x) = -2 / (x^3) \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar df(const Scalar& _x) const { return Scalar(-2.) / (_x * _x * _x); }
        /*! \brief Defines the Singular second order weighting function \f$ \nabla^2 w(x) = 6 / (x^4) \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar ddf(const Scalar& _x) const
        {
            return Scalar(6.) / (_x * _x * _x * _x);
        }
        //! \brief #df is defined and valid on the definition interval
        static constexpr bool isDValid = true;
        //! \brief #ddf is defined and valid on the definition interval
        static constexpr bool isDDValid = true;
    }; // class SingularWeightKernel

    /*!
        \brief Compact Exponential WeightKernel defined in \f$\left[0 : 1\right]\f$

        Continuity is \f$C^\infty\f$ for \f$x=1\f$.

        \inherit Concept::WeightKernelConcept
    */
    template <typename _Scalar>
    class CompactExpWeightKernel
    {
    public:
        /*! \brief Scalar type defined outside the class*/
        using Scalar = _Scalar;

        /// \brief The kernel is compact and shall not be evaluated outside of the scale bounds.
        static constexpr bool isCompact = true;

        // Functor
        /*! \brief Defines the smooth weighting function \f$ w(x) = e^{-\frac{x^2}{1 - x^2}} \f$
         *  \see
         * https://www.wolframalpha.com/input?i=e%5E%28-x%5E2%2F%281+-+x%5E2%29%29&assumption=%22ClashPrefs%22+-%3E+%7B%22Math%22%7D
         */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar f(const Scalar& _x) const
        {
            PONCA_MULTIARCH_STD_MATH(exp);
            // Avoid divide by 0
            if (_x >= Scalar(1))
                return Scalar(0);

            Scalar v = _x * _x;
            return exp(-v / (Scalar(1) - v));
        }
        /*! \brief Defines the smooth first order weighting function \f$ \nabla w(x) = -\frac{2 x e^{\frac{x^2}{x^2 -
         * 1}}}{(1 - x^2)^2} \f$
         * \see
         * https://www.wolframalpha.com/input?i2d=true&i=+-Divide%5B%5C%2840%292+Power%5Be%2C%5C%2840%29Power%5Bx%2CDivide%5B2%2C%5C%2840%29Power%5Bx%2C2%5D+-+1%5C%2841%29%5D%5D%5C%2841%29%5D+x%5C%2841%29%2CPower%5B%5C%2840%291+-+Power%5Bx%2C2%5D%5C%2841%29%2C2%5D%5D
         */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar df(const Scalar& _x) const
        {
            PONCA_MULTIARCH_STD_MATH(exp);
            // Avoid divide by 0
            if (_x >= Scalar(1))
                return Scalar(0);

            Scalar v  = _x * _x;
            Scalar mv = v - Scalar(1);
            return -(Scalar(2) * exp(v / mv) * _x) / (mv * mv);
        }
        /*! \brief Defines the smooth second order weighting function
         * \f$ \nabla^2 w(x) = \frac{2 e^{\frac{x^2}{x^2 - 1}} \left(3 x^4 - 1\right)}{(x^2 - 1)^4} \f$
         */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar ddf(const Scalar& _x) const
        {
            PONCA_MULTIARCH_STD_MATH(exp);
            // Avoid divide by 0
            if (_x >= Scalar(1))
                return Scalar(0);

            Scalar v  = _x * _x;
            Scalar mv = v - Scalar(1);
            return Scalar(2) * exp(v / mv) * (Scalar(3) * v * v - Scalar(1)) / (mv * mv * mv * mv);
        }

        //! \brief #df is defined and valid on the definition interval
        static constexpr bool isDValid = true;
        //! \brief #ddf is defined and valid on the definition interval
        static constexpr bool isDDValid = true;
    }; // class CompactExpWeightKernel

    /*!
        \brief Compact bump WeightKernel defined in \f$\left[0 : 1\right]\f$:
        \f$ w(x) = C e^{-\frac{1}{1 - x^2}} \f$
    */
    template <typename _Scalar>
    class BumpWeightKernel
    {
    public:
        /*! \brief Scalar type defined outside the class*/
        using Scalar = _Scalar;

        /// \brief The kernel is compact and shall not be evaluated outside of the scale bounds.
        static constexpr bool isCompact = true;

        /*! \brief Normalization constant stored as double for compatibility with other types
         * https://www.wolframalpha.com/input?i=1+%2F+%28Integral+from+0+to+1+of+exp%28-1%2F%281-x%C2%B2%29%29%29
         */
        static constexpr double normalization = 4.5045672420871620209995625111196614601483908765775334053474405886;

        // Functor
        /*! \brief Defines the bump weighting function \f$ w(x) = C e^{-\frac{1}{1 - x^2}} \f$ */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar f(const Scalar& _x) const
        {
            PONCA_MULTIARCH_STD_MATH(exp);
            // Avoid divide by 0
            if (_x >= Scalar(1))
                return Scalar(0);

            const Scalar d = Scalar(1) - _x * _x;
            return Scalar(normalization) * exp(-Scalar(1) / d);
        }
        /*! \brief Defines the bump first order weighting function
         * \f$ \nabla w(x) = -C \frac{2x}{(1 - x^2)^2} e^{-\frac{1}{1 - x^2}} \f$
         */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar df(const Scalar& _x) const
        {
            PONCA_MULTIARCH_STD_MATH(exp);
            // Avoid divide by 0
            if (_x >= Scalar(1))
                return Scalar(0);

            const Scalar d = Scalar(1) - _x * _x;
            return -Scalar(2) * Scalar(normalization) * _x * exp(-Scalar(1) / d) / (d * d);
        }
        /*! \brief Defines the bump second order weighting function
         * \f$ \nabla^2 w(x) = C \frac{2 (3x^4 - 1)}{(1 - x^2)^4} e^{-\frac{1}{1 - x^2}} \f$
         */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar ddf(const Scalar& _x) const
        {
            PONCA_MULTIARCH_STD_MATH(exp);
            // Avoid divide by 0
            if (_x >= Scalar(1))
                return Scalar(0);

            const Scalar v = _x * _x;
            const Scalar d = Scalar(1) - v;
            return Scalar(2) * Scalar(normalization) * (Scalar(3) * v * v - Scalar(1)) * exp(-Scalar(1) / d) /
                   (d * d * d * d);
        }

        //! \brief #df is defined and valid on the definition interval
        static constexpr bool isDValid = true;
        //! \brief #ddf is defined and valid on the definition interval
        static constexpr bool isDDValid = true;
    }; // class BumpWeightKernel

    /*!
        \brief Non-compact Gaussian WeightKernel

        \note This is not a distribution, thus the kernel is not normalized in order to have \f$f(0)=1\f$.

        \inherit Concept::WeightKernelConcept

        \warning Also, as \f$\sigma=t\f$, a GaussianWeightKernel generates a larger weighting function than a
        compact kernel, as \f$f(1)\approx 0.6\f$. In order to obtain a comparable weight, it is recommended to scale
       down
        \f$t\f$ by a factor of \f$0.16\f$.


    */
    template <typename _Scalar>
    class GaussianWeightKernel
    {
    public:
        /*! \brief Scalar type defined outside the class*/
        using Scalar = _Scalar;

        /// \brief The kernel is not compact and can be evaluated outside of the scale bounds.
        static constexpr bool isCompact = false;

        /*!
         * \brief Defines the Gaussian weighting function \f$e^{\frac{-x^2}{2\sigma^2}}\f$.
         *
         * As \f$x\f$ is normalized wrt scale such that \f$ x \in [0:1]\f$, \f$\sigma=1\f$ and the gaussian kernel boils
         * down to \f$e^{\frac{-x^2}{2}}\f$.
         */
        PONCA_MULTIARCH [[nodiscard]] inline Scalar f(const Scalar& _x) const
        {
            PONCA_MULTIARCH_STD_MATH(exp);
            return exp((-_x * _x) / Scalar(2));
        }

        /// \brief Defines the Gaussian weighting function first order derivative \f$-e^{\frac{-x^2}{2\sigma^2}}x\f$.
        PONCA_MULTIARCH [[nodiscard]] inline Scalar df(const Scalar& _x) const { return -f(_x) * _x; }
        /// \brief Defines the Gaussian weighting function second order derivative
        /// \f$e^{\frac{-x^2}{2}}(x^2-1)\f$.
        PONCA_MULTIARCH [[nodiscard]] inline Scalar ddf(const Scalar& _x) const
        {
            return f(_x) * (_x * _x - Scalar(1));
        }
        //! \brief #df is defined and valid on the definition interval
        static constexpr bool isDValid = true;
        //! \brief #ddf is defined and valid on the definition interval
        static constexpr bool isDDValid = true;
    }; // class GaussianWeightKernel

    /*!
        \brief Non-compact interpolation kernel used by interpolary surface reconstruction schemes (e.g. RBF)

        \note This is not a decreasing weight function, thus the kernel should not be used to weight neighbors in
        standard Basket fitting, e.g. using DistWeightFunc.

        \inherit Concept::WeightKernelConcept
    */
    template <typename _Scalar>
    class Pow3WeightKernel
    {
    public:
        /*! \brief Scalar type defined outside the class*/
        using Scalar = _Scalar;

        /// \brief The kernel is not compact and can be evaluated outside of the scale bounds.
        static constexpr bool isCompact = false;

        /// \brief Defines the \f$x^3\f$ weighting function.
        PONCA_MULTIARCH [[nodiscard]] inline Scalar f(const Scalar& x) const { return x * x * x; }

        /// \brief Defines the first order derivative \f$3x^2\f$.
        PONCA_MULTIARCH [[nodiscard]] inline Scalar df(const Scalar& x) const { return Scalar(3) * x * x; }

        /// \brief Defines the second order derivative \f$6x\f$.
        PONCA_MULTIARCH [[nodiscard]] inline Scalar ddf(const Scalar& x) const { return Scalar(6) * x; }
        //! \brief #df is defined and valid on the definition interval
        static constexpr bool isDValid = true;
        //! \brief #ddf is defined and valid on the definition interval
        static constexpr bool isDDValid = true;
    };

} // namespace Ponca
