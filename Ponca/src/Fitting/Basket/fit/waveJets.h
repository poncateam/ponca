/*
 Copyright (C) 2018 Nicolas Mellado <nmellado0@gmail.com>

 This Source Code Form is subject to the terms of the Mozilla Public
 License, v. 2.0. If a copy of the MPL was not distributed with this
 file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once
#include "../../defines.h"
#include "../concepts.h"

#include "../extensions/heightField.h"
#include "../extensions/weingarten.h"
#include "covariancePlaneFit.h"
#include "meanPlaneFit.h"
#include "mongePatch.h"
#include "../utils.h"

#define WAVEJET_REQUIREMENTS \
    ProvidesTangentPlaneBasis<T>&& ProvidesPlane<T>&& ProvidesHeightFieldBase<T>&& Is3D<DataPoint>

namespace Ponca
{

    /*!
        \brief WaveJet height field fitting [Béarzi 2018]

        The surface is approximated, in the tangent plane given by T, by the height field
        \f$ h(r, \theta) = s \sum_{k=0}^{K} \sum_{n=-k, n+=2}^{k} \phi_{k,n} (r/s)^k e^{i n \theta} \f$, where \f$ s \f$
       is the scale of the neighbor filter.

        The procedure requires several passes: plane fitting, wavejet fitting, and wavejet fitting in the corrected
        plane.

        \warning This class is valid only in 3D.
    */
    template <class DataPoint, class _NFilter, typename T>
        requires WAVEJET_REQUIREMENTS
    class WaveJetImpl : public MultipassStatus<DataPoint, _NFilter, T>
    {
        PONCA_FITTING_DECLARE_MULTIPASS_TYPES
        PONCA_FITTING_DECLARE_MATRIX_TYPE
    protected: // Variables hereafter follow names from the paper [Béarzi 2018]
        using Complex     = std::complex<Scalar>;
        using PlaneVector = Eigen::Matrix<Scalar, DataPoint::Dim - 1, 1>;

        const bool m_correctPlane = true; // Apply plane correction (sec 3.3)
        bool m_isPlaneCorrect     = false;

        int m_k          = 2; // Order of approx
        unsigned int m_l = 0; // Current point index, needed for addNeighbor

        MatrixType m_P; // Tangent plane matrix

        // System matrix
        Eigen::Matrix<Complex, Eigen::Dynamic, Eigen::Dynamic> m_M;
        Eigen::Matrix<Complex, Eigen::Dynamic, 1> m_Z;

        // System solve
        Eigen::Matrix<Complex, Eigen::Dynamic, 1> m_phi;

    protected:
        /**
         * Return coeff alpha_0 / alpha_1 (Eq. 12)
         *
         * A little bit different as in Algorithm 1 / 2, it uses a different
         * lower bound for k which is not consistant with Eq. 12
         */
        PONCA_MULTIARCH Complex alpha(int kmin, int n, Scalar s) const;

    public:
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(WaveJetImpl, waveJet)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(WaveJetImpl, heightField)
        PONCA_EXPLICIT_BASKET_CAST_OPERATORS(WaveJetImpl, tangentPlaneBasis)

        PONCA_MULTIARCH void inline startNewPass();

        PONCA_FITTING_DECLARE_INIT_ADD_FINALIZE

        // WaveJet may correct the tangent plane by removing any linear component. When correctPlane is set false,
        // it is basically equivalent to forwarding the call to underlying class as m_P will be a copy of the
        // basis.

        PONCA_MULTIARCH VectorType worldToTangentPlane(const VectorType& _q, bool _isPositionVector = true) const;
        PONCA_MULTIARCH VectorType tangentPlaneToWorld(const VectorType& _q, bool _isPositionVector = true) const;
        PONCA_MULTIARCH MatrixType tangentPlaneBasisMat() const;

        PONCA_MULTIARCH Scalar height() const;
        PONCA_MULTIARCH Scalar height(Scalar x, Scalar y) const;

        /**
         * \brief Enhance point position at the evaluation point
         *
         * The core idea is that ce can measure how detailed is the area around p
         * by how the surface deviates from a plane. Curvature is not strong enough
         * in some cases (f(x, y) = x^4 + y^4 for instance).
         *
         * To measure this, we create a small disk of radius 's' in the tangent plance, and
         * create some kind of cylinder that goes toward and stop at the surface.
         * When the area is flat, the height of the cylinder is almost 0 and so is its volume.
         * When it bends a lot, the volume of this 'cylinder', indicating details.
         *
         * The point is moved along the normal proportionally to this volume.
         *
         * \param s The scale (in the tangent plane) of details to be captured
         * \param alpha The amount of scaling. alpha=0 => none, alpha=1 => exagerate, alpha=2 => anti-details
         *
         * \note In the paper, the alpha parameter is shifted by 1, but it's more clear this way.
         *
         */
        PONCA_MULTIARCH VectorType enhancePosition(Scalar s = Scalar(1), Scalar alpha = Scalar(1.)) const;
        /**
         * Enhance normal at the evaluation point
         *
         * Same idea as enhancePosition
         *
         * \param s The scale (in the tangent plane) of details to be captured
         * \param alpha The amount of scaling. alpha=0 => none, alpha=1 => exagerate, alpha=2 => anti-details
         *
         * \see enhancePosition
         * **/
        PONCA_MULTIARCH VectorType enhanceNormal(Scalar s = Scalar(1), Scalar alpha = Scalar(1.)) const;

        // Height field derivatives
        PONCA_MULTIARCH void d2h(Scalar& _dh_du, Scalar& _dh_dv, Scalar& _d2h_duu, Scalar& _d2h_dvv,
                                 Scalar& _d2h_duv) const;
        PONCA_MULTIARCH void d2h(Scalar u, Scalar v, Scalar& _dh_du, Scalar& _dh_dv, Scalar& _d2h_duu, Scalar& _d2h_dvv,
                                 Scalar& _d2h_duv) const;

        PONCA_MULTIARCH void dh(Scalar& _dh_du, Scalar& _dh_dv) const;
        PONCA_MULTIARCH void dh(Scalar u, Scalar v, Scalar& _dh_du, Scalar& _dh_dv) const;

        PONCA_MULTIARCH Scalar dh_du() const;
        PONCA_MULTIARCH Scalar dh_dv() const;
        PONCA_MULTIARCH Scalar d2h_duu() const;
        PONCA_MULTIARCH Scalar d2h_dvv() const;
        PONCA_MULTIARCH Scalar d2h_duv() const;

        PONCA_MULTIARCH Scalar dh_du(Scalar u, Scalar v) const;
        PONCA_MULTIARCH Scalar dh_dv(Scalar u, Scalar v) const;
        PONCA_MULTIARCH Scalar d2h_duu(Scalar u, Scalar v) const;
        PONCA_MULTIARCH Scalar d2h_dvv(Scalar u, Scalar v) const;
        PONCA_MULTIARCH Scalar d2h_duv(Scalar u, Scalar v) const;

        PONCA_MULTIARCH inline VectorType heightTangentULocal(const VectorType& _localQ) const;
        PONCA_MULTIARCH inline VectorType heightTangentVLocal(const VectorType& _localQ) const;
    }; // class WaveJetImpl

    template <typename DataPoint, typename _NFilter, typename T>
    using OrientedWaveJet = WeingartenCurvatureEstimator<
        DataPoint, _NFilter,
        FundamentalFormWeingartenEstimator<
            DataPoint, _NFilter,
            MongePatch<DataPoint, _NFilter,
                       WaveJetImpl<DataPoint, _NFilter,
                                   HeightField<DataPoint, _NFilter, MeanPlaneFit<DataPoint, _NFilter, T>>>>>>;

    template <typename DataPoint, typename _NFilter, typename T>
    using WaveJet = WeingartenCurvatureEstimator<
        DataPoint, _NFilter,
        FundamentalFormWeingartenEstimator<
            DataPoint, _NFilter,
            MongePatch<DataPoint, _NFilter,
                       WaveJetImpl<DataPoint, _NFilter,
                                   HeightField<DataPoint, _NFilter, CovariancePlaneFit<DataPoint, _NFilter, T>>>>>>;
#include "waveJets.hpp"
} // namespace Ponca

