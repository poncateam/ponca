template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
void WaveJetImpl<DataPoint, _NFilter, T>::init()
{
    Base::init();

    m_l              = 0;
    m_isPlaneCorrect = false;

    m_M.resize(0, 0);
    m_Z.resize(0);
    m_phi.resize(0);
    m_P.setZero();
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
void WaveJetImpl<DataPoint, _NFilter, T>::startNewPass()
{
    if (!Status::ready())
        Base::startNewPass();
    m_l = 0;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::VectorType WaveJetImpl<DataPoint, _NFilter, T>::worldToTangentPlane(
    const VectorType& _q, bool _isPositionVector) const
{
    return m_P * Base::getNeighborFrame().convertToLocalBasis(_q, _isPositionVector);
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::VectorType WaveJetImpl<DataPoint, _NFilter, T>::tangentPlaneToWorld(
    const VectorType& _q, bool _isPositionVector) const
{
    return Base::getNeighborFrame().convertToGlobalBasis(m_P.inverse() * _q, _isPositionVector);
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::MatrixType WaveJetImpl<DataPoint, _NFilter, T>::tangentPlaneBasisMat()
    const
{
    return m_P;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
void WaveJetImpl<DataPoint, _NFilter, T>::addLocalNeighbor(Scalar w, const VectorType& localQ,
                                                           const DataPoint& attributes)

{
    if (!Status::ready())
    {
        Base::addLocalNeighbor(w, localQ, attributes);
        return;
    }

    // First pass ended without a successfull plane...
    if (!Base::plane().isValid())
        return;

    // From now on, we assume DataPoint::Dim == 3, which is a requirement of WaveJet.
    const VectorType tangentPlanePos     = worldToTangentPlane(attributes.pos());
    const PlaneVector tangentPlaneCoords = tangentPlanePos.tail(DataPoint::Dim - 1);

    const Scalar scale  = Base::getNeighborFilter().evalScale();
    const Scalar height = tangentPlanePos(0) / scale;
    const Scalar radius = tangentPlaneCoords.norm() / scale;
    const Scalar theta  = std::atan2(tangentPlaneCoords(1), tangentPlaneCoords(0));

    Scalar rk        = 1.;
    unsigned int idx = 0;
    for (int k = 0; k <= m_k; ++k)
    {
        for (int n = -k; n <= k; n += 2)
            m_M(m_l, idx++) = std::polar(w * rk, Scalar(n) * theta);

        rk *= radius;
    }
    m_Z(m_l++) = w * height;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
FIT_RESULT WaveJetImpl<DataPoint, _NFilter, T>::finalize()
{
    if (!Status::ready())
    {
        const FIT_RESULT res = Base::finalize();

        // Plane fitting failed: forward its status, no other pass would help
        if (!Status::ready())
            return res;

        // No valid plane even after full complete pass
        if (!Base::plane().isValid())
            return Base::m_eCurrentState = UNDEFINED;

        m_P = Base::tangentPlaneBasisMat();
        m_Z.resize(Base::getNumNeighbors());
        m_Z.setZero();

        const int B = (m_k + 1) * (m_k + 2) / 2;
        m_M.resize(Base::getNumNeighbors(), B);
        m_M.setZero();

        return Base::m_eCurrentState = NEED_OTHER_PASS;
    }
    else
    {
        m_phi = m_M.colPivHouseholderQr().solve(m_Z);

        if (m_correctPlane && !m_isPlaneCorrect)
        {
            // Section 3.3 of [Bérazi 2018]: remove the linear component by tilting the tangent plane
            const VectorType n = m_P.row(0).transpose();
            const VectorType u = m_P.row(1).transpose();
            const VectorType v = m_P.row(2).transpose();

            const Scalar h_u = std::real(m_phi(1) + m_phi(2));
            const Scalar h_v = std::imag(m_phi(1) - m_phi(2));

            const VectorType nc = (n - h_u * u - h_v * v).normalized();
            const VectorType nu = (u - u.dot(nc) * nc).normalized();
            const VectorType nv = (v - v.dot(nc) * nc - v.dot(nu) * nu).normalized();

            m_M.setZero();
            m_Z.setZero();

            m_P.row(0)       = nc.transpose();
            m_P.row(1)       = nu.transpose();
            m_P.row(2)       = nv.transpose();
            m_isPlaneCorrect = true;

            return Base::m_eCurrentState = NEED_OTHER_PASS;
        }
        return Base::m_eCurrentState = STABLE;
    }
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Complex WaveJetImpl<DataPoint, _NFilter, T>::alpha(int kmin, int n,
                                                                                                 Scalar s) const
{
    Complex a(0);
    for (int k = kmin; k <= m_k; ++k)
    {
        if ((k - n) % 2 == 0) // m_phi alternates between phis and their conjugates
        {
            const int index = k * (k + 1) / 2 + (n + k) / 2;
            a += m_phi(index) * std::pow(s, Scalar(k + 2)) / Scalar(k + 2);
        }
    }

    return a;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::VectorType WaveJetImpl<DataPoint, _NFilter, T>::enhancePosition(
    Scalar s, Scalar alpha) const
{
    assert(m_isPlaneCorrect);

    const Scalar r  = Base::getNeighborFilter().evalScale();
    const Scalar a0 = std::real(alpha(2, 0, s));
    const Scalar d  = std::real(m_phi(0) - Scalar(2) * Scalar(EIGEN_PI) * (alpha + Scalar(1))) * a0;

    return Base::getNeighborFilter().center() + r * d * m_P.row(0).transpose();
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::VectorType WaveJetImpl<DataPoint, _NFilter, T>::enhanceNormal(
    Scalar s, Scalar alpha) const
{
    assert(m_isPlaneCorrect);

    const Complex a1    = alpha(3, 1, s);
    const Complex phi11 = -Scalar(EIGEN_PI) * (alpha + Scalar(1)) - a1;

    const Scalar fx = Scalar(2) * std::real(phi11);
    const Scalar fy = Scalar(2) * std::imag(phi11);

    const VectorType n  = m_P.row(0);
    const VectorType t1 = m_P.row(1);
    const VectorType t2 = m_P.row(2);

    // Rotation by atan(2 phi11)
    return (n - fx * t1 - fy * t2).normalized();
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::height() const
{
    return Base::getNeighborFilter().evalScale() * std::real(m_phi(0));
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::height(Scalar u,
                                                                                                 Scalar v) const
{
    const Scalar s     = Base::getNeighborFilter().evalScale();
    const Scalar r     = std::sqrt(u * u + v * v) / s;
    const Scalar theta = std::atan2(v, u);

    Scalar f = Scalar(0);
    int idx  = 0;

    for (int k = 0; k <= m_k; ++k)
    {
        const Scalar rk = std::pow(r, Scalar(k));
        for (int n = -k; n <= k; n += 2, ++idx)
            f += std::real(m_phi(idx) * std::polar(rk, Scalar(n) * theta));
    }

    return s * f;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
void WaveJetImpl<DataPoint, _NFilter, T>::d2h(Scalar& _dh_du, Scalar& _dh_dv, Scalar& _d2h_duu, Scalar& _d2h_dvv,
                                              Scalar& _d2h_duv) const
{
    /**
     * Derivatives at the origin: taken from Eq. 3
     * This is one way, other exists.
     */
    const Scalar s = Base::getNeighborFilter().evalScale();

    _dh_du   = std::real(m_phi(2) + m_phi(1));
    _dh_dv   = -std::imag(m_phi(2) - m_phi(1));
    _d2h_duu = std::real(Scalar(2) * m_phi(4) + Scalar(2) * (m_phi(5) + m_phi(3))) / s;
    _d2h_dvv = std::real(Scalar(2) * m_phi(4) - Scalar(2) * (m_phi(5) + m_phi(3))) / s;
    _d2h_duv = -std::imag(Scalar(2) * (m_phi(5) - m_phi(3))) / s;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
void WaveJetImpl<DataPoint, _NFilter, T>::d2h(Scalar u, Scalar v, Scalar& _dh_du, Scalar& _dh_dv, Scalar& _d2h_duu,
                                              Scalar& _d2h_dvv, Scalar& _d2h_duv) const
{
    // clang-format off
    /**
     * Computing derivatives of the heightfield.
     *
     * The field is parametrized in polar coordinates (thetha, phi), however, we need the
     * the derivatives w.r.t u and v. We use the following trick.
     *
     * For, k, n two integers, defines X = u + iv, p = (k + n) / 2, q = (k - n) / 2. 
     * We have: 
     *  B_{k,n} := r^k exp(i theta n) = X^p conj(X)^q.
     * Proof:
     *  - X^p conj(X)^q = r^p exp(i theta p)  r^q exp(-i theta q) = r^(p+q) exp(i theta (p - q))
     *    with, p + q = k, p - q = n
     *
     * Given the linear nature of f (ie. sum_k sum_n phi_{k,n} B_{k,n}), the derivatives are forwarded to the B_{k,n}, 
     * therfore we only need the derivatives w.r.t u/v of the B_{k, n}. The idea is to use the product rule on X in the
     * above expression. For instance, for the derivative w.r.t u: 
     *
     * du B_{k, n} = du(X^p conj(X)^q) = du(X^p)conj(X)^q + X^p du(conj(X)^q)
     *             = p X^{p-1} du(X) conj(X)^q + X^p q conj(X)^{q-1}du(conj(X)) // X = u+iv, du(X) = 1, du(conj(X)) = 1
     *             = p X^{p-1} conj(X)^q + qX^p conj(X)^{q-1}
     *             = p B_{k-1,n-1} + q B_{k-1, n+1}
     * 
     * Likewise, by applying the product rule 'again': 
     *  - dv(B_{k,n}) = i(p B_{k-1,n-1} - q B_{k-1, n+1})
     *  - duu(B_{k, n}) =  p(p-1)B_{k-2,n-2} + 2pqB_{k-2,n} + q(q-1)B_{k-2,n+2}
     *  - dvv(B_{k, n}) = -p(p-1)B_{k-2,n-2} + 2pqB_{k-2,n} - q(q-1)B_{k-2,n+2}
     *  - duv(B_{k, n}) = i(p(p-1)B_{k-2,n-2} - q(q-1)B_{k-2, n+2})
     *
     *  As a side node, everything should be well defined when u = v = 0, because the value of theta won't matter. 
     *  however, there are simple formulas for derivatives. See the corresponding overload. 
     */
    // clang-format on
    const Scalar s     = Base::getNeighborFilter().evalScale();
    const Scalar r     = std::sqrt(u * u + v * v) / s;
    const Scalar theta = std::atan2(v, u);

    auto B = [&](int k, int n) -> Complex {
        return k < 0 ? Complex(0) : std::polar(std::pow(r, Scalar(k)), Scalar(n) * theta);
    };

    _dh_du = _dh_dv = _d2h_duu = _d2h_dvv = _d2h_duv = 0;

    int idx = 0;
    for (int k = 0; k <= m_k; ++k)
    {
        for (int n = -k; n <= k; n += 2, ++idx)
        {
            const Complex phi = m_phi(idx);
            const Scalar p    = (k + n) / 2;
            const Scalar q    = (k - n) / 2;

            const Complex Bm  = B(k - 1, n - 1);
            const Complex Bp  = B(k - 1, n + 1);
            const Complex Bmm = B(k - 2, n - 2);
            const Complex Bmp = B(k - 2, n);
            const Complex Bpp = B(k - 2, n + 2);

            // We use std::real / imag here for addition to be well defined from the compiler perspective,
            // mathematically, those are real values.
            _dh_du += std::real(phi * (p * Bm + q * Bp));
            _dh_dv -= std::imag(phi * (p * Bm - q * Bp));

            _d2h_duu += std::real(phi * (p * (p - 1) * Bmm + Scalar(2) * p * q * Bmp + q * (q - 1) * Bpp));
            _d2h_dvv += std::real(phi * (-p * (p - 1) * Bmm + Scalar(2) * p * q * Bmp - q * (q - 1) * Bpp));
            _d2h_duv -= std::imag(phi * (p * (p - 1) * Bmm - q * (q - 1) * Bpp));
        }
    }

    // The height field is h(u, v) = s f(u / s, v / s), so second order derivatives need to be rescaled
    _d2h_duu /= s;
    _d2h_dvv /= s;
    _d2h_duv /= s;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
void WaveJetImpl<DataPoint, _NFilter, T>::dh(Scalar& _dh_du, Scalar& _dh_dv) const
{
    Scalar tmp;
    d2h(_dh_du, _dh_dv, tmp, tmp, tmp);
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
void WaveJetImpl<DataPoint, _NFilter, T>::dh(Scalar u, Scalar v, Scalar& _dh_du, Scalar& _dh_dv) const
{
    Scalar tmp;
    d2h(u, v, _dh_du, _dh_dv, tmp, tmp, tmp);
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::dh_du() const
{
    Scalar dhdu, tmp;
    dh(dhdu, tmp);
    return dhdu;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::dh_dv() const
{
    Scalar dhdv, tmp;
    dh(tmp, dhdv);
    return dhdv;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::d2h_duu() const
{
    Scalar dhduu, tmp;
    d2h(tmp, tmp, dhduu, tmp, tmp);
    return dhduu;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::d2h_dvv() const
{
    Scalar d2hdvv, tmp;
    d2h(tmp, tmp, tmp, d2hdvv, tmp);
    return d2hdvv;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::d2h_duv() const
{
    Scalar d2hduv, tmp;
    d2h(tmp, tmp, tmp, tmp, d2hduv);
    return d2hduv;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::dh_du(Scalar u,
                                                                                                Scalar v) const
{
    Scalar dhdu, tmp;
    dh(u, v, dhdu, tmp);
    return dhdu;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::dh_dv(Scalar u,
                                                                                                Scalar v) const
{
    Scalar dhdv, tmp;
    dh(u, v, tmp, dhdv);
    return dhdv;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::d2h_duu(Scalar u,
                                                                                                  Scalar v) const
{
    Scalar dhduu, tmp;
    d2h(u, v, tmp, tmp, dhduu, tmp, tmp);
    return dhduu;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::d2h_dvv(Scalar u,
                                                                                                  Scalar v) const
{
    Scalar d2hdvv, tmp;
    d2h(u, v, tmp, tmp, tmp, d2hdvv, tmp);
    return d2hdvv;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::Scalar WaveJetImpl<DataPoint, _NFilter, T>::d2h_duv(Scalar u,
                                                                                                  Scalar v) const
{
    Scalar d2hduv, tmp;
    d2h(u, v, tmp, tmp, tmp, tmp, d2hduv);
    return d2hduv;
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::VectorType WaveJetImpl<DataPoint, _NFilter, T>::heightTangentULocal(
    const VectorType& _localQ) const
{
    const Scalar tu = dh_du(Base::getUFromLocalCoordinates(_localQ), Base::getVFromLocalCoordinates(_localQ));
    return VectorType(tu, Scalar(1), Scalar(0)).normalized();
}

template <class DataPoint, class _NFilter, typename T>
    requires WAVEJET_REQUIREMENTS
typename WaveJetImpl<DataPoint, _NFilter, T>::VectorType WaveJetImpl<DataPoint, _NFilter, T>::heightTangentVLocal(
    const VectorType& _localQ) const
{
    const Scalar tv = dh_dv(Base::getUFromLocalCoordinates(_localQ), Base::getVFromLocalCoordinates(_localQ));
    return VectorType(tv, Scalar(0), Scalar(1)).normalized();
}
