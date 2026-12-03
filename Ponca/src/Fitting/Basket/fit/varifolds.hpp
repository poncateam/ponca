template <class DataPoint, class _NFilter, typename T>
    requires VARIFOLD_REQUIREMENTS
void VarifoldImpl<DataPoint, _NFilter, T>::init()
{
    Base::init();

    m_P.setZero();
    m_planeNormal.setZero();

    m_Bnum.setZero();
    m_Bdenom          = Scalar(0);
    m_normalAgreement = Scalar(0);

    m_B.setZero();
    m_II.setZero();
}

template <class DataPoint, class _NFilter, typename T>
    requires VARIFOLD_REQUIREMENTS
void VarifoldImpl<DataPoint, _NFilter, T>::startNewPass()
{
    // Once the plane is ready, the base accumulators must be kept (they define the plane)
    if (!Status::ready())
        Base::startNewPass();

    m_Bnum.setZero();
    m_Bdenom          = Scalar(0);
    m_normalAgreement = Scalar(0);
}

template <class DataPoint, class _NFilter, typename T>
    requires VARIFOLD_REQUIREMENTS
void VarifoldImpl<DataPoint, _NFilter, T>::addLocalNeighbor(Scalar w, const VectorType& localQ,
                                                            const DataPoint& attributes)
{
    if (!Status::ready())
    {
        Base::addLocalNeighbor(w, localQ, attributes);
        return;
    }

    const VectorType n_l = attributes.normal().normalized();
    m_normalAgreement += w * n_l.dot(m_planeNormal);

    const Scalar d_l = localQ.norm();

    if (d_l < Eigen::NumTraits<Scalar>::dummy_precision())
        return;

    // Varifold weight: derivative of the kernel profile
    const Scalar t    = Base::getNeighborFilter().evalScale();
    const Scalar rhop = -Base::getNeighborFilter().weightKernel().df(d_l / t);

    const MatrixType P_l    = MatrixType::Identity() - n_l * n_l.transpose();
    const MatrixType deltaP = P_l - (MatrixType::Identity() - m_planeNormal * m_planeNormal.transpose());

    const VectorType u = P_l * (localQ / d_l);
    const VectorType a = P_l * m_planeNormal;

    const MatrixType a1 = u * a.transpose();

    m_Bnum += rhop * (a1 + a1.transpose() - u.dot(m_planeNormal) * deltaP);
    m_Bdenom += rhop * d_l;
}

template <class DataPoint, class _NFilter, typename T>
    requires VARIFOLD_REQUIREMENTS
FIT_RESULT VarifoldImpl<DataPoint, _NFilter, T>::finalize()
{
    PONCA_MULTIARCH_STD_MATH(abs);

    if (!Status::ready())
    {
        const FIT_RESULT res = Base::finalize();

        // Plane fitting failed: forward its status, no other pass would help
        if (!Status::ready())
            return res;

        if (!Base::plane().isValid())
            return Base::m_eCurrentState = UNDEFINED;

        m_P           = Base::tangentPlaneBasisMat();
        m_planeNormal = m_P.row(0).transpose();

        return Base::m_eCurrentState = NEED_OTHER_PASS;
    }

    if (abs(m_Bdenom) <= Eigen::NumTraits<Scalar>::dummy_precision())
        return Base::m_eCurrentState = UNDEFINED;

    m_B = (Scalar(Dim - 1) / Scalar(2)) * m_Bnum / m_Bdenom;

    // Flip normal if thhey are mis-aligned. B is linear in the normals
    if (m_normalAgreement < Scalar(0))
    {
        m_P.row(0) *= Scalar(-1);
        m_P.row(1) *= Scalar(-1);
        m_planeNormal = -m_planeNormal;
        m_B           = -m_B;
    }

    // Second fundamental form in the tangent basis. The Weingarten map (and its sign convention) is computed from
    // the fundamental forms by FundamentalFormWeingartenEstimator
    const auto Q = m_P.template bottomRows<Dim - 1>().eval();
    m_II         = Q * m_B * Q.transpose();

    return Base::m_eCurrentState = STABLE;
}
