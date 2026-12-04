
template <class DataPoint, class _NFilter, typename T>
    requires PARABOLIC_CYLINDER_FIT_REQUIREMENTS
void ParabolicCylinderFitImpl<DataPoint, _NFilter, T>::init()
{
    Base::init();

    m_A.setZero();
    m_b.setZero();

    m_fullQuadric.setZero();
    m_alpha = Scalar(0);
}

template <class DataPoint, class _NFilter, typename T>
    requires PARABOLIC_CYLINDER_FIT_REQUIREMENTS
void ParabolicCylinderFitImpl<DataPoint, _NFilter, T>::addLocalNeighbor(Scalar w, const VectorType& localQ,
                                                                        const DataPoint& attributes)
{
    if (!Status::ready())
    {
        Base::addLocalNeighbor(w, localQ, attributes);
    }
    else 
    {
        if (Base::plane().isValid())
            return;

        const VectorType local = Base::worldToTangentPlane(attributes.pos());
        const Scalar& h        = Base::getHFromLocalCoordinates(local);
        const Scalar& u        = Base::getUFromLocalCoordinates(local);
        const Scalar& v        = Base::getVFromLocalCoordinates(local);

        HeightFieldCoefficients p;
        p << u * u, v * v, u * v, u, v, Scalar(1);
        m_A += w * p * p.transpose();
        m_b += w * h * p;
    }
}

template <class DataPoint, class _NFilter, typename T>
    requires PARABOLIC_CYLINDER_FIT_REQUIREMENTS
FIT_RESULT ParabolicCylinderFitImpl<DataPoint, _NFilter, T>::finalize()
{
    PONCA_MULTIARCH_STD_MATH(abs);

    // first pass: fit the support plane
    if (!Status::ready())
    {
        const FIT_RESULT res = Base::finalize();

        if (!Status::ready())
            return res;
        
        if (!Base::plane().isValid())
            return Base::m_eCurrentState = UNDEFINED;
        
        return Base::m_eCurrentState = NEED_OTHER_PASS;
    }

    if (Base::getNumNeighbors() == 0)
        return Base::m_eCurrentState = UNDEFINED;

    const int svdOptions = Eigen::ComputeFullU | Eigen::ComputeFullV;

    m_fullQuadric = m_A.jacobiSvd(svdOptions).solve(m_b);

    Matrix2 Q;
    Q << m_fullQuadric(0), m_fullQuadric(2) / Scalar(2), m_fullQuadric(2) / Scalar(2), m_fullQuadric(1);

    // 2. Principal directions of the quadratic form
    Eigen::SelfAdjointEigenSolver<Matrix2> eig;
    eig.computeDirect(Q);
    const Vector2& values = eig.eigenvalues();

    const int i0         = (abs(values(0)) > abs(values(1))) ? 0 : 1;
    const int i1         = 1 - i0;
    const Scalar lambda0 = values(i0);
    const Scalar lambda1 = values(i1);
    const Vector2 eu     = eig.eigenvectors().col(i0).normalized();
    const Vector2 ev     = eig.eigenvectors().col(i1).normalized();

    const Scalar t     = Base::getNeighborFilter().evalScale();
    const Scalar denom = abs(lambda0) + Scalar(1) / t;
    m_alpha            = (denom > Eigen::NumTraits<Scalar>::dummy_precision())
                             ? Scalar(2) * (abs(lambda0) - abs(lambda1)) / denom
                             : Scalar(1);
    m_alpha            = (m_alpha < Scalar(1)) ? m_alpha : Scalar(1);
    m_alpha            = (m_alpha > Scalar(0)) ? m_alpha : Scalar(0);

    Eigen::Matrix<Scalar, 6, 4> Tm;
    Tm.col(0) << eu(0) * eu(0), eu(1) * eu(1), Scalar(2) * eu(0) * eu(1), Scalar(0), Scalar(0), Scalar(0);
    Tm.col(1) << Scalar(0), Scalar(0), Scalar(0), eu(0), eu(1), Scalar(0);
    Tm.col(2) << Scalar(0), Scalar(0), Scalar(0), ev(0), ev(1), Scalar(0);
    Tm.col(3) << Scalar(0), Scalar(0), Scalar(0), Scalar(0), Scalar(0), Scalar(1);

    const Eigen::Matrix<Scalar, 4, 4> A4 = Tm.transpose() * m_A * Tm;
    const Eigen::Matrix<Scalar, 4, 1> b4 = Tm.transpose() * m_b;
    const Eigen::Matrix<Scalar, 4, 1> P4 = A4.jacobiSvd(svdOptions).solve(b4);

    const Scalar a = m_alpha * P4(0);

    const Eigen::Matrix<Scalar, 6, 3> Tl = Tm.template rightCols<3>();
    const HeightFieldCoefficients q0     = a * Tm.col(0);
    const Eigen::Matrix<Scalar, 3, 3> A3 = Tl.transpose() * m_A * Tl;
    const Eigen::Matrix<Scalar, 3, 1> b3 = Tl.transpose() * (m_b - m_A * q0);
    const Eigen::Matrix<Scalar, 3, 1> P3 = A3.jacobiSvd(svdOptions).solve(b3);

    // 6. Store the result in the primitive: l is expressed back in (u,v) coordinates
    Base::parabolicCylinder().setParabolicCylinder(P3(2), P3(0) * eu + P3(1) * ev, a, eu);

    return Base::m_eCurrentState = (Base::getNumNeighbors() < 6) ? UNSTABLE : STABLE;
}
