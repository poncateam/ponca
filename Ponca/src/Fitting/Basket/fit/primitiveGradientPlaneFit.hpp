template <class DataPoint, class _NFilter, typename T>
    requires PRIMITIVE_GRADIENT_PLANE_FIT_REQUIREMENTS
FIT_RESULT PrimitiveGradientPlaneFitImpl<DataPoint, _NFilter, T>::finalize()
{
    if (Base::finalize() == STABLE)
    {
        if (Base::plane().isValid())
            Base::m_eCurrentState = CONFLICT_ERROR_FOUND;

        // Plane shadows primitiveGradient: query the underlying primitive explicitly
        const VectorType evalPos = Base::getNeighborFilter().center();
        const VectorType n       = GradientProvider::primitiveGradient(evalPos).normalized();

        // setPlane expects a position in the local frame
        Base::setPlane(n, Base::getNeighborFrame().convertToLocalBasis(evalPos));

        m_planeBasis = Eigen::HouseholderQR<VectorType>(n).householderQ().transpose();
        if (m_planeBasis.row(0).dot(n) < Scalar(0))
            m_planeBasis.template topRows<2>() *= Scalar(-1);
    }

    return Base::m_eCurrentState;
}

template <class DataPoint, class _NFilter, typename T>
    requires PRIMITIVE_GRADIENT_PLANE_FIT_REQUIREMENTS
typename PrimitiveGradientPlaneFitImpl<DataPoint, _NFilter, T>::VectorType PrimitiveGradientPlaneFitImpl<
    DataPoint, _NFilter, T>::worldToTangentPlane(const VectorType& _q, bool _isPositionVector) const
{
    return m_planeBasis * Base::getNeighborFrame().convertToLocalBasis(_q, _isPositionVector);
}

template <class DataPoint, class _NFilter, typename T>
    requires PRIMITIVE_GRADIENT_PLANE_FIT_REQUIREMENTS
typename PrimitiveGradientPlaneFitImpl<DataPoint, _NFilter, T>::VectorType PrimitiveGradientPlaneFitImpl<
    DataPoint, _NFilter, T>::tangentPlaneToWorld(const VectorType& _q, bool _isPositionVector) const
{
    // The basis is from QR decomposition, we have Q^-1 = Q^T.
    return Base::getNeighborFrame().convertToGlobalBasis(m_planeBasis.transpose() * _q, _isPositionVector);
}

template <class DataPoint, class _NFilter, typename T>
    requires PRIMITIVE_GRADIENT_PLANE_FIT_REQUIREMENTS
typename PrimitiveGradientPlaneFitImpl<DataPoint, _NFilter, T>::MatrixType PrimitiveGradientPlaneFitImpl<
    DataPoint, _NFilter, T>::tangentPlaneBasisMat() const
{
    return m_planeBasis;
}
