def sosfnc(_X, _K):
    """Function evaluator for SOS quick check."""
    SOSFNC = 0.0
    K = _K[0][_K[1]]
    X_, oX_ = _X
    oX = oX_ - 1
    if K == 1:
        SOSFNC = 1.0 - X_[oX+1]
    if K == 2:
        SOSFNC = 10.0*(X_[oX+2] - X_[oX+1]**2)
    return SOSFNC
