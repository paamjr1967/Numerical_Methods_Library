def dsosfn(_X, _K):
    """Function evaluator for DSOS quick check."""
    DSOSFN = 0.0
    K = _K[0][_K[1]]
    X_, oX_ = _X
    oX = oX_ - 1
    if K == 1:
        DSOSFN = 1.0 - X_[oX+1]
    if K == 2:
        DSOSFN = 10.0*(X_[oX+2] - X_[oX+1]**2)
    return DSOSFN
