from .._rt import _common

C_MPCOM = _common('MPCOM', 35)

def mpstr(_X, _Y):
    """Subsidiary to DQDOTA and DQDOTI"""
    I = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    for I in range(1, C_MPCOM[1] + 2 + 1):
        Y_[oY+I] = X_[oX+I]
    return
