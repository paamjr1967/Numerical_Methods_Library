from .mpchk import mpchk

def mpunfl(_X):
    """Subsidiary to DQDOTA and DQDOTI"""
    X_, oX_ = _X
    oX = oX_ - 1
    mpchk(([1], 0), ([4], 0))
    X_[oX+1] = 0
    return
