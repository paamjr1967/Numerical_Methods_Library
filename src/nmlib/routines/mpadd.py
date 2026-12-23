from .mpadd2 import mpadd2

def mpadd(_X, _Y, _Z):
    """Subsidiary to DQDOTA and DQDOTI"""
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    mpadd2(_X, _Y, _Z, _Y, ([0], 0))
    return
