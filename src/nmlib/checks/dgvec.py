from .._rt import cos

def dgvec(_X, _G):
    """Subsidiary to"""
    X = _X[0][_X[1]]
    G_, oG_ = _G
    oG = oG_ - 1
    G_[oG+1] = 0.0
    G_[oG+2] = 1.0 + cos(X)
    return
