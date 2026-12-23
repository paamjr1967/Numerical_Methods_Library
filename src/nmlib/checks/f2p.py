from .._rt import sin

def f2p(_X):
    """Subsidiary to"""
    F2P = 0.0
    X = _X[0][_X[1]]
    F2P = sin(314.159*X)/(3.14159*X)
    return F2P
