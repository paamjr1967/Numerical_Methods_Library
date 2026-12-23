from .._rt import _pow

def f2n(_X):
    """Subsidiary to"""
    F2N = 0.0
    X = _X[0][_X[1]]
    F2N = _pow(X, -0.9)
    return F2N
