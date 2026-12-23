from .._rt import _pow

def f3g(_X):
    """Subsidiary to"""
    F3G = 0.0
    X = _X[0][_X[1]]
    F3G = _pow(abs(X - 0.33), -0.9)
    return F3G
