from .._rt import _pow

def f4s(_X):
    """Subsidiary to"""
    F4S = 0.0
    X = _X[0][_X[1]]
    if X == 0.33:
        F4S = 0.0
        return F4S
    F4S = _pow(abs(X - 0.33), -0.999)
    return F4S
