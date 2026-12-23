from .._rt import sqrt

def f0s(_X):
    """Subsidiary to"""
    F0S = 0.0
    X = _X[0][_X[1]]
    F0S = 0.0
    if X != 0.0:
        F0S = 1.0/sqrt(X)
    return F0S
