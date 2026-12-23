from .._rt import sqrt

def df0s(_X):
    """Subsidiary to"""
    DF0S = 0.0
    X = _X[0][_X[1]]
    DF0S = 0.0
    if X != 0.0:
        DF0S = 1.0/sqrt(X)
    return DF0S
