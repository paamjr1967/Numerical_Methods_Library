from .._rt import sqrt

def f5s(_X):
    """Subsidiary to"""
    F5S = 0.0
    X = _X[0][_X[1]]
    F5S = 0.0
    if X != 0.0:
        F5S = 1.0/(X*sqrt(X))
    return F5S
