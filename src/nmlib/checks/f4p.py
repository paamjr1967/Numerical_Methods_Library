from .._rt import sqrt

def f4p(_X):
    """Subsidiary to"""
    F4P = 0.0
    X = _X[0][_X[1]]
    F4P = 0.0
    if X > 0.0:
        F4P = 1.0/(X*sqrt(X))
    return F4P
