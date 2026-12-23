from .._rt import sqrt

def f2o(_X):
    """Subsidiary to"""
    F2O = 0.0
    X = _X[0][_X[1]]
    F2O = 0.0
    if X != 0.0:
        F2O = 1.0/(X*X*sqrt(X))
    return F2O
