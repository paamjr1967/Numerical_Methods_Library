from .._rt import sqrt

def df2o(_X):
    """Subsidiary to"""
    DF2O = 0.0
    X = _X[0][_X[1]]
    DF2O = 0.0
    if X != 0.0:
        DF2O = 1.0/(X*X*sqrt(X))
    return DF2O
