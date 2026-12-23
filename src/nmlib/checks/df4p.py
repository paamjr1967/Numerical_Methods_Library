from .._rt import sqrt

def df4p(_X):
    """Subsidiary to"""
    DF4P = 0.0
    X = _X[0][_X[1]]
    DF4P = 0.0
    if X > 0.0:
        DF4P = 1.0/(X*sqrt(X))
    return DF4P
