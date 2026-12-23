from .._rt import sqrt

def df5s(_X):
    """Subsidiary to"""
    DF5S = 0.0
    X = _X[0][_X[1]]
    DF5S = 0.0
    if X != 0.0:
        DF5S = 1.0/(X*sqrt(X))
    return DF5S
