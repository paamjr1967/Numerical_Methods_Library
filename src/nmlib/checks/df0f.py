from .._rt import sin, sqrt

def df0f(_X):
    """Subsidiary to"""
    DF0F = 0.0
    X = _X[0][_X[1]]
    DF0F = 0.0
    if X != 0.0:
        DF0F = sin(50.0*X)/(X*sqrt(X))
    return DF0F
