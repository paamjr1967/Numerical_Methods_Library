from .._rt import sin, sqrt

def f0f(_X):
    """Subsidiary to"""
    F0F = 0.0
    X = _X[0][_X[1]]
    F0F = 0.0
    if X != 0.0:
        F0F = sin(50.0*X)/(X*sqrt(X))
    return F0F
