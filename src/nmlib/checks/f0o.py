from .._rt import sin

def f0o(_X):
    """Subsidiary to"""
    F0O = 0.0
    X = _X[0][_X[1]]
    F0O = (2.0*sin(X))**14
    return F0O
