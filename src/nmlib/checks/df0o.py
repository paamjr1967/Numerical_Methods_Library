from .._rt import sin

def df0o(_X):
    """Subsidiary to"""
    DF0O = 0.0
    X = _X[0][_X[1]]
    DF0O = (2.0*sin(X))**14
    return DF0O
