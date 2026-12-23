from .._rt import sin

def df0ws(_X):
    """Subsidiary to"""
    DF0WS = 0.0
    X = _X[0][_X[1]]
    DF0WS = sin(10.0*X)
    return DF0WS
