from .._rt import sin

def f0ws(_X):
    """Subsidiary to"""
    F0WS = 0.0
    X = _X[0][_X[1]]
    F0WS = sin(10.0*X)
    return F0WS
