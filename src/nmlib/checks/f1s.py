from .._rt import sin

def f1s(_X):
    """Subsidiary to"""
    F1S = 0.0
    X = _X[0][_X[1]]
    F1S = 2.0/(2.0 + sin(31.4159*X))
    return F1S
