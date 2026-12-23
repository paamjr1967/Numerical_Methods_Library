from .._rt import sin

def f2s(_X):
    """Subsidiary to"""
    F2S = 0.0
    X = _X[0][_X[1]]
    F2S = 100.0
    if X != 0.0:
        F2S = sin(314.159*X)/(3.14159*X)
    return F2S
