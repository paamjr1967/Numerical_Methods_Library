from .._rt import _pow

def f1ws(_X):
    """Subsidiary to"""
    F1WS = 0.0
    X = _X[0][_X[1]]
    F1WS = _pow(abs(X - 0.33), -0.999)
    return F1WS
