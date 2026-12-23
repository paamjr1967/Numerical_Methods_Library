from .._rt import _pow

def f1c(_X):
    """Subsidiary to"""
    F1C = 0.0
    X = _X[0][_X[1]]
    F1C = 0.0
    if X != 0.33:
        F1C = (X - 0.5)*_pow(abs(X - 0.33), -0.9)
    return F1C
