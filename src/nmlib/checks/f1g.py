from .._rt import sin

PI = 3.141592653589793

def f1g(_X):
    """Subsidiary to"""
    F1G = 0.0
    X = _X[0][_X[1]]
    F1G = 2.0/(2.0 + sin(10.0*PI*X))
    return F1G
