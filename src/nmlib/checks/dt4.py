from .df4s import df4s

def dt4(_X):
    """Subsidiary to"""
    DT4 = 0.0
    X = _X[0][_X[1]]
    A = B = X1 = Y = 0.0
    A = 0.0
    B = 1.0
    X1 = X + 1.0
    Y = (B - A)/X1 + A
    DT4 = (B - A)*df4s(([Y], 0))/X1/X1
    return DT4
