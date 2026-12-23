from .df5s import df5s

def dt5(_X):
    """Subsidiary to"""
    DT5 = 0.0
    X = _X[0][_X[1]]
    A = B = X1 = Y = 0.0
    A = 0.0
    B = 1.0
    X1 = X + 1.0
    Y = (B - A)/X1 + A
    DT5 = (B - A)*df5s(([Y], 0))/X1/X1
    return DT5
