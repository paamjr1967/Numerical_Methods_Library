from .df2s import df2s

def dt2(_X):
    """Subsidiary to"""
    DT2 = 0.0
    X = _X[0][_X[1]]
    A = B = X1 = Y = 0.0
    A = 0.1
    B = 1.0
    X1 = X + 1.0
    Y = (B - A)/X1 + A
    DT2 = (B - A)*df2s(([Y], 0))/X1/X1
    return DT2
