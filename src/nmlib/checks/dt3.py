from .df3s import df3s

def dt3(_X):
    """Subsidiary to"""
    DT3 = 0.0
    X = _X[0][_X[1]]
    A = B = X1 = Y = 0.0
    A = 0.0
    B = 5.0
    X1 = X + 1.0
    Y = (B - A)/X1 + A
    DT3 = (B - A)*df3s(([Y], 0))/X1/X1
    return DT3
