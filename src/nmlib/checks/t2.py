from .f2s import f2s

def t2(_X):
    """Subsidiary to"""
    T2 = 0.0
    X = _X[0][_X[1]]
    A = B = X1 = Y = 0.0
    A = 0.1
    B = 1.0
    X1 = X + 1.0
    Y = (B - A)/X1 + A
    T2 = (B - A)*f2s(([Y], 0))/X1/X1
    return T2
