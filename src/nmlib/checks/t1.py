from .f1s import f1s

def t1(_X):
    """Subsidiary to"""
    T1 = 0.0
    X = _X[0][_X[1]]
    A = B = X1 = Y = 0.0
    A = 0.0
    B = 1.0
    X1 = X + 1.0
    Y = (B - A)/X1 + A
    T1 = (B - A)*f1s(([Y], 0))/X1/X1
    return T1
