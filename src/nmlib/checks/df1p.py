from .._rt import _pow

P1 = 0.1428571428571428
P2 = 0.6666666666666667

def df1p(_X):
    """Subsidiary to"""
    DF1P = 0.0
    X = _X[0][_X[1]]
    ALFA1 = ALFA2 = D1 = D2 = 0.0
    ALFA1 = -0.25
    ALFA2 = -0.5
    D1 = abs(X - P1)
    D2 = abs(X - P2)
    DF1P = 0.0
    if D1 != 0.0 and D2 != 0.0:
        DF1P = _pow(D1, ALFA1) + _pow(D2, ALFA2)
    return DF1P
