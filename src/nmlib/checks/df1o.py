def df1o(_X):
    """Subsidiary to"""
    DF1O = 0.0
    X = _X[0][_X[1]]
    DF1O = 1.0
    if X > 3.141592653589793:
        DF1O = 0.0
    return DF1O
