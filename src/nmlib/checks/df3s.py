def df3s(_X):
    """Subsidiary to"""
    DF3S = 0.0
    X = _X[0][_X[1]]
    DF3S = 1.0
    if X > 3.141592653589793:
        DF3S = 0.0
    return DF3S
