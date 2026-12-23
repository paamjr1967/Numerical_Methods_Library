from .._rt import cos, exp

def dfqd2(_X):
    """Function evaluator for DQNC79 and DGAUS8 quick checks."""
    DFQD2 = 0.0
    X = _X[0][_X[1]]
    DFQD2 = exp(X)*cos(10.0*X)
    return DFQD2
