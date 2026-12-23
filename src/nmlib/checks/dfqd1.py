from .._rt import sqrt

def dfqd1(_X):
    """Function evaluator for DQNC79 and DGAUS8 quick checks."""
    DFQD1 = 0.0
    X = _X[0][_X[1]]
    DFQD1 = 0.0
    if X > 0.0:
        DFQD1 = 1.0/sqrt(X)
    return DFQD1
