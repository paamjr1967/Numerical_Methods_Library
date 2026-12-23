from .._rt import _common, tan

C_DSAVEX = _common('DSAVEX', 2)

def dfmat(_X, _Y, _YP):
    """Subsidiary to"""
    X = _X[0][_X[1]]
    TANX = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    YP_[oYP+1] = Y_[oY+2]
    if X == C_DSAVEX[0]:
        YP_[oYP+2] = -(C_DSAVEX[1]*Y_[oY+2]) - 0.7*Y_[oY+1]
        return
    C_DSAVEX[0] = X
    TANX = tan(X/57.2957795130823)
    C_DSAVEX[1] = 3.0/TANX + 2.0*TANX
    YP_[oYP+2] = -(C_DSAVEX[1]*Y_[oY+2]) - 0.7*Y_[oY+1]
    return
