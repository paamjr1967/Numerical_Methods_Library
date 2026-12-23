def tridq(_MR, _A, _B, _C, _Y, _D):
    """Subsidiary to POIS3D"""
    MR = _MR[0][_MR[1]]
    M = MM1 = I = IP = 0
    Z = 0.0
    A_, oA_ = _A
    oA = oA_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    M = MR
    MM1 = M - 1
    Z = 1.0/B_[oB+1]
    D_[oD+1] = C_[oC+1]*Z
    Y_[oY+1] = Y_[oY+1]*Z
    _r1 = range(2, MM1 + 1)
    for I in _r1:
        Z = 1.0/(B_[oB+I] - A_[oA+I]*D_[oD+I-1])
        D_[oD+I] = C_[oC+I]*Z
        Y_[oY+I] = (Y_[oY+I] - A_[oA+I]*Y_[oY+I-1])*Z
    else: I = _r1.start + len(_r1)*_r1.step
    Z = B_[oB+M] - A_[oA+M]*D_[oD+MM1]
    if Z == 0.0:
        Y_[oY+M] = 0.0
    else:
        Y_[oY+M] = (Y_[oY+M] - A_[oA+M]*Y_[oY+MM1])/Z
    for IP in range(1, MM1 + 1):
        I = M - IP
        Y_[oY+I] = Y_[oY+I] - D_[oD+I]*Y_[oY+I+1]
    return
