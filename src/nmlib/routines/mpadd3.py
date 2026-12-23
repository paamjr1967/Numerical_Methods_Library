from .._rt import _common

C_MPCOM = _common('MPCOM', 35)

def mpadd3(_X, _Y, _S, _MED, _RE):
    """Subsidiary to DQDOTA and DQDOTI"""
    S = _S[0][_S[1]]
    MED = _MED[0][_MED[1]]
    RE_, oRE = _RE
    C = TED = I2 = I = J = I2P = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            TED = C_MPCOM[1] + MED
            I2 = C_MPCOM[1] + 4
            I = I2
            C = 0
            while True:
                if not I <= TED:
                    C_MPCOM[I+4] = 0
                    I = I - 1
                    continue
                break
            if S < 0:
                _p1 = 130
                continue
            if not I < C_MPCOM[1]:
                while True:
                    J = I - MED
                    C_MPCOM[I+4] = X_[oX+J+2]
                    I = I - 1
                    if I > C_MPCOM[1]:
                        continue
                    break
            while True:
                if not I <= MED:
                    J = I - MED
                    C = Y_[oY+I+2] + X_[oX+J+2] + C
                    if not C < C_MPCOM[0]:
                        C_MPCOM[I+4] = C - C_MPCOM[0]
                        C = 1
                        I = I - 1
                        continue
                    C_MPCOM[I+4] = C
                    C = 0
                    I = I - 1
                    continue
                break
            while True:
                if I <= 0:
                    if C == 0:
                        return
                    I2P = I2 + 1
                    _r2 = range(2, I2 + 1)
                    for J in _r2:
                        I = I2P - J
                        C_MPCOM[I+5] = C_MPCOM[I+4]
                    else: J = _r2.start + len(_r2)*_r2.step
                    C_MPCOM[5] = 1
                    RE_[oRE] = RE_[oRE] + 1
                    return
                C = Y_[oY+I+2] + C
                if not C < C_MPCOM[0]:
                    C_MPCOM[I+4] = 0
                    C = 1
                    I = I - 1
                    continue
                break
            _p1 = 70
        if _p1 == 70:
            C_MPCOM[I+4] = C
            I = I - 1
            while True:
                if I <= 0:
                    return
                C_MPCOM[I+4] = Y_[oY+I+2]
                I = I - 1
                continue
            _p1 = 110
        if _p1 == 110:
            J = I - MED
            C_MPCOM[I+4] = C - X_[oX+J+2]
            C = 0
            if not C_MPCOM[I+4] >= 0:
                C = -1
                C_MPCOM[I+4] = C_MPCOM[I+4] + C_MPCOM[0]
            I = I - 1
            _p1 = 130
        if _p1 == 130:
            if I > C_MPCOM[1]:
                _p1 = 110
                continue
            while True:
                if not I <= MED:
                    J = I - MED
                    C = Y_[oY+I+2] + C - X_[oX+J+2]
                    if not C >= 0:
                        C_MPCOM[I+4] = C + C_MPCOM[0]
                        C = -1
                        I = I - 1
                        continue
                    C_MPCOM[I+4] = C
                    C = 0
                    I = I - 1
                    continue
                break
            while True:
                if I <= 0:
                    return
                C = Y_[oY+I+2] + C
                if C >= 0:
                    _p1 = 70
                    _j = 70
                    break
                C_MPCOM[I+4] = C + C_MPCOM[0]
                C = -1
                I = I - 1
                continue
            if _j:
                _j = 0; continue
        break
