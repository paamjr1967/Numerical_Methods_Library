from .._rt import _common, _drange, _idiv, _ipow
from .inxca import inxca
from .inxcb import inxcb
from .inxcc import inxcc

C_CCBLK = _common('CCBLK', 7)

def cblkt1(_N, _AN, _BN, _CN, _M, _AM, _BM, _CM, _IDIMY, _Y, _B, _W1, _W2, _W3, _WD, _WW, _WU, _PRDCT, _CPRDCT):
    """Subsidiary to CBLKTR"""
    N = _N[0][_N[1]]
    M_, oM = _M
    IDIMY = _IDIMY[0][_IDIMY[1]]
    IM2_ = [0]
    NM2_ = [0]
    IM3_ = [0]
    NM3_ = [0]
    IM1_ = [0]
    NM1_ = [0]
    DUM_ = [0.0]
    IDXC_ = [0]
    NC_ = [0]
    IDXA_ = [0]
    NA_ = [0]
    IP2_ = [0]
    NP2_ = [0]
    IP1_ = [0]
    NP1_ = [0]
    IP3_ = [0]
    NP3_ = [0]
    IZ_ = [0]
    NZ_ = [0]
    IP_ = [0]
    NP_ = [0]
    KDO = L = IR = I2 = I1 = I3 = I4 = IRM1 = IF = I = IPI1 = IPI2 = 0
    IPI3 = J = IZR = LL = IFD = IMI1 = IMI2 = 0
    AN_, oAN_ = _AN
    oAN = oAN_ - 1
    BN_, oBN_ = _BN
    oBN = oBN_ - 1
    CN_, oCN_ = _CN
    oCN = oCN_ - 1
    AM_, oAM_ = _AM
    oAM = oAM_ - 1
    BM_, oBM_ = _BM
    oBM = oBM_ - 1
    CM_, oCM_ = _CM
    oCM = oCM_ - 1
    Y_, oY_ = _Y
    s1Y = IDIMY
    oY = oY_ - s1Y - 1
    B_, oB_ = _B
    oB = oB_ - 1
    W1_, oW1_ = _W1
    oW1 = oW1_ - 1
    W2_, oW2_ = _W2
    oW2 = oW2_ - 1
    W3_, oW3_ = _W3
    oW3 = oW3_ - 1
    WD_, oWD_ = _WD
    oWD = oWD_ - 1
    WW_, oWW_ = _WW
    oWW = oWW_ - 1
    WU_, oWU_ = _WU
    oWU = oWU_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            KDO = C_CCBLK[1] - 1
            _r2 = range(1, KDO + 1)
            for L in _r2:
                IR = L - 1
                I2 = _ipow(2, IR)
                I1 = _idiv(I2, 2)
                I3 = I2 + I1
                I4 = I2 + I2
                IRM1 = IR - 1
                inxcb(([I2], 0), ([IR], 0), (IM2_, 0), (NM2_, 0))
                inxcb(([I1], 0), ([IRM1], 0), (IM3_, 0), (NM3_, 0))
                inxcb(([I3], 0), ([IRM1], 0), (IM1_, 0), (NM1_, 0))
                _PRDCT((NM2_, 0), (B_, oB+IM2_[0]), (NM3_, 0), (B_, oB+IM3_[0]), (NM1_, 0), (B_, oB+IM1_[0]), ([0], 0), (DUM_, 0), (Y_, oY+I2*s1Y+1), _W3, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                IF = _ipow(2, C_CCBLK[1])
                _r3 = _drange(I4, IF, I4)
                for I in _r3:
                    _p4 = 0
                    while True:
                        if _p4 == 0:
                            _t5 = I - C_CCBLK[4]
                            if _t5 <= 0:
                                _p4 = 101
                                continue
                            _j = 108
                            break
                        if _p4 == 101:
                            IPI1 = I + I1
                            IPI2 = I + I2
                            IPI3 = I + I3
                            inxcc(([I], 0), ([IR], 0), (IDXC_, 0), (NC_, 0))
                            _t6 = I - IF
                            if _t6 < 0:
                                _p4 = 102
                                continue
                            _j = 108
                            break
                        if _p4 == 102:
                            inxca(([I], 0), ([IR], 0), (IDXA_, 0), (NA_, 0))
                            inxcb(([I - I1], 0), ([IRM1], 0), (IM1_, 0), (NM1_, 0))
                            inxcb(([IPI2], 0), ([IR], 0), (IP2_, 0), (NP2_, 0))
                            inxcb(([IPI1], 0), ([IRM1], 0), (IP1_, 0), (NP1_, 0))
                            inxcb(([IPI3], 0), ([IRM1], 0), (IP3_, 0), (NP3_, 0))
                            _PRDCT((NM1_, 0), (B_, oB+IM1_[0]), ([0], 0), (DUM_, 0), ([0], 0), (DUM_, 0), (NA_, 0), (AN_, oAN+IDXA_[0]), _W3, _W1, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                            _t7 = IPI2 - C_CCBLK[4]
                            if _t7 <= 0:
                                _p4 = 105
                                continue
                            _p4 = 103
                            continue
                        if _p4 == 103:
                            for J in range(1, M_[oM] + 1):
                                W3_[oW3+J] = complex(0.0, 0.0)
                                W2_[oW2+J] = complex(0.0, 0.0)
                            _p4 = 106
                            continue
                        if _p4 == 105:
                            _PRDCT((NP2_, 0), (B_, oB+IP2_[0]), (NP1_, 0), (B_, oB+IP1_[0]), (NP3_, 0), (B_, oB+IP3_[0]), ([0], 0), (DUM_, 0), (Y_, oY+IPI2*s1Y+1), _W3, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                            _PRDCT((NP1_, 0), (B_, oB+IP1_[0]), ([0], 0), (DUM_, 0), ([0], 0), (DUM_, 0), (NC_, 0), (CN_, oCN+IDXC_[0]), _W3, _W2, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                            _p4 = 106
                        if _p4 == 106:
                            for J in range(1, M_[oM] + 1):
                                Y_[oY+J+I*s1Y] = W1_[oW1+J] + W2_[oW2+J] + Y_[oY+J+I*s1Y]
                        break
                    if _j:
                        _j = 0; continue
                else: I = _r3.start + len(_r3)*_r3.step
            else: L = _r2.start + len(_r2)*_r2.step
            _t8 = C_CCBLK[0]
            if _t8 < 0:
                _p1 = 132
                continue
            if _t8 == 0:
                _p1 = 110
                continue
            _p1 = 132
            continue
        if _p1 == 110:
            IF = _ipow(2, C_CCBLK[1])
            I = _idiv(IF, 2)
            I1 = _idiv(I, 2)
            inxcb(([I - I1], 0), ([C_CCBLK[1] - 2], 0), (IM1_, 0), (NM1_, 0))
            inxcb(([I + I1], 0), ([C_CCBLK[1] - 2], 0), (IP1_, 0), (NP1_, 0))
            inxcb(([I], 0), ([C_CCBLK[1] - 1], 0), (IZ_, 0), (NZ_, 0))
            _PRDCT((NZ_, 0), (B_, oB+IZ_[0]), (NM1_, 0), (B_, oB+IM1_[0]), (NP1_, 0), (B_, oB+IP1_[0]), ([0], 0), (DUM_, 0), (Y_, oY+I*s1Y+1), _W1, _M, _AM, _BM, _CM, _WD, _WW, _WU)
            IZR = I
            for J in range(1, M_[oM] + 1):
                W2_[oW2+J] = W1_[oW1+J]
            for LL in range(2, C_CCBLK[1] + 1):
                L = C_CCBLK[1] - LL + 1
                IR = L - 1
                I2 = _ipow(2, IR)
                I1 = _idiv(I2, 2)
                I = I2
                inxcc(([I], 0), ([IR], 0), (IDXC_, 0), (NC_, 0))
                inxcb(([I], 0), ([IR], 0), (IZ_, 0), (NZ_, 0))
                inxcb(([I - I1], 0), ([IR - 1], 0), (IM1_, 0), (NM1_, 0))
                inxcb(([I + I1], 0), ([IR - 1], 0), (IP1_, 0), (NP1_, 0))
                _PRDCT((NP1_, 0), (B_, oB+IP1_[0]), ([0], 0), (DUM_, 0), ([0], 0), (DUM_, 0), (NC_, 0), (CN_, oCN+IDXC_[0]), _W1, _W1, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                for J in range(1, M_[oM] + 1):
                    W1_[oW1+J] = Y_[oY+J+I*s1Y] + W1_[oW1+J]
                _PRDCT((NZ_, 0), (B_, oB+IZ_[0]), (NM1_, 0), (B_, oB+IM1_[0]), (NP1_, 0), (B_, oB+IP1_[0]), ([0], 0), (DUM_, 0), _W1, _W1, _M, _AM, _BM, _CM, _WD, _WW, _WU)
            for LL in range(2, C_CCBLK[1] + 1):
                L = C_CCBLK[1] - LL + 1
                IR = L - 1
                I2 = _ipow(2, IR)
                I1 = _idiv(I2, 2)
                I4 = I2 + I2
                IFD = IF - I2
                _r9 = _drange(I2, IFD, I4)
                for I in _r9:
                    _p10 = 0
                    while True:
                        if _p10 == 0:
                            _t11 = I - I2 - IZR
                            if _t11 < 0:
                                _j = 117
                                break
                            if _t11 == 0:
                                _p10 = 114
                                continue
                            _j = 117
                            break
                        if _p10 == 114:
                            _t12 = I - C_CCBLK[4]
                            if _t12 <= 0:
                                _p10 = 115
                                continue
                            _j = 118
                            break
                        if _p10 == 115:
                            inxca(([I], 0), ([IR], 0), (IDXA_, 0), (NA_, 0))
                            inxcb(([I], 0), ([IR], 0), (IZ_, 0), (NZ_, 0))
                            inxcb(([I - I1], 0), ([IR - 1], 0), (IM1_, 0), (NM1_, 0))
                            inxcb(([I + I1], 0), ([IR - 1], 0), (IP1_, 0), (NP1_, 0))
                            _PRDCT((NM1_, 0), (B_, oB+IM1_[0]), ([0], 0), (DUM_, 0), ([0], 0), (DUM_, 0), (NA_, 0), (AN_, oAN+IDXA_[0]), _W2, _W2, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                            for J in range(1, M_[oM] + 1):
                                W2_[oW2+J] = Y_[oY+J+I*s1Y] + W2_[oW2+J]
                            _PRDCT((NZ_, 0), (B_, oB+IZ_[0]), (NM1_, 0), (B_, oB+IM1_[0]), (NP1_, 0), (B_, oB+IP1_[0]), ([0], 0), (DUM_, 0), _W2, _W2, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                            IZR = I
                            _t13 = I - C_CCBLK[4]
                            if _t13 < 0:
                                _j = 117
                                break
                            if _t13 == 0:
                                _p1 = 119
                                _j = 119
                                break
                            _j = 117
                            break
                        break
                    if _j in (117,):
                        _j = 0; continue
                    if _j: break
                else: I = _r9.start + len(_r9)*_r9.step
                if _j in (118,):
                    _j = 0; continue
                if _j: break
            if _j:
                _j = 0; continue
            _p1 = 119
        if _p1 == 119:
            for J in range(1, M_[oM] + 1):
                Y_[oY+J+(C_CCBLK[4] + 1)*s1Y] = Y_[oY+J+(C_CCBLK[4] + 1)*s1Y] - CN_[oCN+C_CCBLK[4]+1]*W1_[oW1+J] - AN_[oAN+C_CCBLK[4]+1]*W2_[oW2+J]
            inxcb(([_idiv(IF, 2)], 0), ([C_CCBLK[1] - 1], 0), (IM1_, 0), (NM1_, 0))
            inxcb(([IF], 0), ([C_CCBLK[1] - 1], 0), (IP_, 0), (NP_, 0))
            _t14 = C_CCBLK[5]
            if _t14 < 0:
                _p1 = 121
                continue
            if _t14 == 0:
                _p1 = 122
                continue
            _p1 = 121
            continue
        if _p1 == 121:
            _CPRDCT(([C_CCBLK[4] + 1], 0), (B_, oB+IP_[0]), (NM1_, 0), (B_, oB+IM1_[0]), ([0], 0), (DUM_, 0), ([0], 0), (DUM_, 0), (Y_, oY+(C_CCBLK[4] + 1)*s1Y+1), (Y_, oY+(C_CCBLK[4] + 1)*s1Y+1), _M, _AM, _BM, _CM, _W1, _W3, _WW)
            _p1 = 123
            continue
        if _p1 == 122:
            _PRDCT(([C_CCBLK[4] + 1], 0), (B_, oB+IP_[0]), (NM1_, 0), (B_, oB+IM1_[0]), ([0], 0), (DUM_, 0), ([0], 0), (DUM_, 0), (Y_, oY+(C_CCBLK[4] + 1)*s1Y+1), (Y_, oY+(C_CCBLK[4] + 1)*s1Y+1), _M, _AM, _BM, _CM, _WD, _WW, _WU)
            _p1 = 123
        if _p1 == 123:
            for J in range(1, M_[oM] + 1):
                W1_[oW1+J] = AN_[oAN+1]*Y_[oY+J+(C_CCBLK[4] + 1)*s1Y]
                W2_[oW2+J] = CN_[oCN+C_CCBLK[4]]*Y_[oY+J+(C_CCBLK[4] + 1)*s1Y]
                Y_[oY+J+s1Y] = Y_[oY+J+s1Y] - W1_[oW1+J]
                Y_[oY+J+C_CCBLK[4]*s1Y] = Y_[oY+J+C_CCBLK[4]*s1Y] - W2_[oW2+J]
            _r15 = range(1, KDO + 1)
            for L in _r15:
                IR = L - 1
                I2 = _ipow(2, IR)
                I4 = I2 + I2
                I1 = _idiv(I2, 2)
                I = I4
                inxca(([I], 0), ([IR], 0), (IDXA_, 0), (NA_, 0))
                inxcb(([I - I2], 0), ([IR], 0), (IM2_, 0), (NM2_, 0))
                inxcb(([I - I2 - I1], 0), ([IR - 1], 0), (IM3_, 0), (NM3_, 0))
                inxcb(([I - I1], 0), ([IR - 1], 0), (IM1_, 0), (NM1_, 0))
                _PRDCT((NM2_, 0), (B_, oB+IM2_[0]), (NM3_, 0), (B_, oB+IM3_[0]), (NM1_, 0), (B_, oB+IM1_[0]), ([0], 0), (DUM_, 0), _W1, _W1, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                _PRDCT((NM1_, 0), (B_, oB+IM1_[0]), ([0], 0), (DUM_, 0), ([0], 0), (DUM_, 0), (NA_, 0), (AN_, oAN+IDXA_[0]), _W1, _W1, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                for J in range(1, M_[oM] + 1):
                    Y_[oY+J+I*s1Y] = Y_[oY+J+I*s1Y] - W1_[oW1+J]
            else: L = _r15.start + len(_r15)*_r15.step
            IZR = C_CCBLK[4]
            _r16 = range(1, KDO + 1)
            for L in _r16:
                IR = L - 1
                I2 = _ipow(2, IR)
                I1 = _idiv(I2, 2)
                I3 = I2 + I1
                I4 = I2 + I2
                IRM1 = IR - 1
                _r17 = _drange(I4, IF, I4)
                for I in _r17:
                    _p18 = 0
                    while True:
                        if _p18 == 0:
                            IPI1 = I + I1
                            IPI2 = I + I2
                            IPI3 = I + I3
                            _t19 = IPI2 - IZR
                            if _t19 < 0:
                                _p18 = 127
                                continue
                            if _t19 == 0:
                                _p18 = 128
                                continue
                            _p18 = 127
                            continue
                        if _p18 == 127:
                            _t20 = I - IZR
                            if _t20 < 0:
                                _j = 130
                                break
                            if _t20 == 0:
                                _j = 131
                                break
                            _j = 130
                            break
                        if _p18 == 128:
                            inxcc(([I], 0), ([IR], 0), (IDXC_, 0), (NC_, 0))
                            inxcb(([IPI2], 0), ([IR], 0), (IP2_, 0), (NP2_, 0))
                            inxcb(([IPI1], 0), ([IRM1], 0), (IP1_, 0), (NP1_, 0))
                            inxcb(([IPI3], 0), ([IRM1], 0), (IP3_, 0), (NP3_, 0))
                            _PRDCT((NP2_, 0), (B_, oB+IP2_[0]), (NP1_, 0), (B_, oB+IP1_[0]), (NP3_, 0), (B_, oB+IP3_[0]), ([0], 0), (DUM_, 0), _W2, _W2, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                            _PRDCT((NP1_, 0), (B_, oB+IP1_[0]), ([0], 0), (DUM_, 0), ([0], 0), (DUM_, 0), (NC_, 0), (CN_, oCN+IDXC_[0]), _W2, _W2, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                            for J in range(1, M_[oM] + 1):
                                Y_[oY+J+I*s1Y] = Y_[oY+J+I*s1Y] - W2_[oW2+J]
                            IZR = I
                            _j = 131
                            break
                        break
                    if _j in (130,):
                        _j = 0; continue
                    if _j: break
                else: I = _r17.start + len(_r17)*_r17.step
                if _j:
                    _j = 0; continue
            else: L = _r16.start + len(_r16)*_r16.step
            _p1 = 132
        if _p1 == 132:
            for LL in range(1, C_CCBLK[1] + 1):
                L = C_CCBLK[1] - LL + 1
                IR = L - 1
                IRM1 = IR - 1
                I2 = _ipow(2, IR)
                I1 = _idiv(I2, 2)
                I4 = I2 + I2
                IFD = IF - I2
                _r21 = _drange(I2, IFD, I4)
                for I in _r21:
                    _p22 = 0
                    while True:
                        if _p22 == 0:
                            _t23 = I - C_CCBLK[4]
                            if _t23 <= 0:
                                _p22 = 133
                                continue
                            _j = 143
                            break
                        if _p22 == 133:
                            IMI1 = I - I1
                            IMI2 = I - I2
                            IPI1 = I + I1
                            IPI2 = I + I2
                            inxca(([I], 0), ([IR], 0), (IDXA_, 0), (NA_, 0))
                            inxcc(([I], 0), ([IR], 0), (IDXC_, 0), (NC_, 0))
                            inxcb(([I], 0), ([IR], 0), (IZ_, 0), (NZ_, 0))
                            inxcb(([IMI1], 0), ([IRM1], 0), (IM1_, 0), (NM1_, 0))
                            inxcb(([IPI1], 0), ([IRM1], 0), (IP1_, 0), (NP1_, 0))
                            _t24 = I - I2
                            if _t24 <= 0:
                                _p22 = 134
                                continue
                            _p22 = 136
                            continue
                        if _p22 == 134:
                            for J in range(1, M_[oM] + 1):
                                W1_[oW1+J] = complex(0.0, 0.0)
                            _p22 = 137
                            continue
                        if _p22 == 136:
                            _PRDCT((NM1_, 0), (B_, oB+IM1_[0]), ([0], 0), (DUM_, 0), ([0], 0), (DUM_, 0), (NA_, 0), (AN_, oAN+IDXA_[0]), (Y_, oY+IMI2*s1Y+1), _W1, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                            _p22 = 137
                        if _p22 == 137:
                            _t25 = IPI2 - C_CCBLK[4]
                            if _t25 <= 0:
                                _p22 = 140
                                continue
                            _p22 = 138
                            continue
                        if _p22 == 138:
                            for J in range(1, M_[oM] + 1):
                                W2_[oW2+J] = complex(0.0, 0.0)
                            _p22 = 141
                            continue
                        if _p22 == 140:
                            _PRDCT((NP1_, 0), (B_, oB+IP1_[0]), ([0], 0), (DUM_, 0), ([0], 0), (DUM_, 0), (NC_, 0), (CN_, oCN+IDXC_[0]), (Y_, oY+IPI2*s1Y+1), _W2, _M, _AM, _BM, _CM, _WD, _WW, _WU)
                            _p22 = 141
                        if _p22 == 141:
                            for J in range(1, M_[oM] + 1):
                                W1_[oW1+J] = Y_[oY+J+I*s1Y] + W1_[oW1+J] + W2_[oW2+J]
                            _PRDCT((NZ_, 0), (B_, oB+IZ_[0]), (NM1_, 0), (B_, oB+IM1_[0]), (NP1_, 0), (B_, oB+IP1_[0]), ([0], 0), (DUM_, 0), _W1, (Y_, oY+I*s1Y+1), _M, _AM, _BM, _CM, _WD, _WW, _WU)
                        break
                    if _j:
                        _j = 0; continue
                else: I = _r21.start + len(_r21)*_r21.step
            return
        break
