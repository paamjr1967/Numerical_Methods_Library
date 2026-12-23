from .._rt import _common, _cview, _drange, _idiv, _imod, _ipow, _sign, sqrt
from .indxb import indxb
from .ppadd import ppadd
from .r1mach import r1mach
from .tevls import tevls

C_CBLKT = _common('CBLKT', 7)

def compb(_N, _IERROR, _AN, _BN, _CN, _B, _AH, _BH):
    """Subsidiary to BLKTRI"""
    N = _N[0][_N[1]]
    IERROR_, oIERROR = _IERROR
    IB_ = [0]
    NB_ = [0]
    LH_ = [0]
    J2_ = [0]
    J1_ = [0]
    BNORM = ARG = D1 = D2 = D3 = 0.0
    J = IF = KDO = L = IR = I2 = I4 = IPL = IFD = I = JS = JF = 0
    LS = NMP = L1 = L2 = N2M2 = 0
    AN_, oAN_ = _AN
    oAN = oAN_ - 1
    BN_, oBN_ = _BN
    oBN = oBN_ - 1
    CN_, oCN_ = _CN
    oCN = oCN_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    AH_, oAH_ = _AH
    oAH = oAH_ - 1
    BH_, oBH_ = _BH
    oBH = oBH_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            C_CBLKT[2] = r1mach(([4], 0))
            BNORM = abs(BN_[oBN+1])
            for J in range(2, C_CBLKT[4] + 1):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        BNORM = max(BNORM, abs(BN_[oBN+J]))
                        ARG = AN_[oAN+J]*CN_[oCN+J-1]
                        _t3 = ARG
                        if _t3 < 0:
                            _p1 = 119
                            _j = 119
                            break
                        _p2 = 101
                        continue
                    if _p2 == 101:
                        B_[oB+J] = _sign(sqrt(ARG), AN_[oAN+J])
                    break
                if _j: break
            if _j:
                _j = 0; continue
            C_CBLKT[3] = C_CBLKT[2]*BNORM
            IF = _ipow(2, C_CBLKT[1])
            KDO = C_CBLKT[1] - 1
            for L in range(1, KDO + 1):
                IR = L - 1
                I2 = _ipow(2, IR)
                I4 = I2 + I2
                IPL = I4 - 1
                IFD = IF - I4
                for I in _drange(I4, IFD, I4):
                    _p4 = 0
                    while True:
                        if _p4 == 0:
                            indxb(([I], 0), ([L], 0), (IB_, 0), (NB_, 0))
                            _t5 = NB_[0]
                            if _t5 <= 0:
                                _j = 108
                                break
                            _p4 = 103
                            continue
                        if _p4 == 103:
                            JS = I - IPL
                            JF = JS + NB_[0] - 1
                            LS = 0
                            for J in range(JS, JF + 1):
                                LS = LS + 1
                                BH_[oBH+LS] = BN_[oBN+J]
                                AH_[oAH+LS] = B_[oB+J]
                            tevls((NB_, 0), _BH, _AH, _IERROR)
                            _t6 = IERROR_[oIERROR]
                            if _t6 < 0:
                                _p1 = 118
                                _j = 118
                                break
                            if _t6 == 0:
                                _p4 = 105
                                continue
                            _p1 = 118
                            _j = 118
                            break
                        if _p4 == 105:
                            LH_[0] = IB_[0] - 1
                            for J in range(1, NB_[0] + 1):
                                LH_[0] = LH_[0] + 1
                                B_[oB+LH_[0]] = -BH_[oBH+J]
                        break
                    if _j: break
                if _j in (108,):
                    _j = 0; continue
                if _j: break
            if _j:
                _j = 0; continue
            for J in range(1, C_CBLKT[4] + 1):
                B_[oB+J] = -BN_[oBN+J]
            _t7 = C_CBLKT[0]
            if _t7 < 0:
                _p1 = 117
                continue
            if _t7 == 0:
                _p1 = 110
                continue
            _p1 = 117
            continue
        if _p1 == 110:
            NMP = C_CBLKT[4] + 1
            NB_[0] = C_CBLKT[4] + NMP
            for J in range(1, NB_[0] + 1):
                _p8 = 0
                while True:
                    if _p8 == 0:
                        L1 = _imod(J - 1, NMP) + 1
                        L2 = _imod(J + C_CBLKT[4] - 1, NMP) + 1
                        ARG = AN_[oAN+L1]*CN_[oCN+L2]
                        _t9 = ARG
                        if _t9 < 0:
                            _p1 = 119
                            _j = 119
                            break
                        _p8 = 111
                        continue
                    if _p8 == 111:
                        BH_[oBH+J] = _sign(sqrt(ARG), -AN_[oAN+L1])
                        AH_[oAH+J] = -BN_[oBN+L1]
                    break
                if _j: break
            if _j:
                _j = 0; continue
            tevls((NB_, 0), _AH, _BH, _IERROR)
            _t10 = IERROR_[oIERROR]
            if _t10 < 0:
                _p1 = 118
                continue
            if _t10 == 0:
                _p1 = 113
                continue
            _p1 = 118
            continue
        if _p1 == 113:
            indxb(([IF], 0), ([C_CBLKT[1] - 1], 0), (J2_, 0), (LH_, 0))
            indxb(([_idiv(IF, 2)], 0), ([C_CBLKT[1] - 1], 0), (J1_, 0), (LH_, 0))
            J2_[0] = J2_[0] + 1
            LH_[0] = J2_[0]
            N2M2 = J2_[0] + C_CBLKT[4] + C_CBLKT[4] - 2
            while True:
                D1 = abs(B_[oB+J1_[0]] - B_[oB+J2_[0]-1])
                D2 = abs(B_[oB+J1_[0]] - B_[oB+J2_[0]])
                D3 = abs(B_[oB+J1_[0]] - B_[oB+J2_[0]+1])
                if not (D2 < D1 and D2 < D3):
                    B_[oB+LH_[0]] = B_[oB+J2_[0]]
                    J2_[0] = J2_[0] + 1
                    LH_[0] = LH_[0] + 1
                    _t11 = J2_[0] - N2M2
                    if _t11 <= 0:
                        continue
                    _p1 = 116
                    _j = 116
                    break
                J2_[0] = J2_[0] + 1
                J1_[0] = J1_[0] + 1
                _t12 = J2_[0] - N2M2
                if _t12 <= 0:
                    continue
                _p1 = 116
                _j = 116
                break
            if _j:
                _j = 0; continue
            _p1 = 116
        if _p1 == 116:
            B_[oB+LH_[0]] = B_[oB+N2M2+1]
            indxb(([IF], 0), ([C_CBLKT[1] - 1], 0), (J1_, 0), (J2_, 0))
            J2_[0] = J1_[0] + NMP + NMP
            ppadd(([C_CBLKT[4] + 1], 0), _IERROR, _AN, _CN, _cview(B_, oB+J1_[0]), (B_, oB+J1_[0]), (B_, oB+J2_[0]))
            _p1 = 117
        if _p1 == 117:
            return
        if _p1 == 118:
            IERROR_[oIERROR] = 4
            return
        if _p1 == 119:
            IERROR_[oIERROR] = 5
            return
        break
