from .._rt import _common, _idiv, _imod, csqrt, sqrt
from .bsrh import bsrh
from .ppsgf import ppsgf
from .ppspf import ppspf
from .psgf import psgf

C_CBLKT = _common('CBLKT', 7)

def ppadd(_N, _IERROR, _A, _C, _CBP, _BP, _BH):
    """Subsidiary to BLKTRI"""
    N = _N[0][_N[1]]
    IERROR_, oIERROR = _IERROR
    IZ_ = [0]
    CX = FSG = HSG = DD = F = FP = FPP = CDIS = R1 = R2 = R3 = complex(0.0, 0.0)
    SCNV = XL = DB = SGN = XR = XM = PSG = 0.0
    J = NT = MODIZ = IS = IF = IG = IT = ICV = I3 = NHALF = 0
    A_, oA_ = _A
    oA = oA_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    CBP_, oCBP_ = _CBP
    oCBP = oCBP_ - 1
    BP_, oBP_ = _BP
    oBP = oBP_ - 1
    BH_, oBH_ = _BH
    oBH = oBH_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            SCNV = sqrt(C_CBLKT[3])
            IZ_[0] = N
            _t2 = BP_[oBP+N] - BP_[oBP+1]
            if _t2 < 0:
                _p1 = 101
                continue
            if _t2 == 0:
                _p1 = 142
                continue
            _p1 = 103
            continue
        if _p1 == 101:
            for J in range(1, N + 1):
                NT = N - J
                BH_[oBH+J] = BP_[oBP+NT+1]
            _p1 = 105
            continue
        if _p1 == 103:
            for J in range(1, N + 1):
                BH_[oBH+J] = BP_[oBP+J]
            _p1 = 105
        if _p1 == 105:
            C_CBLKT[5] = 0
            MODIZ = _imod(IZ_[0], 2)
            IS = 1
            _t3 = MODIZ
            if _t3 < 0:
                _p1 = 106
                continue
            if _t3 == 0:
                _p1 = 107
                continue
            _p1 = 106
            continue
        if _p1 == 106:
            _t4 = A_[oA+1]
            if _t4 < 0:
                _p1 = 110
                continue
            if _t4 == 0:
                _p1 = 142
                continue
            _p1 = 107
            continue
        if _p1 == 107:
            XL = BH_[oBH+1]
            DB = BH_[oBH+3] - BH_[oBH+1]
            while True:
                XL = XL - DB
                _t5 = psgf(([XL], 0), (IZ_, 0), _C, _A, _BH)
                if _t5 <= 0:
                    continue
                _p1 = 109
                _j = 109
                break
            if _j:
                _j = 0; continue
            _p1 = 109
        if _p1 == 109:
            SGN = -1.0
            CBP_[oCBP+1] = complex(bsrh(([XL], 0), (BH_, oBH+1), (IZ_, 0), _C, _A, _BH, psgf, ([SGN], 0)), 0.0)
            IS = 2
            _p1 = 110
        if _p1 == 110:
            IF = IZ_[0] - 1
            _t6 = MODIZ
            if _t6 < 0:
                _p1 = 111
                continue
            if _t6 == 0:
                _p1 = 112
                continue
            _p1 = 111
            continue
        if _p1 == 111:
            _t7 = A_[oA+1]
            if _t7 < 0:
                _p1 = 112
                continue
            if _t7 == 0:
                _p1 = 142
                continue
            _p1 = 115
            continue
        if _p1 == 112:
            XR = BH_[oBH+IZ_[0]]
            DB = BH_[oBH+IZ_[0]] - BH_[oBH+IZ_[0]-2]
            while True:
                XR = XR + DB
                _t8 = psgf(([XR], 0), (IZ_, 0), _C, _A, _BH)
                if _t8 < 0:
                    continue
                _p1 = 114
                _j = 114
                break
            if _j:
                _j = 0; continue
            _p1 = 114
        if _p1 == 114:
            SGN = 1.0
            CBP_[oCBP+IZ_[0]] = complex(bsrh((BH_, oBH+IZ_[0]), ([XR], 0), (IZ_, 0), _C, _A, _BH, psgf, ([SGN], 0)), 0.0)
            IF = IZ_[0] - 2
            _p1 = 115
        if _p1 == 115:
            for IG in range(IS, IF + 1, 2):
                _p9 = 0
                while True:
                    if _p9 == 0:
                        XL = BH_[oBH+IG]
                        XR = BH_[oBH+IG+1]
                        SGN = -1.0
                        XM = bsrh(([XL], 0), ([XR], 0), (IZ_, 0), _C, _A, _BH, ppspf, ([SGN], 0))
                        PSG = psgf(([XM], 0), (IZ_, 0), _C, _A, _BH)
                        _t10 = abs(PSG) - C_CBLKT[2]
                        if _t10 <= 0:
                            _p9 = 118
                            continue
                        _p9 = 116
                        continue
                    if _p9 == 116:
                        _t11 = PSG*ppsgf(([XM], 0), (IZ_, 0), _C, _A, _BH)
                        if _t11 < 0:
                            _p9 = 117
                            continue
                        if _t11 == 0:
                            _p9 = 118
                            continue
                        _p9 = 119
                        continue
                    if _p9 == 117:
                        SGN = 1.0
                        CBP_[oCBP+IG] = complex(bsrh((BH_, oBH+IG), ([XM], 0), (IZ_, 0), _C, _A, _BH, psgf, ([SGN], 0)), 0.0)
                        SGN = -1.0
                        CBP_[oCBP+IG+1] = complex(bsrh(([XM], 0), (BH_, oBH+IG+1), (IZ_, 0), _C, _A, _BH, psgf, ([SGN], 0)), 0.0)
                        _j = 136
                        break
                    if _p9 == 118:
                        CBP_[oCBP+IG] = complex(XM, 0.0)
                        CBP_[oCBP+IG+1] = complex(XM, 0.0)
                        _j = 136
                        break
                    if _p9 == 119:
                        IT = 0
                        ICV = 0
                        CX = complex(XM, 0.0)
                        while True:
                            _p12 = 0
                            while True:
                                if _p12 == 0:
                                    FSG = complex(1.0, 0.0)
                                    HSG = complex(1.0, 0.0)
                                    FP = complex(0.0, 0.0)
                                    FPP = complex(0.0, 0.0)
                                    for J in range(1, IZ_[0] + 1):
                                        DD = 1.0/(CX - BH_[oBH+J])
                                        FSG = FSG*A_[oA+J]*DD
                                        HSG = HSG*C_[oC+J]*DD
                                        FP = FP + DD
                                        FPP = FPP - DD*DD
                                    _t13 = MODIZ
                                    if _t13 < 0:
                                        _p12 = 123
                                        continue
                                    if _t13 == 0:
                                        _p12 = 122
                                        continue
                                    _p12 = 123
                                    continue
                                if _p12 == 122:
                                    F = complex(1.0, 0.0) - FSG - HSG
                                    _p12 = 124
                                    continue
                                if _p12 == 123:
                                    F = complex(1.0, 0.0) + FSG + HSG
                                    _p12 = 124
                                if _p12 == 124:
                                    I3 = 0
                                    _t14 = abs(FP)
                                    if _t14 <= 0:
                                        _p12 = 126
                                        continue
                                    _p12 = 125
                                    continue
                                if _p12 == 125:
                                    I3 = 1
                                    R3 = -(F/FP)
                                    _p12 = 126
                                if _p12 == 126:
                                    _t15 = abs(FPP)
                                    if _t15 <= 0:
                                        _p12 = 132
                                        continue
                                    _p12 = 127
                                    continue
                                if _p12 == 127:
                                    CDIS = csqrt(FP*FP - 2.0*F*FPP)
                                    R1 = CDIS - FP
                                    R2 = -FP - CDIS
                                    _t16 = abs(R1) - abs(R2)
                                    if _t16 <= 0:
                                        _p12 = 129
                                        continue
                                    _p12 = 128
                                    continue
                                if _p12 == 128:
                                    R1 = R1/FPP
                                    _p12 = 130
                                    continue
                                if _p12 == 129:
                                    R1 = R2/FPP
                                    _p12 = 130
                                if _p12 == 130:
                                    R2 = 2.0*F/FPP/R1
                                    if abs(R2) < abs(R1):
                                        R1 = R2
                                    _t17 = I3
                                    if _t17 <= 0:
                                        _p12 = 133
                                        continue
                                    _p12 = 131
                                    continue
                                if _p12 == 131:
                                    if abs(R3) < abs(R1):
                                        R1 = R3
                                    _p12 = 133
                                    continue
                                if _p12 == 132:
                                    R1 = R3
                                    _p12 = 133
                                if _p12 == 133:
                                    CX = CX + R1
                                    IT = IT + 1
                                    if IT > 50:
                                        _p1 = 142
                                        _j = 142
                                        break
                                    if abs(R1) > SCNV:
                                        _j = 120
                                        break
                                    _t18 = ICV
                                    if _t18 <= 0:
                                        _p12 = 134
                                        continue
                                    _p9 = 135
                                    _j = 135
                                    break
                                if _p12 == 134:
                                    ICV = 1
                                    _j = 120
                                    break
                                break
                            if _j in (120,):
                                _j = 0; continue
                            if _j: break
                            break
                        if _j in (135,):
                            _j = 0; continue
                        if _j: break
                        _p9 = 135
                    if _p9 == 135:
                        CBP_[oCBP+IG] = CX
                        CBP_[oCBP+IG+1] = CX.conjugate()
                    break
                if _j in (136,):
                    _j = 0; continue
                if _j: break
            if _j:
                _j = 0; continue
            _t19 = abs(CBP_[oCBP+N]) - abs(CBP_[oCBP+1])
            if _t19 < 0:
                _p1 = 137
                continue
            if _t19 == 0:
                _p1 = 142
                continue
            _p1 = 139
            continue
        if _p1 == 137:
            NHALF = _idiv(N, 2)
            for J in range(1, NHALF + 1):
                NT = N - J
                CX = CBP_[oCBP+J]
                CBP_[oCBP+J] = CBP_[oCBP+NT+1]
                CBP_[oCBP+NT+1] = CX
            _p1 = 139
        if _p1 == 139:
            C_CBLKT[5] = 1
            for J in range(2, IZ_[0] + 1):
                _t20 = CBP_[oCBP+J].imag
                if _t20 < 0:
                    _p1 = 143
                    _j = 143
                    break
                if _t20 == 0:
                    continue
                _p1 = 143
                _j = 143
                break
            if _j:
                _j = 0; continue
            C_CBLKT[5] = 0
            for J in range(2, IZ_[0] + 1):
                BP_[oBP+J] = CBP_[oCBP+J].real
            _p1 = 143
            continue
        if _p1 == 142:
            IERROR_[oIERROR] = 4
            _p1 = 143
        if _p1 == 143:
            return
        break
