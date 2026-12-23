from .._rt import _idiv, sin
from .cosqb import cosqb
from .cosqf import cosqf
from .cosqi import cosqi
from .cost import cost
from .costi import costi
from .pimach import pimach
from .rfftb import rfftb
from .rfftf import rfftf
from .rffti import rffti
from .sinqb import sinqb
from .sinqf import sinqf
from .sinqi import sinqi
from .sint import sint
from .sinti import sinti
from .tridq import tridq

def pos3d1(_LP, _L, _MP, _M, _N, _A, _B, _C, _LDIMF, _MDIMF, _F, _XRT, _YRT, _T, _D, _WX, _WY, _C1, _C2, _BB):
    """Subsidiary to POIS3D"""
    LP = _LP[0][_LP[1]]
    L = _L[0][_L[1]]
    MP = _MP[0][_MP[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    LDIMF = _LDIMF[0][_LDIMF[1]]
    MDIMF = _MDIMF[0][_MDIMF[1]]
    C1 = _C1[0][_C1[1]]
    C2 = _C2[0][_C2[1]]
    PI = DUM = SCALX = DX = DI = SCALY = DY = DJ = 0.0
    LR = MR = NR = LRDEL = I = MRDEL = J = IFWRD = K = 0
    A_, oA_ = _A
    oA = oA_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    F_, oF_ = _F
    s1F = LDIMF
    s2F = s1F*MDIMF
    oF = oF_ - s1F - s2F - 1
    XRT_, oXRT_ = _XRT
    oXRT = oXRT_ - 1
    YRT_, oYRT_ = _YRT
    oYRT = oYRT_ - 1
    T_, oT_ = _T
    oT = oT_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    WX_, oWX_ = _WX
    oWX = oWX_ - 1
    WY_, oWY_ = _WY
    oWY = oWY_ - 1
    BB_, oBB_ = _BB
    oBB = oBB_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            PI = pimach(([DUM], 0))
            LR = L
            MR = M
            NR = N
            LRDEL = _idiv((LP - 1)*(LP - 3)*(LP - 5), 3)
            SCALX = float(LR + LRDEL)
            DX = PI/(2.0*SCALX)
            _t2 = LP
            if _t2 == 1:
                _p1 = 108
                continue
            if _t2 == 2:
                _p1 = 103
                continue
            if _t2 == 3:
                _p1 = 101
                continue
            if _t2 == 4:
                _p1 = 102
                continue
            if _t2 == 5:
                _p1 = 101
                continue
            _p1 = 101
        if _p1 == 101:
            DI = 0.5
            SCALX = 2.0*SCALX
            _p1 = 104
            continue
        if _p1 == 102:
            DI = 1.0
            _p1 = 104
            continue
        if _p1 == 103:
            DI = 0.0
            _p1 = 104
        if _p1 == 104:
            for I in range(1, LR + 1):
                XRT_[oXRT+I] = -(4.0*C1*sin((I - DI)*DX)**2)
            SCALX = 2.0*SCALX
            _t3 = LP
            if _t3 == 1:
                _p1 = 112
                continue
            if _t3 == 2:
                _p1 = 106
                continue
            if _t3 == 3:
                _p1 = 110
                continue
            if _t3 == 4:
                _p1 = 107
                continue
            if _t3 == 5:
                _p1 = 111
                continue
            _p1 = 106
        if _p1 == 106:
            sinti(([LR], 0), _WX)
            _p1 = 112
            continue
        if _p1 == 107:
            costi(([LR], 0), _WX)
            _p1 = 112
            continue
        if _p1 == 108:
            XRT_[oXRT+1] = 0.0
            XRT_[oXRT+LR] = -(4.0*C1)
            for I in range(3, LR + 1, 2):
                XRT_[oXRT+I-1] = -(4.0*C1*sin((I - 1)*DX)**2)
                XRT_[oXRT+I] = XRT_[oXRT+I-1]
            rffti(([LR], 0), _WX)
            _p1 = 112
            continue
        if _p1 == 110:
            sinqi(([LR], 0), _WX)
            _p1 = 112
            continue
        if _p1 == 111:
            cosqi(([LR], 0), _WX)
            _p1 = 112
        if _p1 == 112:
            MRDEL = _idiv((MP - 1)*(MP - 3)*(MP - 5), 3)
            SCALY = float(MR + MRDEL)
            DY = PI/(2.0*SCALY)
            _t4 = MP
            if _t4 == 1:
                _p1 = 120
                continue
            if _t4 == 2:
                _p1 = 115
                continue
            if _t4 == 3:
                _p1 = 113
                continue
            if _t4 == 4:
                _p1 = 114
                continue
            if _t4 == 5:
                _p1 = 113
                continue
            _p1 = 113
        if _p1 == 113:
            DJ = 0.5
            SCALY = 2.0*SCALY
            _p1 = 116
            continue
        if _p1 == 114:
            DJ = 1.0
            _p1 = 116
            continue
        if _p1 == 115:
            DJ = 0.0
            _p1 = 116
        if _p1 == 116:
            for J in range(1, MR + 1):
                YRT_[oYRT+J] = -(4.0*C2*sin((J - DJ)*DY)**2)
            SCALY = 2.0*SCALY
            _t5 = MP
            if _t5 == 1:
                _p1 = 124
                continue
            if _t5 == 2:
                _p1 = 118
                continue
            if _t5 == 3:
                _p1 = 122
                continue
            if _t5 == 4:
                _p1 = 119
                continue
            if _t5 == 5:
                _p1 = 123
                continue
            _p1 = 118
        if _p1 == 118:
            sinti(([MR], 0), _WY)
            _p1 = 124
            continue
        if _p1 == 119:
            costi(([MR], 0), _WY)
            _p1 = 124
            continue
        if _p1 == 120:
            YRT_[oYRT+1] = 0.0
            YRT_[oYRT+MR] = -(4.0*C2)
            for J in range(3, MR + 1, 2):
                YRT_[oYRT+J-1] = -(4.0*C2*sin((J - 1)*DY)**2)
                YRT_[oYRT+J] = YRT_[oYRT+J-1]
            rffti(([MR], 0), _WY)
            _p1 = 124
            continue
        if _p1 == 122:
            sinqi(([MR], 0), _WY)
            _p1 = 124
            continue
        if _p1 == 123:
            cosqi(([MR], 0), _WY)
            _p1 = 124
        if _p1 == 124:
            IFWRD = 1
            _p1 = 125
        if _p1 == 125:
            for J in range(1, MR + 1):
                for K in range(1, NR + 1):
                    _p6 = 0
                    while True:
                        if _p6 == 0:
                            for I in range(1, LR + 1):
                                T_[oT+I] = F_[oF+I+J*s1F+K*s2F]
                            _t7 = LP
                            if _t7 == 1:
                                _p6 = 127
                                continue
                            if _t7 == 2:
                                _p6 = 130
                                continue
                            if _t7 == 3:
                                _p6 = 131
                                continue
                            if _t7 == 4:
                                _p6 = 134
                                continue
                            if _t7 == 5:
                                _p6 = 135
                                continue
                            _p6 = 127
                        if _p6 == 127:
                            _t8 = IFWRD
                            if _t8 == 1:
                                _p6 = 128
                                continue
                            if _t8 == 2:
                                _p6 = 129
                                continue
                            _p6 = 128
                        if _p6 == 128:
                            rfftf(([LR], 0), _T, _WX)
                            _p6 = 138
                            continue
                        if _p6 == 129:
                            rfftb(([LR], 0), _T, _WX)
                            _p6 = 138
                            continue
                        if _p6 == 130:
                            sint(([LR], 0), _T, _WX)
                            _p6 = 138
                            continue
                        if _p6 == 131:
                            _t9 = IFWRD
                            if _t9 == 1:
                                _p6 = 132
                                continue
                            if _t9 == 2:
                                _p6 = 133
                                continue
                            _p6 = 132
                        if _p6 == 132:
                            sinqf(([LR], 0), _T, _WX)
                            _p6 = 138
                            continue
                        if _p6 == 133:
                            sinqb(([LR], 0), _T, _WX)
                            _p6 = 138
                            continue
                        if _p6 == 134:
                            cost(([LR], 0), _T, _WX)
                            _p6 = 138
                            continue
                        if _p6 == 135:
                            _t10 = IFWRD
                            if _t10 == 1:
                                _p6 = 136
                                continue
                            if _t10 == 2:
                                _p6 = 137
                                continue
                            _p6 = 136
                        if _p6 == 136:
                            cosqf(([LR], 0), _T, _WX)
                            _p6 = 138
                            continue
                        if _p6 == 137:
                            cosqb(([LR], 0), _T, _WX)
                            _p6 = 138
                        if _p6 == 138:
                            for I in range(1, LR + 1):
                                F_[oF+I+J*s1F+K*s2F] = T_[oT+I]
                        break
            _t11 = IFWRD
            if _t11 == 1:
                _p1 = 142
                continue
            if _t11 == 2:
                _p1 = 164
                continue
            _p1 = 142
        if _p1 == 142:
            for I in range(1, LR + 1):
                for K in range(1, NR + 1):
                    _p12 = 0
                    while True:
                        if _p12 == 0:
                            for J in range(1, MR + 1):
                                T_[oT+J] = F_[oF+I+J*s1F+K*s2F]
                            _t13 = MP
                            if _t13 == 1:
                                _p12 = 144
                                continue
                            if _t13 == 2:
                                _p12 = 147
                                continue
                            if _t13 == 3:
                                _p12 = 148
                                continue
                            if _t13 == 4:
                                _p12 = 151
                                continue
                            if _t13 == 5:
                                _p12 = 152
                                continue
                            _p12 = 144
                        if _p12 == 144:
                            _t14 = IFWRD
                            if _t14 == 1:
                                _p12 = 145
                                continue
                            if _t14 == 2:
                                _p12 = 146
                                continue
                            _p12 = 145
                        if _p12 == 145:
                            rfftf(([MR], 0), _T, _WY)
                            _p12 = 155
                            continue
                        if _p12 == 146:
                            rfftb(([MR], 0), _T, _WY)
                            _p12 = 155
                            continue
                        if _p12 == 147:
                            sint(([MR], 0), _T, _WY)
                            _p12 = 155
                            continue
                        if _p12 == 148:
                            _t15 = IFWRD
                            if _t15 == 1:
                                _p12 = 149
                                continue
                            if _t15 == 2:
                                _p12 = 150
                                continue
                            _p12 = 149
                        if _p12 == 149:
                            sinqf(([MR], 0), _T, _WY)
                            _p12 = 155
                            continue
                        if _p12 == 150:
                            sinqb(([MR], 0), _T, _WY)
                            _p12 = 155
                            continue
                        if _p12 == 151:
                            cost(([MR], 0), _T, _WY)
                            _p12 = 155
                            continue
                        if _p12 == 152:
                            _t16 = IFWRD
                            if _t16 == 1:
                                _p12 = 153
                                continue
                            if _t16 == 2:
                                _p12 = 154
                                continue
                            _p12 = 153
                        if _p12 == 153:
                            cosqf(([MR], 0), _T, _WY)
                            _p12 = 155
                            continue
                        if _p12 == 154:
                            cosqb(([MR], 0), _T, _WY)
                            _p12 = 155
                        if _p12 == 155:
                            for J in range(1, MR + 1):
                                F_[oF+I+J*s1F+K*s2F] = T_[oT+J]
                        break
            _t17 = IFWRD
            if _t17 == 1:
                _p1 = 159
                continue
            if _t17 == 2:
                _p1 = 125
                continue
            _p1 = 159
        if _p1 == 159:
            for I in range(1, LR + 1):
                for J in range(1, MR + 1):
                    for K in range(1, NR + 1):
                        BB_[oBB+K] = B_[oB+K] + XRT_[oXRT+I] + YRT_[oYRT+J]
                        T_[oT+K] = F_[oF+I+J*s1F+K*s2F]
                    tridq(([NR], 0), _A, _BB, _C, _T, _D)
                    for K in range(1, NR + 1):
                        F_[oF+I+J*s1F+K*s2F] = T_[oT+K]
            IFWRD = 2
            _p1 = 142
            continue
        if _p1 == 164:
            for I in range(1, LR + 1):
                for J in range(1, MR + 1):
                    for K in range(1, NR + 1):
                        F_[oF+I+J*s1F+K*s2F] = F_[oF+I+J*s1F+K*s2F]/(SCALX*SCALY)
            return
        break
