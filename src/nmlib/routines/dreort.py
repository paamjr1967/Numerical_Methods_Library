from .._rt import _common, _idiv, log10, sqrt
from .ddot import ddot
from .dmgsbv import dmgsbv
from .dstor1 import dstor1
from .dstway import dstway

C_DML8SZ = _common('DML8SZ', 7)
C_DML15T = _common('DML15T', 29)
C_DML18J = _common('DML18J', 18)

def dreort(_NCOMP, _Y, _YP, _YHP, _NIV, _W, _S, _P, _IP, _STOWA, _IFLAG):
    """Subsidiary to DBVSUP"""
    NCOMP = _NCOMP[0][_NCOMP[1]]
    NIV_, oNIV = _NIV
    IFLAG_, oIFLAG = _IFLAG
    MFLAG_ = [0]
    WCND_ = [0.0]
    IJK = J = K = KK = L = NFCP = 0
    DND = DNDT = DX = SRP = VNORM = YPNM = 0.0
    Y_, oY_ = _Y
    s1Y = NCOMP
    oY = oY_ - s1Y - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    YHP_, oYHP_ = _YHP
    s1YHP = NCOMP
    oYHP = oYHP_ - s1YHP - 1
    W_, oW_ = _W
    oW = oW_ - 1
    S_, oS_ = _S
    oS = oS_ - 1
    P_, oP_ = _P
    oP = oP_ - 1
    IP_, oIP_ = _IP
    oIP = oIP_ - 1
    STOWA_, oSTOWA_ = _STOWA
    oSTOWA = oSTOWA_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NFCP = C_DML8SZ[6] + 1
            if IFLAG_[oIFLAG] == 1:
                C_DML15T[24] = C_DML15T[24] + 1
                if C_DML15T[24] >= C_DML15T[28]:
                    _p1 = 10
                    continue
                if (C_DML15T[5] - C_DML15T[3])*(C_DML15T[3] - C_DML15T[6]) < 0.0:
                    return
            _p1 = 10
        if _p1 == 10:
            dstor1(_Y, _YHP, _YP, (YHP_, oYHP+NFCP*s1YHP+1), ([1], 0), ([0], 0), ([0], 0))
            NIV_[oNIV] = C_DML8SZ[6]
            dmgsbv(_NCOMP, (C_DML8SZ, 6), _Y, _NCOMP, _NIV, (MFLAG_, 0), _S, _P, _IP, (C_DML8SZ, 3), _YP, _W, (WCND_, 0))
            if MFLAG_[0] != 0:
                if IFLAG_[oIFLAG] != 2:
                    if not (C_DML15T[28] <= 1 and C_DML15T[26] != 0):
                        dstway(_Y, _YP, _YHP, ([1], 0), _STOWA)
                        C_DML15T[26] = 1
                        C_DML15T[28] = 1
                        C_DML15T[24] = 0
                        C_DML15T[27] = _idiv(C_DML15T[27], 2)
                        C_DML15T[2] = C_DML15T[2] + 1.0
                        IFLAG_[oIFLAG] = 10
                        return
                IFLAG_[oIFLAG] = 30
                return
            if IFLAG_[oIFLAG] == 1:
                if WCND_[0] < 50.0*C_DML18J[2]:
                    _p1 = 110
                    continue
                for IJK in range(1, NFCP + 1):
                    if S_[oS+IJK] > 1e+20:
                        _p1 = 110
                        _j = 110
                        break
                if _j:
                    _j = 0; continue
                C_DML15T[28] = C_DML15T[24]
                C_DML15T[24] = 0
                C_DML15T[26] = 0
                WCND_[0] = log10(WCND_[0])
                if WCND_[0] > C_DML15T[2] + 3.0:
                    C_DML15T[28] = 2*C_DML15T[28]
                if not WCND_[0] < C_DML15T[1]:
                    C_DML15T[6] = C_DML15T[5]
                    C_DML15T[28] = min(C_DML15T[27], C_DML15T[28])
                    C_DML15T[1] = WCND_[0]
                    C_DML15T[0] = C_DML15T[3]
                else:
                    DX = C_DML15T[3] - C_DML15T[0]
                    DND = C_DML15T[1] - WCND_[0]
                    if DND >= 4:
                        C_DML15T[28] = _idiv(C_DML15T[28], 2)
                    DNDT = WCND_[0] - C_DML15T[2]
                    if not abs(DX*DNDT) <= DND*abs(C_DML15T[5] - C_DML15T[3]):
                        C_DML15T[6] = C_DML15T[5]
                        C_DML15T[28] = min(C_DML15T[27], C_DML15T[28])
                        C_DML15T[1] = WCND_[0]
                        C_DML15T[0] = C_DML15T[3]
                    else:
                        C_DML15T[6] = C_DML15T[3] + DX*DNDT/DND
                        C_DML15T[28] = min(C_DML15T[27], C_DML15T[28])
                        C_DML15T[1] = WCND_[0]
                        C_DML15T[0] = C_DML15T[3]
                _p1 = 190
                continue
            _p1 = 110
        if _p1 == 110:
            C_DML15T[28] = 1
            C_DML15T[24] = 0
            C_DML15T[26] = 1
            KK = 1
            L = 1
            for K in range(1, C_DML18J[16] + 1):
                SRP = sqrt(P_[oP+KK])
                if C_DML8SZ[3] == 1:
                    W_[oW+K] = SRP*W_[oW+K]
                VNORM = 1.0/SRP
                P_[oP+KK] = VNORM
                KK = KK + C_DML18J[16] + 1 - K
                if C_DML8SZ[6] != C_DML18J[16]:
                    if L != _idiv(K, 2):
                        continue
                for J in range(1, NCOMP + 1):
                    Y_[oY+J+L*s1Y] = Y_[oY+J+L*s1Y]*VNORM
                L = L + 1
            if not (C_DML8SZ[3] != 1 or C_DML18J[12] == 1):
                YPNM = ddot(_NCOMP, _YP, ([1], 0), _YP, ([1], 0))
                if YPNM == 0.0:
                    YPNM = 1.0
                YPNM = sqrt(YPNM)
                S_[oS+NFCP] = YPNM
                for J in range(1, NCOMP + 1):
                    YP_[oYP+J] = YP_[oYP+J]/YPNM
                for J in range(1, C_DML18J[16] + 1):
                    W_[oW+J] = C_DML8SZ[0]*W_[oW+J]
            if IFLAG_[oIFLAG] == 1:
                dstway(_Y, _YP, _YHP, ([0], 0), _STOWA)
            IFLAG_[oIFLAG] = 0
            _p1 = 190
        if _p1 == 190:
            return
        break
