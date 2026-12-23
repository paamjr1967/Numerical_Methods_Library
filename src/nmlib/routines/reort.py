from .._rt import _common, _idiv, log10, sqrt
from .mgsbv import mgsbv
from .sdot import sdot
from .stor1 import stor1
from .stway import stway

C_ML8SZ = _common('ML8SZ', 7)
C_ML15TO = _common('ML15TO', 29)
C_ML18JR = _common('ML18JR', 18)

def reort(_NCOMP, _Y, _YP, _YHP, _NIV, _W, _S, _P, _IP, _STOWA, _IFLAG):
    """Subsidiary to BVSUP"""
    NCOMP = _NCOMP[0][_NCOMP[1]]
    NIV_, oNIV = _NIV
    IFLAG_, oIFLAG = _IFLAG
    MFLAG_ = [0]
    WCND_ = [0.0]
    NFCP = IJK = KK = L = K = J = 0
    DX = DND = DNDT = SRP = VNORM = YPNM = 0.0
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
            NFCP = C_ML8SZ[6] + 1
            if IFLAG_[oIFLAG] == 1:
                C_ML15TO[24] = C_ML15TO[24] + 1
                if C_ML15TO[24] >= C_ML15TO[28]:
                    _p1 = 5
                    continue
                if (C_ML15TO[5] - C_ML15TO[3])*(C_ML15TO[3] - C_ML15TO[6]) < 0.0:
                    return
            _p1 = 5
        if _p1 == 5:
            stor1(_Y, _YHP, _YP, (YHP_, oYHP+NFCP*s1YHP+1), ([1], 0), ([0], 0), ([0], 0))
            NIV_[oNIV] = C_ML8SZ[6]
            mgsbv(_NCOMP, (C_ML8SZ, 6), _Y, _NCOMP, _NIV, (MFLAG_, 0), _S, _P, _IP, (C_ML8SZ, 3), _YP, _W, (WCND_, 0))
            if MFLAG_[0] != 0:
                if IFLAG_[oIFLAG] == 2:
                    IFLAG_[oIFLAG] = 30
                    return
                if C_ML15TO[28] > 1 or C_ML15TO[26] == 0:
                    stway(_Y, _YP, _YHP, ([1], 0), _STOWA)
                    C_ML15TO[26] = 1
                    C_ML15TO[28] = 1
                    C_ML15TO[24] = 0
                    C_ML15TO[27] = _idiv(C_ML15TO[27], 2)
                    C_ML15TO[2] = C_ML15TO[2] + 1.0
                    IFLAG_[oIFLAG] = 10
                    return
                IFLAG_[oIFLAG] = 30
                return
            if IFLAG_[oIFLAG] == 1:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if WCND_[0] < 50.0*C_ML18JR[2]:
                            _p1 = 60
                            _j = 60
                            break
                        for IJK in range(1, NFCP + 1):
                            if S_[oS+IJK] > 1e+20:
                                _p1 = 60
                                _j = 60
                                break
                        if _j: break
                        C_ML15TO[28] = C_ML15TO[24]
                        C_ML15TO[24] = 0
                        C_ML15TO[26] = 0
                        WCND_[0] = log10(WCND_[0])
                        if WCND_[0] > C_ML15TO[2] + 3.0:
                            C_ML15TO[28] = 2*C_ML15TO[28]
                        if not WCND_[0] >= C_ML15TO[1]:
                            DX = C_ML15TO[3] - C_ML15TO[0]
                            DND = C_ML15TO[1] - WCND_[0]
                            if DND >= 4:
                                C_ML15TO[28] = _idiv(C_ML15TO[28], 2)
                            DNDT = WCND_[0] - C_ML15TO[2]
                            if abs(DX*DNDT) > DND*abs(C_ML15TO[5] - C_ML15TO[3]):
                                _p2 = 40
                                continue
                            C_ML15TO[6] = C_ML15TO[3] + DX*DNDT/DND
                            _p2 = 50
                            continue
                        _p2 = 40
                    if _p2 == 40:
                        C_ML15TO[6] = C_ML15TO[5]
                        _p2 = 50
                    if _p2 == 50:
                        C_ML15TO[28] = min(C_ML15TO[27], C_ML15TO[28])
                        C_ML15TO[1] = WCND_[0]
                        C_ML15TO[0] = C_ML15TO[3]
                        return
                    break
                if _j:
                    _j = 0; continue
            _p1 = 60
        if _p1 == 60:
            C_ML15TO[28] = 1
            C_ML15TO[24] = 0
            C_ML15TO[26] = 1
            KK = 1
            L = 1
            for K in range(1, C_ML18JR[16] + 1):
                SRP = sqrt(P_[oP+KK])
                if C_ML8SZ[3] == 1:
                    W_[oW+K] = SRP*W_[oW+K]
                VNORM = 1.0/SRP
                P_[oP+KK] = VNORM
                KK = KK + C_ML18JR[16] + 1 - K
                if C_ML8SZ[6] != C_ML18JR[16]:
                    if L != _idiv(K, 2):
                        continue
                for J in range(1, NCOMP + 1):
                    Y_[oY+J+L*s1Y] = Y_[oY+J+L*s1Y]*VNORM
                L = L + 1
            if not (C_ML8SZ[3] != 1 or C_ML18JR[12] == 1):
                YPNM = sdot(_NCOMP, _YP, ([1], 0), _YP, ([1], 0))
                if YPNM == 0.0:
                    YPNM = 1.0
                YPNM = sqrt(YPNM)
                S_[oS+NFCP] = YPNM
                for J in range(1, NCOMP + 1):
                    YP_[oYP+J] = YP_[oYP+J]/YPNM
                for J in range(1, C_ML18JR[16] + 1):
                    W_[oW+J] = C_ML8SZ[0]*W_[oW+J]
            if IFLAG_[oIFLAG] == 1:
                stway(_Y, _YP, _YHP, ([0], 0), _STOWA)
            IFLAG_[oIFLAG] = 0
            return
        break
