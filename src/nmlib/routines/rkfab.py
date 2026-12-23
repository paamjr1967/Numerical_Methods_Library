from .._rt import _common, _io
from .bvder import bvder
from .deabm import deabm
from .derkf import derkf
from .reort import reort
from .stor1 import stor1

C_ML8SZ = _common('ML8SZ', 7)
C_ML15TO = _common('ML15TO', 29)
C_ML18JR = _common('ML18JR', 18)
C_ML17BW = _common('ML17BW', 18)

def rkfab(_NCOMP, _XPTS, _NXPTS, _NFC, _IFLAG, _Z, _MXNON, _P, _NTP, _IP, _YHP, _NIV, _U, _V, _W, _S, _STOWA, _G, _WORK, _IWORK, _NFCC):
    """Subsidiary to BVSUP"""
    NCOMP = _NCOMP[0][_NCOMP[1]]
    NXPTS = _NXPTS[0][_NXPTS[1]]
    NFC = _NFC[0][_NFC[1]]
    IFLAG_, oIFLAG = _IFLAG
    MXNON = _MXNON[0][_MXNON[1]]
    NTP = _NTP[0][_NTP[1]]
    NIV_, oNIV = _NIV
    NFCC = _NFCC[0][_NFCC[1]]
    XXOP_ = [0.0]
    IDID_ = [0]
    IPAR_ = [0]
    JFLAG_ = [0]
    KOD = NON = JON = NFCP1 = KOPP = J = 0
    XPTS_, oXPTS_ = _XPTS
    oXPTS = oXPTS_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    P_, oP_ = _P
    s1P = NTP
    oP = oP_ - s1P - 1
    IP_, oIP_ = _IP
    s1IP = NFCC
    oIP = oIP_ - s1IP - 1
    YHP_, oYHP_ = _YHP
    s1YHP = NCOMP
    oYHP = oYHP_ - s1YHP - 1
    U_, oU_ = _U
    s1U = NCOMP
    s2U = s1U*NFC
    oU = oU_ - s1U - s2U - 1
    V_, oV_ = _V
    s1V = NCOMP
    oV = oV_ - s1V - 1
    W_, oW_ = _W
    s1W = NFCC
    oW = oW_ - s1W - 1
    S_, oS_ = _S
    oS = oS_ - 1
    STOWA_, oSTOWA_ = _STOWA
    oSTOWA = oSTOWA_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    _j = 0
    KOD = 1
    NON = 1
    C_ML15TO[3] = C_ML15TO[4]
    JON = 1
    C_ML15TO[8] = 0
    C_ML15TO[9] = 0
    C_ML15TO[10] = 1
    C_ML15TO[11] = 1
    WORK_[oWORK+1] = C_ML15TO[5]
    if C_ML18JR[5] != 0:
        C_ML15TO[10] = 0
        if C_ML15TO[3] == Z_[oZ+1]:
            JON = 2
    NFCP1 = NFC + 1
    for KOPP in range(2, NXPTS + 1):
        C_ML15TO[25] = KOPP
        while True:
            C_ML15TO[7] = XPTS_[oXPTS+C_ML15TO[25]]
            if C_ML18JR[7] == 0:
                KOD = C_ML15TO[25]
            while True:
                XXOP_[0] = C_ML15TO[7]
                if C_ML18JR[5] != 0:
                    if C_ML15TO[5] > C_ML15TO[4] and C_ML15TO[7] > Z_[oZ+JON]:
                        XXOP_[0] = Z_[oZ+JON]
                    if C_ML15TO[5] < C_ML15TO[4] and C_ML15TO[7] < Z_[oZ+JON]:
                        XXOP_[0] = Z_[oZ+JON]
                while True:
                    _p1 = 0
                    while True:
                        if _p1 == 0:
                            _t2 = C_ML18JR[11]
                            if _t2 == 1:
                                _p1 = 20
                                continue
                            if _t2 == 2:
                                _p1 = 25
                                continue
                            _p1 = 20
                        if _p1 == 20:
                            derkf(bvder, (C_ML18JR, 9), (C_ML15TO, 3), _YHP, (XXOP_, 0), (C_ML15TO, 8), (C_ML18JR, 1), (C_ML18JR, 0), (IDID_, 0), _WORK, (C_ML17BW, 16), _IWORK, (C_ML17BW, 17), _G, (IPAR_, 0))
                            _p1 = 28
                            continue
                        if _p1 == 25:
                            deabm(bvder, (C_ML18JR, 9), (C_ML15TO, 3), _YHP, (XXOP_, 0), (C_ML15TO, 8), (C_ML18JR, 1), (C_ML18JR, 0), (IDID_, 0), _WORK, (C_ML17BW, 16), _IWORK, (C_ML17BW, 17), _G, (IPAR_, 0))
                            _p1 = 28
                        if _p1 == 28:
                            if not IDID_[0] >= 1:
                                C_ML15TO[8] = 1
                                if IDID_[0] == -1:
                                    _j = 15
                                    break
                                IFLAG_[oIFLAG] = 20 - IDID_[0]
                                return
                            if C_ML18JR[5] != 0:
                                if XXOP_[0] != Z_[oZ+JON]:
                                    _p1 = 100
                                    continue
                                JFLAG_[0] = 2
                            else:
                                JFLAG_[0] = 1
                                if C_ML8SZ[3] == 3 and C_ML15TO[3] == C_ML15TO[5]:
                                    JFLAG_[0] = 3
                            if C_ML18JR[7] == 0:
                                NON = C_ML18JR[15] + 1
                            reort(_NCOMP, (U_, oU+s1U+KOD*s2U+1), (V_, oV+KOD*s1V+1), _YHP, _NIV, (W_, oW+NON*s1W+1), _S, (P_, oP+NON*s1P+1), (IP_, oIP+NON*s1IP+1), _STOWA, (JFLAG_, 0))
                            if JFLAG_[0] == 30:
                                IFLAG_[oIFLAG] = 30
                                return
                            if JFLAG_[0] == 10:
                                _j = 5
                                break
                            if JFLAG_[0] == 0:
                                _p3 = 0
                                while True:
                                    if _p3 == 0:
                                        if not C_ML18JR[15] < MXNON:
                                            if C_ML15TO[3] == C_ML15TO[5]:
                                                _p3 = 65
                                                continue
                                            IFLAG_[oIFLAG] = 13
                                            return
                                        _p3 = 65
                                    if _p3 == 65:
                                        C_ML18JR[15] = C_ML18JR[15] + 1
                                        stor1(_YHP, (U_, oU+s1U+KOD*s2U+1), (YHP_, oYHP+NFCP1*s1YHP+1), (V_, oV+KOD*s1V+1), ([1], 0), (C_ML18JR, 7), (C_ML18JR, 8))
                                        Z_[oZ+C_ML18JR[15]] = C_ML15TO[3]
                                        if C_ML8SZ[3] == 1 and C_ML18JR[12] == 0:
                                            C_ML8SZ[0] = S_[oS+NFCP1]*C_ML8SZ[0]
                                        if C_ML18JR[7] != 0:
                                            if C_ML8SZ[3] == 1:
                                                _io.write(C_ML18JR[8], None, [*[_x for J_i in range(1, NFCC + 1) for _x in [W_[oW+J_i+s1W]]]])
                                            _io.write(C_ML18JR[8], None, [*[_x for J_i in range(1, NFCC + 1) for _x in [IP_[oIP+J_i+s1IP]]], *[_x for J_i in range(1, NTP + 1) for _x in [P_[oP+J_i+s1P]]]])
                                        C_ML15TO[8] = 0
                                        JON = JON + 1
                                        if C_ML18JR[5] == 1 and C_ML15TO[3] != C_ML15TO[7]:
                                            _j = 10
                                            break
                                    break
                                if _j: break
                            _p1 = 100
                        if _p1 == 100:
                            if IDID_[0] == 1:
                                _j = 15
                                break
                        break
                    if _j in (15,):
                        _j = 0; continue
                    if _j: break
                    break
                if _j in (10,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            break
        stor1((U_, oU+s1U+KOD*s2U+1), _YHP, (V_, oV+KOD*s1V+1), (YHP_, oYHP+NFCP1*s1YHP+1), ([0], 0), (C_ML18JR, 7), (C_ML18JR, 8))
    IFLAG_[oIFLAG] = 0
    return
