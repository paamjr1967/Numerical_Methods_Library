from .._rt import _common, _io
from .dbvder import dbvder
from .ddeabm import ddeabm
from .dderkf import dderkf
from .dreort import dreort
from .dstor1 import dstor1

C_DML8SZ = _common('DML8SZ', 7)
C_DML15T = _common('DML15T', 29)
C_DML18J = _common('DML18J', 18)
C_DML17B = _common('DML17B', 18)

def drkfab(_NCOMP, _XPTS, _NXPTS, _NFC, _IFLAG, _Z, _MXNON, _P, _NTP, _IP, _YHP, _NIV, _U, _V, _W, _S, _STOWA, _G, _WORK, _IWORK, _NFCC):
    """Subsidiary to DBVSUP"""
    NCOMP = _NCOMP[0][_NCOMP[1]]
    NXPTS = _NXPTS[0][_NXPTS[1]]
    NFC = _NFC[0][_NFC[1]]
    IFLAG_, oIFLAG = _IFLAG
    MXNON = _MXNON[0][_MXNON[1]]
    NTP = _NTP[0][_NTP[1]]
    NIV_, oNIV = _NIV
    NFCC = _NFCC[0][_NFCC[1]]
    IDID_ = [0]
    IPAR_ = [0]
    JFLAG_ = [0]
    XXOP_ = [0.0]
    J = JON = KOD = KOPP = NFCP1 = NON = 0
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
    C_DML15T[3] = C_DML15T[4]
    JON = 1
    C_DML15T[8] = 0
    C_DML15T[9] = 0
    C_DML15T[10] = 1
    C_DML15T[11] = 1
    WORK_[oWORK+1] = C_DML15T[5]
    if C_DML18J[5] != 0:
        C_DML15T[10] = 0
        if C_DML15T[3] == Z_[oZ+1]:
            JON = 2
    NFCP1 = NFC + 1
    for KOPP in range(2, NXPTS + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                C_DML15T[25] = KOPP
                C_DML15T[7] = XPTS_[oXPTS+C_DML15T[25]]
                if C_DML18J[7] == 0:
                    KOD = C_DML15T[25]
                while True:
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            XXOP_[0] = C_DML15T[7]
                            if C_DML18J[5] != 0:
                                if C_DML15T[5] > C_DML15T[4] and C_DML15T[7] > Z_[oZ+JON]:
                                    XXOP_[0] = Z_[oZ+JON]
                                if C_DML15T[5] < C_DML15T[4] and C_DML15T[7] < Z_[oZ+JON]:
                                    XXOP_[0] = Z_[oZ+JON]
                            while True:
                                _p3 = 0
                                while True:
                                    if _p3 == 0:
                                        _t4 = C_DML18J[11]
                                        if _t4 == 1:
                                            _p3 = 50
                                            continue
                                        if _t4 == 2:
                                            _p3 = 60
                                            continue
                                        _p3 = 50
                                    if _p3 == 50:
                                        dderkf(dbvder, (C_DML18J, 9), (C_DML15T, 3), _YHP, (XXOP_, 0), (C_DML15T, 8), (C_DML18J, 1), (C_DML18J, 0), (IDID_, 0), _WORK, (C_DML17B, 16), _IWORK, (C_DML17B, 17), _G, (IPAR_, 0))
                                        _p3 = 70
                                        continue
                                    if _p3 == 60:
                                        ddeabm(dbvder, (C_DML18J, 9), (C_DML15T, 3), _YHP, (XXOP_, 0), (C_DML15T, 8), (C_DML18J, 1), (C_DML18J, 0), (IDID_, 0), _WORK, (C_DML17B, 16), _IWORK, (C_DML17B, 17), _G, (IPAR_, 0))
                                        _p3 = 70
                                    if _p3 == 70:
                                        if not IDID_[0] >= 1:
                                            C_DML15T[8] = 1
                                            if IDID_[0] == -1:
                                                _p3 = 170
                                                continue
                                            IFLAG_[oIFLAG] = 20 - IDID_[0]
                                            return
                                        if C_DML18J[5] != 0:
                                            if XXOP_[0] != Z_[oZ+JON]:
                                                if IDID_[0] != 1:
                                                    _p1 = 200
                                                    _j = 200
                                                    break
                                                _p3 = 170
                                                continue
                                            JFLAG_[0] = 2
                                        else:
                                            JFLAG_[0] = 1
                                            if C_DML8SZ[3] == 3 and C_DML15T[3] == C_DML15T[5]:
                                                JFLAG_[0] = 3
                                        if C_DML18J[7] == 0:
                                            NON = C_DML18J[15] + 1
                                        dreort(_NCOMP, (U_, oU+s1U+KOD*s2U+1), (V_, oV+KOD*s1V+1), _YHP, _NIV, (W_, oW+NON*s1W+1), _S, (P_, oP+NON*s1P+1), (IP_, oIP+NON*s1IP+1), _STOWA, (JFLAG_, 0))
                                        if JFLAG_[0] == 30:
                                            IFLAG_[oIFLAG] = 30
                                            return
                                        if JFLAG_[0] == 10:
                                            C_DML15T[7] = XPTS_[oXPTS+C_DML15T[25]]
                                            if C_DML18J[7] == 0:
                                                KOD = C_DML15T[25]
                                            _p2 = 190
                                            _j = 190
                                            break
                                        if JFLAG_[0] != 0:
                                            if IDID_[0] != 1:
                                                _p1 = 200
                                                _j = 200
                                                break
                                        else:
                                            _p5 = 0
                                            while True:
                                                if _p5 == 0:
                                                    if not C_DML18J[15] < MXNON:
                                                        if C_DML15T[3] == C_DML15T[5]:
                                                            _p5 = 150
                                                            continue
                                                        IFLAG_[oIFLAG] = 13
                                                        return
                                                    _p5 = 150
                                                if _p5 == 150:
                                                    C_DML18J[15] = C_DML18J[15] + 1
                                                    dstor1(_YHP, (U_, oU+s1U+KOD*s2U+1), (YHP_, oYHP+NFCP1*s1YHP+1), (V_, oV+KOD*s1V+1), ([1], 0), (C_DML18J, 7), (C_DML18J, 8))
                                                    Z_[oZ+C_DML18J[15]] = C_DML15T[3]
                                                    if C_DML8SZ[3] == 1 and C_DML18J[12] == 0:
                                                        C_DML8SZ[0] = S_[oS+NFCP1]*C_DML8SZ[0]
                                                    if C_DML18J[7] != 0:
                                                        if C_DML8SZ[3] == 1:
                                                            _io.write(C_DML18J[8], None, [*[_x for J_i in range(1, NFCC + 1) for _x in [W_[oW+J_i+s1W]]]])
                                                        _io.write(C_DML18J[8], None, [*[_x for J_i in range(1, NFCC + 1) for _x in [IP_[oIP+J_i+s1IP]]], *[_x for J_i in range(1, NTP + 1) for _x in [P_[oP+J_i+s1P]]]])
                                                    C_DML15T[8] = 0
                                                    JON = JON + 1
                                                    if C_DML18J[5] == 1 and C_DML15T[3] != C_DML15T[7]:
                                                        _p2 = 180
                                                        _j = 180
                                                        break
                                                    if IDID_[0] != 1:
                                                        _p1 = 200
                                                        _j = 200
                                                        break
                                                break
                                            if _j: break
                                        _p3 = 170
                                    if _p3 == 170:
                                        _j = 40
                                        break
                                    break
                                if _j in (40,):
                                    _j = 0; continue
                                if _j: break
                                break
                            if _j in (180, 190,):
                                _j = 0; continue
                            if _j: break
                            _p2 = 180
                        if _p2 == 180:
                            _p2 = 190
                        if _p2 == 190:
                            _j = 20
                            break
                        break
                    if _j in (20,):
                        _j = 0; continue
                    if _j: break
                    break
                if _j:
                    _j = 0; continue
                _p1 = 200
            if _p1 == 200:
                dstor1((U_, oU+s1U+KOD*s2U+1), _YHP, (V_, oV+KOD*s1V+1), (YHP_, oYHP+NFCP1*s1YHP+1), ([0], 0), (C_DML18J, 7), (C_DML18J, 8))
            break
    IFLAG_[oIFLAG] = 0
    return
