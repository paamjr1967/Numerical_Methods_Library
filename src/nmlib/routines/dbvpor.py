from .._rt import _common, _idiv, _io, log10, sqrt
from .dbksol import dbksol
from .dcoef import dcoef
from .ddot import ddot
from .dlssud import dlssud
from .drkfab import drkfab
from .dstor1 import dstor1
from .dstway import dstway
from .dvecs import dvecs

C_DML8SZ = _common('DML8SZ', 7)
C_DML15T = _common('DML15T', 29)
C_DML18J = _common('DML18J', 18)

def dbvpor(_Y, _NROWY, _NCOMP, _XPTS, _NXPTS, _A, _NROWA, _ALPHA, _NIC, _B, _NROWB, _BETA, _NFC, _IFLAG, _Z, _MXNON, _P, _NTP, _IP, _W, _NIV, _YHP, _U, _V, _COEF, _S, _STOWA, _G, _WORK, _IWORK, _NFCC):
    """Subsidiary to DBVSUP"""
    NROWY = _NROWY[0][_NROWY[1]]
    NCOMP = _NCOMP[0][_NCOMP[1]]
    NXPTS = _NXPTS[0][_NXPTS[1]]
    NROWA = _NROWA[0][_NROWA[1]]
    NIC = _NIC[0][_NIC[1]]
    NROWB = _NROWB[0][_NROWB[1]]
    NFC_, oNFC = _NFC
    IFLAG_, oIFLAG = _IFLAG
    MXNON_, oMXNON = _MXNON
    NTP = _NTP[0][_NTP[1]]
    NIV_, oNIV = _NIV
    NFCC = _NFCC[0][_NFCC[1]]
    IRA_ = [0]
    ISFLG_ = [0]
    I = I1 = I2 = IC = J = K = KOD = KPTS = KWC = KWD = KWS = KWT = 0
    L = M = N = NCOMP2 = NDW = NFCP1 = NFCP2 = NN = NON = 0
    Y_, oY_ = _Y
    s1Y = NROWY
    oY = oY_ - s1Y - 1
    XPTS_, oXPTS_ = _XPTS
    oXPTS = oXPTS_ - 1
    A_, oA_ = _A
    s1A = NROWA
    oA = oA_ - s1A - 1
    ALPHA_, oALPHA_ = _ALPHA
    oALPHA = oALPHA_ - 1
    B_, oB_ = _B
    s1B = NROWB
    oB = oB_ - s1B - 1
    BETA_, oBETA_ = _BETA
    oBETA = oBETA_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    P_, oP_ = _P
    s1P = NTP
    oP = oP_ - s1P - 1
    IP_, oIP_ = _IP
    s1IP = NFCC
    oIP = oIP_ - s1IP - 1
    W_, oW_ = _W
    s1W = NFCC
    oW = oW_ - s1W - 1
    YHP_, oYHP_ = _YHP
    s1YHP = NCOMP
    oYHP = oYHP_ - s1YHP - 1
    U_, oU_ = _U
    s1U = NCOMP
    s2U = s1U*NFC_[oNFC]
    oU = oU_ - s1U - s2U - 1
    V_, oV_ = _V
    s1V = NCOMP
    oV = oV_ - s1V - 1
    COEF_, oCOEF_ = _COEF
    oCOEF = oCOEF_ - 1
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
    NFCP1 = NFC_[oNFC] + 1
    C_DML18J[15] = 0
    C_DML8SZ[0] = 1.0
    NDW = NROWA*NCOMP
    KWS = NDW + NIC + 1
    KWD = KWS + NIC
    KWT = KWD + NIC
    KWC = KWT + NIC
    IFLAG_[oIFLAG] = 0
    dlssud(_A, (YHP_, oYHP+(NFCC + 1)*s1YHP+1), _ALPHA, _NIC, _NCOMP, _NROWA, _YHP, _NCOMP, _IFLAG, ([1], 0), (IRA_, 0), ([0], 0), (WORK_, oWORK+1), (WORK_, oWORK+NDW+1), _IWORK, (WORK_, oWORK+KWS), (WORK_, oWORK+KWD), (WORK_, oWORK+KWT), (ISFLG_, 0), (WORK_, oWORK+KWC))
    if IFLAG_[oIFLAG] != 1:
        IFLAG_[oIFLAG] = -4
        MXNON_[oMXNON] = C_DML18J[15]
        return
    if NFC_[oNFC] != NFCC:
        dvecs(_NCOMP, _NFC, _YHP, _WORK, _IWORK, (C_DML8SZ, 3), _IFLAG)
    if IFLAG_[oIFLAG] != 1:
        IFLAG_[oIFLAG] = -5
    else:
        C_DML18J[9] = NCOMP*NFC_[oNFC]
        if C_DML8SZ[3] == 1:
            C_DML18J[9] = C_DML18J[9] + NCOMP
        C_DML8SZ[4] = 0
        if C_DML18J[14] != 0:
            C_DML8SZ[4] = C_DML18J[9]
            C_DML18J[9] = C_DML18J[9] + C_DML18J[14]
            NFCP2 = NFCP1
            if C_DML8SZ[3] == 1:
                NFCP2 = NFCP1 + 1
            _r1 = range(1, C_DML18J[14] + 1)
            for K in _r1:
                YHP_[oYHP+K+NFCP2*s1YHP] = ALPHA_[oALPHA+NIC + K]
            else: K = _r1.start + len(_r1)*_r1.step
        dstor1(_U, _YHP, _V, (YHP_, oYHP+NFCP1*s1YHP+1), ([0], 0), (C_DML18J, 7), (C_DML18J, 8))
        C_DML15T[28] = 1
        C_DML15T[24] = 0
        C_DML15T[26] = 1
        C_DML15T[2] = log10(10.0*C_DML18J[2])
        C_DML15T[1] = log10(sqrt(C_DML18J[2]))
        C_DML15T[3] = C_DML15T[4]
        C_DML15T[0] = C_DML15T[3]
        C_DML15T[6] = C_DML15T[5]
        C_DML15T[7] = C_DML15T[3]
        C_DML15T[25] = 1
        dstway(_U, _V, _YHP, ([0], 0), _STOWA)
        drkfab(_NCOMP, _XPTS, _NXPTS, _NFC, _IFLAG, _Z, _MXNON, _P, _NTP, _IP, _YHP, _NIV, _U, _V, _W, _S, _STOWA, _G, _WORK, _IWORK, _NFCC)
        if not (IFLAG_[oIFLAG] != 0 or C_DML18J[17] == 0):
            KOD = 1
            if C_DML18J[7] == 0:
                KOD = NXPTS
            I1 = 1 + NFCC*NFCC
            I2 = I1 + NFCC
            dcoef((U_, oU+s1U+KOD*s2U+1), (V_, oV+KOD*s1V+1), _NCOMP, _NROWB, _NFC, _NIC, _B, _BETA, _COEF, (C_DML8SZ, 3), (C_DML18J, 1), (C_DML18J, 0), _WORK, (WORK_, oWORK+I1), (WORK_, oWORK+I2), _IWORK, _IFLAG, _NFCC)
            K = C_DML18J[15]
            NCOMP2 = _idiv(NCOMP, 2)
            IC = 1
            if NFC_[oNFC] != NFCC:
                IC = 2
            for J in range(1, NXPTS + 1):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        KPTS = NXPTS - J + 1
                        KOD = KPTS
                        if C_DML18J[7] == 1:
                            KOD = 1
                        while True:
                            if K != 0:
                                if C_DML15T[5] > C_DML15T[4] and XPTS_[oXPTS+KPTS] >= Z_[oZ+K]:
                                    _p2 = 120
                                    _j = 120
                                    break
                                if C_DML15T[5] < C_DML15T[4] and XPTS_[oXPTS+KPTS] <= Z_[oZ+K]:
                                    _p2 = 120
                                    _j = 120
                                    break
                                NON = K
                                if C_DML18J[7] != 0:
                                    NON = 1
                                    _io.backspace(C_DML18J[8])
                                    _rd3 = _io.read(C_DML18J[8], None)
                                    for I in range(1, NFCC + 1):
                                        IP_[oIP+I+s1IP] = _rd3.next('I')
                                    for I in range(1, NTP + 1):
                                        P_[oP+I+s1P] = _rd3.next('D')
                                    _io.backspace(C_DML18J[8])
                                if C_DML8SZ[3] == 1:
                                    if C_DML18J[7] != 0:
                                        _io.backspace(C_DML18J[8])
                                        _rd4 = _io.read(C_DML18J[8], None)
                                        for I in range(1, NFCC + 1):
                                            W_[oW+I+s1W] = _rd4.next('D')
                                        _io.backspace(C_DML18J[8])
                                    for N in range(1, NFCC + 1):
                                        COEF_[oCOEF+N] = COEF_[oCOEF+N] - W_[oW+N+NON*s1W]
                                dbksol(_NFCC, (P_, oP+NON*s1P+1), _COEF)
                                for M in range(1, NFCC + 1):
                                    WORK_[oWORK+M] = COEF_[oCOEF+M]
                                for M in range(1, NFCC + 1):
                                    L = IP_[oIP+M+NON*s1IP]
                                    COEF_[oCOEF+L] = WORK_[oWORK+M]
                                K = K - 1
                                continue
                            break
                        if _j:
                            _j = 0; continue
                        _p2 = 120
                    if _p2 == 120:
                        if C_DML18J[7] != 0:
                            _io.backspace(C_DML18J[8])
                            _rd5 = _io.read(C_DML18J[8], None)
                            for I in range(1, NCOMP + 1):
                                V_[oV+I+s1V] = _rd5.next('D')
                            for M in range(1, NFC_[oNFC] + 1):
                                for I in range(1, NCOMP + 1):
                                    U_[oU+I+M*s1U+s2U] = _rd5.next('D')
                            _io.backspace(C_DML18J[8])
                        for N in range(1, NCOMP + 1):
                            Y_[oY+N+KPTS*s1Y] = V_[oV+N+KOD*s1V] + ddot(_NFC, (U_, oU+N+s1U+KOD*s2U), _NCOMP, _COEF, ([IC], 0))
                        if NFC_[oNFC] != NFCC:
                            for N in range(1, NCOMP2 + 1):
                                NN = NCOMP2 + N
                                Y_[oY+N+KPTS*s1Y] = Y_[oY+N+KPTS*s1Y] - ddot(_NFC, (U_, oU+NN+s1U+KOD*s2U), _NCOMP, (COEF_, oCOEF+2), ([2], 0))
                                Y_[oY+NN+KPTS*s1Y] = Y_[oY+NN+KPTS*s1Y] + ddot(_NFC, (U_, oU+N+s1U+KOD*s2U), _NCOMP, (COEF_, oCOEF+2), ([2], 0))
                    break
    MXNON_[oMXNON] = C_DML18J[15]
    return
