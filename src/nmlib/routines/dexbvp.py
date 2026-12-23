from .._rt import _common, _io, _pad, _pow
from .dbvpor import dbvpor
from .xermsg import xermsg

C_DML8SZ = _common('DML8SZ', 7)
C_DML18J = _common('DML18J', 18)
C_DML15T = _common('DML15T', 29)
C_DML17B = _common('DML17B', 18)
C_DML5MC = _common('DML5MC', 7)

def dexbvp(_Y, _NROWY, _XPTS, _A, _NROWA, _ALPHA, _B, _NROWB, _BETA, _IFLAG, _WORK, _IWORK):
    """Subsidiary to DBVSUP"""
    NROWY = _NROWY[0][_NROWY[1]]
    NROWA = _NROWA[0][_NROWA[1]]
    NROWB = _NROWB[0][_NROWB[1]]
    IFLAG_, oIFLAG = _IFLAG
    IEXP = INC = KOTC = NSAFIW = NSAFW = 0
    XL = ZQUIT = 0.0
    XERN1 = XERN2 = '        '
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
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    KOTC = 1
    IEXP = 0
    if IWORK_[oIWORK+7] == -1:
        IEXP = IWORK_[oIWORK+8]
    while True:
        C_DML18J[2] = _pow(10.0, (-C_DML5MC[6] - IEXP)*2)
        IWORK_[oIWORK+8] = IEXP
        C_DML18J[6] = IWORK_[oIWORK+2]
        dbvpor(_Y, _NROWY, (C_DML8SZ, 5), _XPTS, (C_DML18J, 3), _A, _NROWA, _ALPHA, (C_DML18J, 4), _B, _NROWB, _BETA, (C_DML8SZ, 6), _IFLAG, (WORK_, oWORK+1), (C_DML18J, 6), (WORK_, oWORK+C_DML17B[3]), (C_DML18J, 13), (IWORK_, oIWORK+18), (WORK_, oWORK+C_DML17B[4]), (IWORK_, oIWORK+16), (WORK_, oWORK+C_DML17B[5]), (WORK_, oWORK+C_DML17B[6]), (WORK_, oWORK+C_DML17B[7]), (WORK_, oWORK+C_DML17B[8]), (WORK_, oWORK+C_DML17B[9]), (WORK_, oWORK+C_DML17B[10]), (WORK_, oWORK+C_DML17B[11]), (WORK_, oWORK+C_DML17B[12]), (IWORK_, oIWORK+C_DML17B[14]), (C_DML18J, 16))
        if IFLAG_[oIFLAG] != 30:
            if IFLAG_[oIFLAG] != 13:
                IWORK_[oIWORK+1] = C_DML18J[6]
                return
            XL = abs(C_DML15T[5] - C_DML15T[4])
            ZQUIT = abs(C_DML15T[3] - C_DML15T[4])
            INC = int(1.5*XL/ZQUIT*(C_DML18J[6] + 1))
            if C_DML18J[7] != 1:
                NSAFW = INC*C_DML17B[0] + C_DML17B[1]
                NSAFIW = INC*C_DML18J[16] + C_DML17B[2]
            else:
                NSAFW = C_DML17B[1] + INC
                NSAFIW = C_DML17B[2]
            XERN1 = _pad(_io.sformat('(I8)', [NSAFW]), 8)
            XERN2 = _pad(_io.sformat('(I8)', [NSAFIW]), 8)
            xermsg((['SLATEC'], 0), (['DEXBVP'], 0), (['IN DBVSUP, PREDICTED STORAGE ALLOCATION FOR WORK ARRAY IS ' + XERN1 + ', PREDICTED STORAGE ALLOCATION FOR IWORK ARRAY IS ' + XERN2], 0), ([1], 0), ([0], 0))
            IWORK_[oIWORK+1] = C_DML18J[6]
            return
        if KOTC == 3 or C_DML18J[5] == 1:
            IWORK_[oIWORK+1] = C_DML18J[6]
            return
        KOTC = KOTC + 1
        IEXP = IEXP - 2
        continue
