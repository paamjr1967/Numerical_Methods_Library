from .._rt import _common, _io, _pad, _pow
from .bvpor import bvpor
from .xermsg import xermsg

C_ML8SZ = _common('ML8SZ', 7)
C_ML18JR = _common('ML18JR', 18)
C_ML15TO = _common('ML15TO', 29)
C_ML17BW = _common('ML17BW', 18)
C_ML5MCO = _common('ML5MCO', 7)

def exbvp(_Y, _NROWY, _XPTS, _A, _NROWA, _ALPHA, _B, _NROWB, _BETA, _IFLAG, _WORK, _IWORK):
    """Subsidiary to BVSUP"""
    NROWY = _NROWY[0][_NROWY[1]]
    NROWA = _NROWA[0][_NROWA[1]]
    NROWB = _NROWB[0][_NROWB[1]]
    IFLAG_, oIFLAG = _IFLAG
    XERN1 = XERN2 = '        '
    KOTC = IEXP = INC = NSAFW = NSAFIW = 0
    XL = ZQUIT = 0.0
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
        C_ML18JR[2] = _pow(10.0, (-C_ML5MCO[6] - IEXP)*2)
        IWORK_[oIWORK+8] = IEXP
        C_ML18JR[6] = IWORK_[oIWORK+2]
        bvpor(_Y, _NROWY, (C_ML8SZ, 5), _XPTS, (C_ML18JR, 3), _A, _NROWA, _ALPHA, (C_ML18JR, 4), _B, _NROWB, _BETA, (C_ML8SZ, 6), _IFLAG, (WORK_, oWORK+1), (C_ML18JR, 6), (WORK_, oWORK+C_ML17BW[3]), (C_ML18JR, 13), (IWORK_, oIWORK+18), (WORK_, oWORK+C_ML17BW[4]), (IWORK_, oIWORK+16), (WORK_, oWORK+C_ML17BW[5]), (WORK_, oWORK+C_ML17BW[6]), (WORK_, oWORK+C_ML17BW[7]), (WORK_, oWORK+C_ML17BW[8]), (WORK_, oWORK+C_ML17BW[9]), (WORK_, oWORK+C_ML17BW[10]), (WORK_, oWORK+C_ML17BW[11]), (WORK_, oWORK+C_ML17BW[12]), (IWORK_, oIWORK+C_ML17BW[14]), (C_ML18JR, 16))
        if IFLAG_[oIFLAG] != 30:
            if IFLAG_[oIFLAG] != 13:
                IWORK_[oIWORK+1] = C_ML18JR[6]
                return
            XL = abs(C_ML15TO[5] - C_ML15TO[4])
            ZQUIT = abs(C_ML15TO[3] - C_ML15TO[4])
            INC = int(1.5*XL/ZQUIT*(C_ML18JR[6] + 1))
            if C_ML18JR[7] != 1:
                NSAFW = INC*C_ML17BW[0] + C_ML17BW[1]
                NSAFIW = INC*C_ML18JR[16] + C_ML17BW[2]
            else:
                NSAFW = C_ML17BW[1] + INC
                NSAFIW = C_ML17BW[2]
            XERN1 = _pad(_io.sformat('(I8)', [NSAFW]), 8)
            XERN2 = _pad(_io.sformat('(I8)', [NSAFIW]), 8)
            xermsg((['SLATEC'], 0), (['EXBVP'], 0), (['IN BVSUP, PREDICTED STORAGE ALLOCATION FOR WORK ARRAY IS ' + XERN1 + ', PREDICTED STORAGE ALLOCATION FOR IWORK ARRAY IS ' + XERN2], 0), ([1], 0), ([0], 0))
            IWORK_[oIWORK+1] = C_ML18JR[6]
            return
        if KOTC == 3 or C_ML18JR[5] == 1:
            IWORK_[oIWORK+1] = C_ML18JR[6]
            return
        KOTC = KOTC + 1
        IEXP = IEXP - 2
        continue
