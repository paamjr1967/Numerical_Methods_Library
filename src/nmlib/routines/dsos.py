from .._rt import _idiv, _io, _pad
from .dsoseq import dsoseq
from .xermsg import xermsg

def dsos(_FNC, _NEQ, _X, _RTOLX, _ATOLX, _TOLF, _IFLAG, _RW, _LRW, _IW, _LIW):
    """Solve a square system of nonlinear equations."""
    NEQ = _NEQ[0][_NEQ[1]]
    RTOLX = _RTOLX[0][_RTOLX[1]]
    ATOLX = _ATOLX[0][_ATOLX[1]]
    TOLF = _TOLF[0][_TOLF[1]]
    IFLAG_, oIFLAG = _IFLAG
    LRW = _LRW[0][_LRW[1]]
    LIW = _LIW[0][_LIW[1]]
    MXIT_ = [0]
    INPFLG = IPRINT = K1 = K2 = K3 = K4 = K5 = K6 = NC = NCJS = NSRI = NSRRC = 0
    XERN1 = '        '
    XERN3 = XERN4 = '                '
    X_, oX_ = _X
    oX = oX_ - 1
    RW_, oRW_ = _RW
    oRW = oRW_ - 1
    IW_, oIW_ = _IW
    oIW = oIW_ - 1
    INPFLG = IFLAG_[oIFLAG]
    if NEQ <= 0:
        XERN1 = _pad(_io.sformat('(I8)', [NEQ]), 8)
        xermsg((['SLATEC'], 0), (['DSOS'], 0), (['THE NUMBER OF EQUATIONS ' + 'MUST BE A POSITIVE INTEGER.  YOU HAVE CALLED THE ' + 'CODE WITH NEQ = ' + XERN1], 0), ([1], 0), ([1], 0))
        IFLAG_[oIFLAG] = 9
    if RTOLX < 0.0 or ATOLX < 0.0:
        XERN3 = _pad(_io.sformat('(1PE15.6)', [ATOLX]), 16)
        XERN4 = _pad(_io.sformat('(1PE15.6)', [RTOLX]), 16)
        xermsg((['SLATEC'], 0), (['DSOS'], 0), (['THE ERROR TOLERANCES FOR ' + 'THE SOLUTION ITERATES CANNOT BE NEGATIVE. YOU HAVE ' + 'CALLED THE CODE WITH  RTOLX = ' + XERN3 + ' AND ATOLX = ' + XERN4], 0), ([2], 0), ([1], 0))
        IFLAG_[oIFLAG] = 9
    if TOLF < 0.0:
        XERN3 = _pad(_io.sformat('(1PE15.6)', [TOLF]), 16)
        xermsg((['SLATEC'], 0), (['DSOS'], 0), (['THE RESIDUAL ERROR ' + 'TOLERANCE MUST BE NON-NEGATIVE.  YOU HAVE CALLED THE ' + 'CODE WITH TOLF = ' + XERN3], 0), ([3], 0), ([1], 0))
        IFLAG_[oIFLAG] = 9
    IPRINT = 0
    MXIT_[0] = 50
    if INPFLG == -1:
        if IW_[oIW+1] == -1:
            IPRINT = -1
        MXIT_[0] = IW_[oIW+2]
        if MXIT_[0] <= 0:
            XERN1 = _pad(_io.sformat('(I8)', [MXIT_[0]]), 8)
            xermsg((['SLATEC'], 0), (['DSOS'], 0), (['YOU HAVE TOLD THE CODE ' + 'TO USE OPTIONAL INPUT ITEMS BY SETTING IFLAG=-1. ' + 'HOWEVER YOU HAVE CALLED THE CODE WITH THE MAXIMUM ' + 'ALLOWABLE NUMBER OF ITERATIONS SET TO IW(2) = ' + XERN1], 0), ([4], 0), ([1], 0))
            IFLAG_[oIFLAG] = 9
    NC = _idiv(NEQ*(NEQ + 1), 2)
    if LRW < 1 + 6*NEQ + NC:
        XERN1 = _pad(_io.sformat('(I8)', [LRW]), 8)
        xermsg((['SLATEC'], 0), (['DSOS'], 0), (['DIMENSION OF THE RW ARRAY ' + 'MUST BE AT LEAST 1 + 6*NEQ + NEQ*(NEQ+1)/2 .  YOU HAVE ' + 'CALLED THE CODE WITH LRW = ' + XERN1], 0), ([5], 0), ([1], 0))
        IFLAG_[oIFLAG] = 9
    if LIW < 3 + NEQ:
        XERN1 = _pad(_io.sformat('(I8)', [LIW]), 8)
        xermsg((['SLATEC'], 0), (['DSOS'], 0), (['DIMENSION OF THE IW ARRAY ' + 'MUST BE AT LEAST 3 + NEQ.  YOU HAVE CALLED THE CODE ' + 'WITH  LIW = ' + XERN1], 0), ([6], 0), ([1], 0))
        IFLAG_[oIFLAG] = 9
    if IFLAG_[oIFLAG] != 9:
        NCJS = 6
        NSRRC = 4
        NSRI = 5
        K1 = NC + 2
        K2 = K1 + NEQ
        K3 = K2 + NEQ
        K4 = K3 + NEQ
        K5 = K4 + NEQ
        K6 = K5 + NEQ
        dsoseq(_FNC, _NEQ, _X, _RTOLX, _ATOLX, _TOLF, _IFLAG, (MXIT_, 0), ([NCJS], 0), ([NSRRC], 0), ([NSRI], 0), ([IPRINT], 0), (RW_, oRW+1), (RW_, oRW+2), ([NC], 0), (RW_, oRW+K1), (RW_, oRW+K2), (RW_, oRW+K3), (RW_, oRW+K4), (RW_, oRW+K5), (RW_, oRW+K6), (IW_, oIW+4))
        IW_[oIW+3] = MXIT_[0]
    return
