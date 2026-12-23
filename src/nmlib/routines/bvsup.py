from .._rt import _common, _idiv, _io, _pad
from .exbvp import exbvp
from .macon import macon
from .xermsg import xermsg

C_ML8SZ = _common('ML8SZ', 7)
C_ML18JR = _common('ML18JR', 18)
C_ML17BW = _common('ML17BW', 18)
C_ML15TO = _common('ML15TO', 29)
C_ML5MCO = _common('ML5MCO', 7)

def bvsup(_Y, _NROWY, _NCOMP, _XPTS, _NXPTS, _A, _NROWA, _ALPHA, _NIC, _B, _NROWB, _BETA, _NFC, _IGOFX, _RE, _AE, _IFLAG, _WORK, _NDW, _IWORK, _NDIW, _NEQIVP):
    """Solve a linear two-point boundary value problem using superposition coupled with an orthonormalization procedure and a variable-step integration scheme."""
    NROWY = _NROWY[0][_NROWY[1]]
    NCOMP = _NCOMP[0][_NCOMP[1]]
    NXPTS = _NXPTS[0][_NXPTS[1]]
    NROWA = _NROWA[0][_NROWA[1]]
    NIC = _NIC[0][_NIC[1]]
    NROWB = _NROWB[0][_NROWB[1]]
    NFC_, oNFC = _NFC
    IGOFX = _IGOFX[0][_IGOFX[1]]
    RE = _RE[0][_RE[1]]
    AE = _AE[0][_AE[1]]
    IFLAG_, oIFLAG = _IFLAG
    NDW = _NDW[0][_NDW[1]]
    NDIW = _NDIW[0][_NDIW[1]]
    NEQIVP = _NEQIVP[0][_NEQIVP[1]]
    XERN1 = XERN2 = XERN3 = XERN4 = '        '
    IS = NXPTSM = K = KPTS = J = KKKYHP = KKKU = KKKV = KKKCOE = KKKS = KKKSTO = KKKG = 0
    LLLIP = KKKSUD = LLLSUD = KKKSVC = LLLSVC = NDEQ = KKKCOF = LLLCOF = KKKWS = LLLIWS = NRTEMP = NITEMP = 0
    NON = MXNONR = MXNONI = 0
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
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            macon()
            if NROWY < NCOMP:
                IFLAG_[oIFLAG] = -2
                return
            if NCOMP != NIC + NFC_[oNFC]:
                IFLAG_[oIFLAG] = -2
                return
            if NXPTS < 2:
                IFLAG_[oIFLAG] = -2
                return
            if NIC <= 0:
                IFLAG_[oIFLAG] = -2
                return
            if NROWA < NIC:
                IFLAG_[oIFLAG] = -2
                return
            if NFC_[oNFC] <= 0:
                IFLAG_[oIFLAG] = -2
                return
            if NROWB < NFC_[oNFC]:
                IFLAG_[oIFLAG] = -2
                return
            if IGOFX < 0 or IGOFX > 1:
                IFLAG_[oIFLAG] = -2
                return
            if RE < 0.0:
                IFLAG_[oIFLAG] = -2
                return
            if AE < 0.0:
                IFLAG_[oIFLAG] = -2
                return
            if RE == 0.0 and AE == 0.0:
                IFLAG_[oIFLAG] = -2
                return
            IS = 1
            if XPTS_[oXPTS+NXPTS] < XPTS_[oXPTS+1]:
                IS = 2
            NXPTSM = NXPTS - 1
            for K in range(1, NXPTSM + 1):
                if IS != 2:
                    if XPTS_[oXPTS+K+1] <= XPTS_[oXPTS+K]:
                        IFLAG_[oIFLAG] = -2
                        return
                else:
                    if XPTS_[oXPTS+K] <= XPTS_[oXPTS+K+1]:
                        IFLAG_[oIFLAG] = -2
                        return
            KPTS = NXPTS
            C_ML18JR[7] = 0
            if IWORK_[oIWORK+12] != 0:
                C_ML18JR[8] = IWORK_[oIWORK+12]
                KPTS = 1
                C_ML18JR[7] = 1
            C_ML18JR[11] = 1
            if IWORK_[oIWORK+9] == 2:
                C_ML18JR[11] = 2
            if IGOFX != 1:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        for J in range(1, NIC + 1):
                            if ALPHA_[oALPHA+J] != 0.0:
                                _p1 = 43
                                _j = 43
                                break
                        if _j: break
                        for J in range(1, NFC_[oNFC] + 1):
                            if BETA_[oBETA+J] != 0.0:
                                _p2 = 42
                                _j = 42
                                break
                        if _j:
                            _j = 0; continue
                        C_ML8SZ[3] = 3
                        _p1 = 45
                        _j = 45
                        break
                    if _p2 == 42:
                        C_ML8SZ[3] = 2
                        _p1 = 45
                        _j = 45
                        break
                    break
                if _j:
                    _j = 0; continue
            _p1 = 43
        if _p1 == 43:
            C_ML8SZ[3] = 1
            _p1 = 45
        if _p1 == 45:
            C_ML18JR[16] = NFC_[oNFC]
            if IFLAG_[oIFLAG] == 13:
                NFC_[oNFC] = _idiv(NFC_[oNFC], 2)
            KKKYHP = NCOMP*(NFC_[oNFC] + 1) + NEQIVP
            KKKU = NCOMP*NFC_[oNFC]*KPTS
            KKKV = NCOMP*KPTS
            KKKCOE = C_ML18JR[16]
            KKKS = NFC_[oNFC] + 1
            KKKSTO = NCOMP*(NFC_[oNFC] + 1) + NEQIVP + 1
            KKKG = NCOMP
            C_ML18JR[13] = _idiv(C_ML18JR[16]*(C_ML18JR[16] + 1), 2)
            C_ML17BW[0] = 1 + C_ML18JR[13] + C_ML18JR[16]
            LLLIP = C_ML18JR[16]
            KKKSUD = 4*NIC + (NROWA + 1)*NCOMP
            LLLSUD = NIC
            KKKSVC = 1 + 4*C_ML18JR[16] + 2*(C_ML18JR[16]*C_ML18JR[16])
            LLLSVC = 2*C_ML18JR[16]
            NDEQ = NCOMP*NFC_[oNFC] + NEQIVP
            if C_ML8SZ[3] == 1:
                NDEQ = NDEQ + NCOMP
            _t3 = C_ML18JR[11]
            if _t3 == 1:
                _p1 = 51
                continue
            if _t3 == 2:
                _p1 = 52
                continue
            _p1 = 51
        if _p1 == 51:
            C_ML17BW[16] = 33 + 7*NDEQ
            C_ML17BW[17] = 34
            _p1 = 55
            continue
        if _p1 == 52:
            C_ML17BW[16] = 130 + 21*NDEQ
            C_ML17BW[17] = 51
            _p1 = 55
        if _p1 == 55:
            KKKCOF = 5*C_ML18JR[16] + C_ML18JR[16]*C_ML18JR[16]
            LLLCOF = 3 + C_ML18JR[16]
            KKKWS = max(KKKSUD, KKKSVC, C_ML17BW[16], KKKCOF)
            LLLIWS = max(LLLSUD, LLLSVC, C_ML17BW[17], LLLCOF)
            C_ML17BW[1] = KKKYHP + KKKU + KKKV + KKKCOE + KKKS + KKKSTO + KKKG + C_ML17BW[0] + KKKWS
            C_ML17BW[2] = 17 + LLLIP + LLLIWS
            IWORK_[oIWORK+3] = C_ML17BW[1]
            IWORK_[oIWORK+4] = C_ML17BW[0]
            IWORK_[oIWORK+5] = C_ML17BW[2]
            IWORK_[oIWORK+6] = LLLIP
            NRTEMP = NDW - C_ML17BW[1]
            NITEMP = NDIW - C_ML17BW[2]
            if not NRTEMP < 0:
                if NITEMP >= 0:
                    _p1 = 75
                    continue
            _p1 = 70
        if _p1 == 70:
            IFLAG_[oIFLAG] = -1
            if C_ML18JR[7] != 1:
                XERN1 = _pad(_io.sformat('(I8)', [C_ML17BW[1]]), 8)
                XERN2 = _pad(_io.sformat('(I8)', [C_ML17BW[0]]), 8)
                XERN3 = _pad(_io.sformat('(I8)', [C_ML17BW[2]]), 8)
                XERN4 = _pad(_io.sformat('(I8)', [LLLIP]), 8)
                xermsg((['SLATEC'], 0), (['BVSUP'], 0), (['REQUIRED STORAGE FOR WORK ARRAY IS ' + XERN1 + ' + ' + XERN2 + '*(EXPECTED NUMBER OF ORTHONORMALIZATIONS) $$' + 'REQUIRED STORAGE FOR IWORK ARRAY IS ' + XERN3 + ' + ' + XERN4 + '*(EXPECTED NUMBER OF ORTHONORMALIZATIONS)'], 0), ([1], 0), ([0], 0))
            else:
                XERN1 = _pad(_io.sformat('(I8)', [C_ML17BW[1]]), 8)
                XERN2 = _pad(_io.sformat('(I8)', [C_ML17BW[2]]), 8)
                xermsg((['SLATEC'], 0), (['BVSUP'], 0), (['REQUIRED STORAGE FOR WORK ARRAY IS ' + XERN1 + ' + NUMBER OF ORTHONOMALIZATIONS. $$' + 'REQUIRED STORAGE FOR IWORK ARRAY IS ' + XERN2], 0), ([1], 0), ([0], 0))
            return
        if _p1 == 75:
            if C_ML18JR[7] != 0:
                NON = 0
                C_ML18JR[6] = NRTEMP
            else:
                MXNONR = _idiv(NRTEMP, C_ML17BW[0])
                MXNONI = _idiv(NITEMP, LLLIP)
                C_ML18JR[6] = min(MXNONR, MXNONI)
                NON = C_ML18JR[6]
            IWORK_[oIWORK+2] = C_ML18JR[6]
            C_ML18JR[5] = 0
            if IWORK_[oIWORK+11] == 1:
                if C_ML18JR[6] < IWORK_[oIWORK+1]:
                    _p1 = 70
                    continue
                C_ML18JR[5] = 1
                C_ML18JR[6] = IWORK_[oIWORK+1]
                WORK_[oWORK+C_ML18JR[6]+1] = 2.0*XPTS_[oXPTS+NXPTS] - XPTS_[oXPTS+1]
            C_ML17BW[3] = 1 + (C_ML18JR[6] + 1)
            C_ML17BW[4] = C_ML17BW[3] + C_ML18JR[13]*(NON + 1)
            C_ML17BW[5] = C_ML17BW[4] + C_ML18JR[16]*(NON + 1)
            C_ML17BW[6] = C_ML17BW[5] + KKKYHP
            C_ML17BW[7] = C_ML17BW[6] + KKKU
            C_ML17BW[8] = C_ML17BW[7] + KKKV
            C_ML17BW[9] = C_ML17BW[8] + KKKCOE
            C_ML17BW[10] = C_ML17BW[9] + KKKS
            C_ML17BW[11] = C_ML17BW[10] + KKKSTO
            C_ML17BW[12] = C_ML17BW[11] + KKKG
            C_ML17BW[13] = C_ML17BW[12] + KKKWS
            C_ML17BW[14] = 18 + C_ML18JR[16]*(NON + 1)
            C_ML17BW[15] = C_ML17BW[14] + LLLIWS
            C_ML18JR[12] = 0
            if IWORK_[oIWORK+10] == 1:
                C_ML18JR[12] = 1
            C_ML18JR[10] = 0
            if IWORK_[oIWORK+15] == 1:
                C_ML18JR[10] = 1
            C_ML8SZ[6] = NFC_[oNFC]
            C_ML8SZ[5] = NCOMP
            C_ML8SZ[2] = IGOFX
            C_ML18JR[3] = NXPTS
            C_ML18JR[4] = NIC
            C_ML18JR[1] = RE
            C_ML18JR[0] = AE
            C_ML18JR[14] = NEQIVP
            C_ML15TO[27] = 20
            if IWORK_[oIWORK+13] == -1:
                C_ML15TO[27] = max(1, IWORK_[oIWORK+14])
            C_ML15TO[4] = XPTS_[oXPTS+1]
            C_ML15TO[5] = XPTS_[oXPTS+NXPTS]
            C_ML8SZ[1] = C_ML15TO[5]
            C_ML18JR[17] = 1
            if C_ML8SZ[3] == 3 and C_ML18JR[5] == 1:
                WORK_[oWORK+C_ML18JR[6]+1] = C_ML15TO[5]
            exbvp(_Y, _NROWY, _XPTS, _A, _NROWA, _ALPHA, _B, _NROWB, _BETA, _IFLAG, _WORK, _IWORK)
            NFC_[oNFC] = C_ML18JR[16]
            IWORK_[oIWORK+17] = IWORK_[oIWORK+C_ML17BW[14]]
            return
        break
