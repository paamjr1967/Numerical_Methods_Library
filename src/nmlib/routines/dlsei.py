from .._rt import _io, _pad, sqrt
from .d1mach import d1mach
from .dasum import dasum
from .daxpy import daxpy
from .dcopy import dcopy
from .ddot import ddot
from .dh12 import dh12
from .dlsi import dlsi
from .dnrm2 import dnrm2
from .dscal import dscal
from .dswap import dswap
from .xermsg import xermsg

DRELPR_ = [0.0]
FIRST_ = [True]

def dlsei(_W, _MDW, _ME, _MA, _MG, _N, _PRGOPT, _X, _RNORME, _RNORML, _MODE, _WS, _IP):
    """Solve a linearly constrained least squares problem with equality and inequality constraints, and optionally compute a covariance matrix."""
    MDW = _MDW[0][_MDW[1]]
    ME = _ME[0][_ME[1]]
    MA = _MA[0][_MA[1]]
    MG = _MG[0][_MG[1]]
    N = _N[0][_N[1]]
    RNORME_, oRNORME = _RNORME
    RNORML_, oRNORML = _RNORML
    MODE_, oMODE = _MODE
    UP_ = [0.0]
    ENORM = FNORM = GAM = RB = RN = RNMAX = SIZE = SN = SNMAX = T = TAU = UJ = 0.0
    VJ = XNORM = XNRME = 0.0
    I = IMAX = J = JP1 = K = KEY = KRANKE = LAST = LCHK = LINK = M = MAPKE1 = 0
    MDEQC = MEND = MEP1 = N1 = N2 = NEXT = NLINK = NOPT = NP1 = NTIMES = 0
    COV = False
    XERN1 = XERN2 = XERN3 = XERN4 = '        '
    W_, oW_ = _W
    s1W = MDW
    oW = oW_ - s1W - 1
    PRGOPT_, oPRGOPT_ = _PRGOPT
    oPRGOPT = oPRGOPT_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    WS_, oWS_ = _WS
    oWS = oWS_ - 1
    IP_, oIP_ = _IP
    oIP = oIP_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                DRELPR_[0] = d1mach(([4], 0))
            FIRST_[0] = False
            TAU = sqrt(DRELPR_[0])
            MODE_[oMODE] = 4
            if min(N, ME, MA, MG) < 0:
                XERN1 = _pad(_io.sformat('(I8)', [N]), 8)
                XERN2 = _pad(_io.sformat('(I8)', [ME]), 8)
                XERN3 = _pad(_io.sformat('(I8)', [MA]), 8)
                XERN4 = _pad(_io.sformat('(I8)', [MG]), 8)
                xermsg((['SLATEC'], 0), (['LSEI'], 0), (['ALL OF THE VARIABLES N, ME,' + ' MA, MG MUST BE .GE. 0$$ENTERED ROUTINE WITH' + '$$N  = ' + XERN1 + '$$ME = ' + XERN2 + '$$MA = ' + XERN3 + '$$MG = ' + XERN4], 0), ([2], 0), ([1], 0))
                return
            if IP_[oIP+1] > 0:
                LCHK = 2*(ME + N) + max(MA + MG, N) + (MG + 2)*(N + 7)
                if IP_[oIP+1] < LCHK:
                    XERN1 = _pad(_io.sformat('(I8)', [LCHK]), 8)
                    xermsg((['SLATEC'], 0), (['DLSEI'], 0), (['INSUFFICIENT STORAGE ' + 'ALLOCATED FOR WS(*), NEED LW = ' + XERN1], 0), ([2], 0), ([1], 0))
                    return
            if IP_[oIP+2] > 0:
                LCHK = MG + 2*N + 2
                if IP_[oIP+2] < LCHK:
                    XERN1 = _pad(_io.sformat('(I8)', [LCHK]), 8)
                    xermsg((['SLATEC'], 0), (['DLSEI'], 0), (['INSUFFICIENT STORAGE ' + 'ALLOCATED FOR IP(*), NEED LIP = ' + XERN1], 0), ([2], 0), ([1], 0))
                    return
            M = ME + MA + MG
            if N <= 0 or M <= 0:
                MODE_[oMODE] = 0
                RNORME_[oRNORME] = 0.0
                RNORML_[oRNORML] = 0.0
                return
            if MDW < M:
                xermsg((['SLATEC'], 0), (['DLSEI'], 0), (['MDW.LT.ME+MA+MG IS AN ERROR'], 0), ([2], 0), ([1], 0))
                return
            NP1 = N + 1
            KRANKE = min(ME, N)
            N1 = 2*KRANKE + 1
            N2 = N1 + N
            dcopy(_N, ([1.0], 0), ([0], 0), (WS_, oWS+N1), ([1], 0))
            COV = False
            NOPT = 1000
            NTIMES = 0
            NLINK = 100000
            LAST = 1
            LINK = int(PRGOPT_[oPRGOPT+1])
            if LINK == 0 or LINK > NLINK:
                xermsg((['SLATEC'], 0), (['DLSEI'], 0), (['THE OPTION VECTOR IS UNDEFINED'], 0), ([2], 0), ([1], 0))
                return
            while True:
                if LINK > 1:
                    NTIMES = NTIMES + 1
                    if NTIMES > NOPT:
                        xermsg((['SLATEC'], 0), (['DLSEI'], 0), (['THE LINKS IN THE OPTION VECTOR ARE CYCLING.'], 0), ([2], 0), ([1], 0))
                        return
                    KEY = int(PRGOPT_[oPRGOPT+LAST+1])
                    if KEY == 1:
                        COV = PRGOPT_[oPRGOPT+LAST+2] != 0.0
                    elif KEY == 2 and PRGOPT_[oPRGOPT+LAST+2] != 0.0:
                        for J in range(1, N + 1):
                            T = dnrm2(([M], 0), (W_, oW+J*s1W+1), ([1], 0))
                            if T != 0.0:
                                T = 1.0/T
                            WS_[oWS+J + N1-1] = T
                    elif KEY == 3:
                        dcopy(_N, (PRGOPT_, oPRGOPT+LAST+2), ([1], 0), (WS_, oWS+N1), ([1], 0))
                    elif KEY == 4:
                        TAU = max(DRELPR_[0], PRGOPT_[oPRGOPT+LAST+2])
                    NEXT = int(PRGOPT_[oPRGOPT+LINK])
                    if NEXT <= 0 or NEXT > NLINK:
                        xermsg((['SLATEC'], 0), (['DLSEI'], 0), (['THE OPTION VECTOR IS UNDEFINED'], 0), ([2], 0), ([1], 0))
                        return
                    LAST = LINK
                    LINK = NEXT
                    continue
                break
            for J in range(1, N + 1):
                dscal(([M], 0), (WS_, oWS+N1 + J-1), (W_, oW+J*s1W+1), ([1], 0))
            if COV and MDW < N:
                xermsg((['SLATEC'], 0), (['DLSEI'], 0), (['MDW .LT. N WHEN COV MATRIX NEEDED, IS AN ERROR'], 0), ([2], 0), ([1], 0))
                return
            MODE_[oMODE] = 0
            ENORM = 0.0
            for J in range(1, N + 1):
                ENORM = max(ENORM, dasum(_ME, (W_, oW+J*s1W+1), ([1], 0)))
            FNORM = dasum(_ME, (W_, oW+NP1*s1W+1), ([1], 0))
            SNMAX = 0.0
            RNMAX = 0.0
            for I in range(1, KRANKE + 1):
                for K in range(I, ME + 1):
                    SN = ddot(([N - I + 1], 0), (W_, oW+K+I*s1W), _MDW, (W_, oW+K+I*s1W), _MDW)
                    RN = ddot(([I - 1], 0), (W_, oW+K+s1W), _MDW, (W_, oW+K+s1W), _MDW)
                    if RN == 0.0 and SN > SNMAX:
                        SNMAX = SN
                        IMAX = K
                    elif K == I or SN*RNMAX > RN*SNMAX:
                        SNMAX = SN
                        RNMAX = RN
                        IMAX = K
                if I != IMAX:
                    dswap(([NP1], 0), (W_, oW+I+s1W), _MDW, (W_, oW+IMAX+s1W), _MDW)
                if SNMAX > RNMAX*(TAU*TAU):
                    dh12(([1], 0), ([I], 0), ([I + 1], 0), _N, (W_, oW+I+s1W), _MDW, (WS_, oWS+I), (W_, oW+I+s1W+1), _MDW, ([1], 0), ([M - I], 0))
                else:
                    KRANKE = I - 1
                    _p1 = 160
                    _j = 160
                    break
            if _j:
                _j = 0; continue
            _p1 = 160
        if _p1 == 160:
            dcopy(([KRANKE], 0), _W, ([MDW + 1], 0), (WS_, oWS+KRANKE+1), ([1], 0))
            if KRANKE < ME:
                for K in range(KRANKE, 0, -1):
                    dh12(([1], 0), ([K], 0), ([KRANKE + 1], 0), _ME, (W_, oW+K*s1W+1), ([1], 0), (UP_, 0), _W, ([1], 0), _MDW, ([K - 1], 0))
                    dh12(([2], 0), ([K], 0), ([KRANKE + 1], 0), _ME, (W_, oW+K*s1W+1), ([1], 0), (UP_, 0), (W_, oW+NP1*s1W+1), ([1], 0), ([1], 0), ([1], 0))
            dcopy(([KRANKE], 0), (W_, oW+NP1*s1W+1), ([1], 0), _X, ([1], 0))
            for I in range(1, KRANKE + 1):
                X_[oX+I] = (X_[oX+I] - ddot(([I - 1], 0), (W_, oW+I+s1W), _MDW, _X, ([1], 0)))/W_[oW+I+I*s1W]
            MEP1 = ME + 1
            RNORML_[oRNORML] = 0.0
            for I in range(MEP1, M + 1):
                W_[oW+I+NP1*s1W] = W_[oW+I+NP1*s1W] - ddot(([KRANKE], 0), (W_, oW+I+s1W), _MDW, _X, ([1], 0))
                SN = ddot(([KRANKE], 0), (W_, oW+I+s1W), _MDW, (W_, oW+I+s1W), _MDW)
                RN = ddot(([N - KRANKE], 0), (W_, oW+I+(KRANKE + 1)*s1W), _MDW, (W_, oW+I+(KRANKE + 1)*s1W), _MDW)
                if RN <= SN*(TAU*TAU) and KRANKE < N:
                    dcopy(([N - KRANKE], 0), ([0.0], 0), ([0], 0), (W_, oW+I+(KRANKE + 1)*s1W), _MDW)
            RNORME_[oRNORME] = dnrm2(([ME - KRANKE], 0), (W_, oW+KRANKE+NP1*s1W+1), ([1], 0))
            if KRANKE < ME:
                for J in range(1, NP1 + 1):
                    dcopy(([M - ME], 0), (W_, oW+ME+J*s1W+1), ([1], 0), (W_, oW+KRANKE+J*s1W+1), ([1], 0))
            dlsi((W_, oW+KRANKE+(KRANKE + 1)*s1W+1), _MDW, _MA, _MG, ([N - KRANKE], 0), _PRGOPT, (X_, oX+KRANKE+1), _RNORML, _MODE, (WS_, oWS+N2), (IP_, oIP+2))
            if ME > 0:
                MDEQC = 0
                XNRME = dasum(([KRANKE], 0), (W_, oW+NP1*s1W+1), ([1], 0))
                if RNORME_[oRNORME] > TAU*(ENORM*XNRME + FNORM):
                    MDEQC = 1
                MODE_[oMODE] = MODE_[oMODE] + MDEQC
                if KRANKE == N and MG > 0:
                    XNORM = dasum(_N, _X, ([1], 0))
                    MAPKE1 = MA + KRANKE + 1
                    MEND = MA + KRANKE + MG
                    for I in range(MAPKE1, MEND + 1):
                        SIZE = dasum(_N, (W_, oW+I+s1W), _MDW)*XNORM + abs(W_[oW+I+NP1*s1W])
                        if W_[oW+I+NP1*s1W] > TAU*SIZE:
                            MODE_[oMODE] = MODE_[oMODE] + 2
                            _p1 = 290
                            _j = 290
                            break
                    if _j:
                        _j = 0; continue
            if KRANKE > 0:
                dcopy(([KRANKE], 0), (WS_, oWS+KRANKE+1), ([1], 0), _W, ([MDW + 1], 0))
                for I in range(KRANKE, 0, -1):
                    dh12(([2], 0), ([I], 0), ([I + 1], 0), _N, (W_, oW+I+s1W), _MDW, (WS_, oWS+I), _X, ([1], 0), ([1], 0), ([1], 0))
                if COV:
                    for J in range(min(KRANKE, N - 1), 0, -1):
                        RB = WS_[oWS+J]*W_[oW+J+J*s1W]
                        if RB != 0.0:
                            RB = 1.0/RB
                        JP1 = J + 1
                        for I in range(JP1, N + 1):
                            W_[oW+I+J*s1W] = RB*ddot(([N - J], 0), (W_, oW+I+JP1*s1W), _MDW, (W_, oW+J+JP1*s1W), _MDW)
                        GAM = 0.5*RB*ddot(([N - J], 0), (W_, oW+JP1+J*s1W), ([1], 0), (W_, oW+J+JP1*s1W), _MDW)
                        daxpy(([N - J], 0), ([GAM], 0), (W_, oW+J+JP1*s1W), _MDW, (W_, oW+JP1+J*s1W), ([1], 0))
                        for I in range(JP1, N + 1):
                            for K in range(I, N + 1):
                                W_[oW+I+K*s1W] = W_[oW+I+K*s1W] + W_[oW+J+I*s1W]*W_[oW+K+J*s1W] + W_[oW+I+J*s1W]*W_[oW+J+K*s1W]
                                W_[oW+K+I*s1W] = W_[oW+I+K*s1W]
                        UJ = WS_[oWS+J]
                        VJ = GAM*UJ
                        W_[oW+J+J*s1W] = UJ*VJ + UJ*VJ
                        for I in range(JP1, N + 1):
                            W_[oW+J+I*s1W] = UJ*W_[oW+I+J*s1W] + VJ*W_[oW+J+I*s1W]
                        dcopy(([N - J], 0), (W_, oW+J+JP1*s1W), _MDW, (W_, oW+JP1+J*s1W), ([1], 0))
            if COV:
                for I in range(1, N + 1):
                    dscal(_N, (WS_, oWS+I + N1-1), (W_, oW+I+s1W), _MDW)
                    dscal(_N, (WS_, oWS+I + N1-1), (W_, oW+I*s1W+1), ([1], 0))
            _p1 = 290
        if _p1 == 290:
            if MODE_[oMODE] <= 1:
                for J in range(1, N + 1):
                    X_[oX+J] = X_[oX+J]*WS_[oWS+N1 + J-1]
            IP_[oIP+1] = KRANKE
            IP_[oIP+3] = IP_[oIP+3] + 2*KRANKE + N
            return
        break
