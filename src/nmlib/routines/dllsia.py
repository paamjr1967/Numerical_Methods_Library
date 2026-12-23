from .d1mach import d1mach
from .du11ls import du11ls
from .du12ls import du12ls
from .xermsg import xermsg

def dllsia(_A, _MDA, _M, _N, _B, _MDB, _NB, _RE, _AE, _KEY, _MODE, _NP, _KRANK, _KSURE, _RNORM, _W, _LW, _IWORK, _LIW, _INFO):
    """Solve linear least squares problems by performing a QR factorization of the input matrix using Householder transformations.  Emphasis is put on detecting possible rank deficiency."""
    MDA = _MDA[0][_MDA[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    MDB = _MDB[0][_MDB[1]]
    NB = _NB[0][_NB[1]]
    KEY = _KEY[0][_KEY[1]]
    MODE = _MODE[0][_MODE[1]]
    NP = _NP[0][_NP[1]]
    KRANK_, oKRANK = _KRANK
    KSURE_, oKSURE = _KSURE
    LW = _LW[0][_LW[1]]
    LIW = _LIW[0][_LIW[1]]
    INFO_, oINFO = _INFO
    IT = N1 = N2 = N3 = N4 = N5 = I = 0
    EPS = 0.0
    A_, oA_ = _A
    s1A = MDA
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = MDB
    oB = oB_ - s1B - 1
    RE_, oRE_ = _RE
    oRE = oRE_ - 1
    AE_, oAE_ = _AE
    oAE = oAE_ - 1
    RNORM_, oRNORM_ = _RNORM
    oRNORM = oRNORM_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if INFO_[oINFO] < 0 or INFO_[oINFO] > 1:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['INFO OUT OF RANGE'], 0), ([2], 0), ([1], 0))
                return
            IT = INFO_[oINFO]
            INFO_[oINFO] = -1
            if NB == 0 and IT == 1:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['SOLUTION ONLY (INFO=1) BUT NO RIGHT HAND SIDE (NB=0)'], 0), ([1], 0), ([0], 0))
                return
            if M < 1:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['M.LT.1'], 0), ([2], 0), ([1], 0))
                return
            if N < 1:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['N.LT.1'], 0), ([2], 0), ([1], 0))
                return
            if N > M:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['N.GT.M'], 0), ([2], 0), ([1], 0))
                return
            if MDA < M:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['MDA.LT.M'], 0), ([2], 0), ([1], 0))
                return
            if LIW < M + N:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['LIW.LT.M+N'], 0), ([2], 0), ([1], 0))
                return
            if MODE < 0 or MODE > 3:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['MODE OUT OF RANGE'], 0), ([2], 0), ([1], 0))
                return
            if NB != 0:
                if NB < 0:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['NB.LT.0'], 0), ([2], 0), ([1], 0))
                    return
                if MDB < M:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['MDB.LT.M'], 0), ([2], 0), ([1], 0))
                    return
                if IT == 0:
                    _p1 = 4
                    continue
                _p1 = 400
                continue
            _p1 = 4
        if _p1 == 4:
            if KEY < 0 or KEY > 3:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['KEY OUT OF RANGE'], 0), ([2], 0), ([1], 0))
                return
            if KEY == 0 and LW < 5*N:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['INSUFFICIENT WORK SPACE'], 0), ([8], 0), ([1], 0))
                INFO_[oINFO] = -1
                return
            if KEY == 1 and LW < 4*N:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['INSUFFICIENT WORK SPACE'], 0), ([8], 0), ([1], 0))
                INFO_[oINFO] = -1
                return
            if KEY == 2 and LW < 4*N:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['INSUFFICIENT WORK SPACE'], 0), ([8], 0), ([1], 0))
                INFO_[oINFO] = -1
                return
            if KEY == 3 and LW < 3*N:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['INSUFFICIENT WORK SPACE'], 0), ([8], 0), ([1], 0))
                INFO_[oINFO] = -1
                return
            if NP < 0 or NP > N:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['NP OUT OF RANGE'], 0), ([2], 0), ([1], 0))
                return
            EPS = 10.0*d1mach(([3], 0))
            N1 = 1
            N2 = N1 + N
            N3 = N2 + N
            N4 = N3 + N
            N5 = N4 + N
            if KEY != 1:
                if KEY == 2:
                    _p1 = 200
                    continue
                if KEY == 3:
                    _p1 = 300
                    continue
                if RE_[oRE+1] < 0.0:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['RE(I) .LT. 0'], 0), ([2], 0), ([1], 0))
                    return
                if RE_[oRE+1] > 1.0:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['RE(I) .GT. 1'], 0), ([2], 0), ([1], 0))
                    return
                if RE_[oRE+1] < EPS:
                    RE_[oRE+1] = EPS
                if AE_[oAE+1] < 0.0:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['AE(I) .LT. 0'], 0), ([2], 0), ([1], 0))
                    return
                for I in range(1, N + 1):
                    W_[oW+N4 - 1 + I] = RE_[oRE+1]
                    W_[oW+N5 - 1 + I] = AE_[oAE+1]
                du11ls(_A, _MDA, _M, _N, (W_, oW+N4), (W_, oW+N5), _MODE, _NP, _KRANK, _KSURE, (W_, oW+N1), (W_, oW+N2), (W_, oW+N3), (IWORK_, oIWORK+N1), (IWORK_, oIWORK+N2))
                _p1 = 400
                continue
            if AE_[oAE+1] < 0.0:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['AE(I) .LT. 0'], 0), ([2], 0), ([1], 0))
                return
            for I in range(1, N + 1):
                if RE_[oRE+I] < 0.0:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['RE(I) .LT. 0'], 0), ([2], 0), ([1], 0))
                    return
                if RE_[oRE+I] > 1.0:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['RE(I) .GT. 1'], 0), ([2], 0), ([1], 0))
                    return
                if RE_[oRE+I] < EPS:
                    RE_[oRE+I] = EPS
                W_[oW+N4 - 1 + I] = AE_[oAE+1]
            du11ls(_A, _MDA, _M, _N, _RE, (W_, oW+N4), _MODE, _NP, _KRANK, _KSURE, (W_, oW+N1), (W_, oW+N2), (W_, oW+N3), (IWORK_, oIWORK+N1), (IWORK_, oIWORK+N2))
            _p1 = 400
            continue
        if _p1 == 200:
            if RE_[oRE+1] < 0.0:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['RE(I) .LT. 0'], 0), ([2], 0), ([1], 0))
                return
            if RE_[oRE+1] > 1.0:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['RE(I) .GT. 1'], 0), ([2], 0), ([1], 0))
                return
            if RE_[oRE+1] < EPS:
                RE_[oRE+1] = EPS
            for I in range(1, N + 1):
                W_[oW+N4 - 1 + I] = RE_[oRE+1]
                if AE_[oAE+I] < 0.0:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['AE(I) .LT. 0'], 0), ([2], 0), ([1], 0))
                    return
            du11ls(_A, _MDA, _M, _N, (W_, oW+N4), _AE, _MODE, _NP, _KRANK, _KSURE, (W_, oW+N1), (W_, oW+N2), (W_, oW+N3), (IWORK_, oIWORK+N1), (IWORK_, oIWORK+N2))
            _p1 = 400
            continue
        if _p1 == 300:
            for I in range(1, N + 1):
                if RE_[oRE+I] < 0.0:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['RE(I) .LT. 0'], 0), ([2], 0), ([1], 0))
                    return
                if RE_[oRE+I] > 1.0:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['RE(I) .GT. 1'], 0), ([2], 0), ([1], 0))
                    return
                if RE_[oRE+I] < EPS:
                    RE_[oRE+I] = EPS
                if AE_[oAE+I] < 0.0:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['AE(I) .LT. 0'], 0), ([2], 0), ([1], 0))
                    return
            du11ls(_A, _MDA, _M, _N, _RE, _AE, _MODE, _NP, _KRANK, _KSURE, (W_, oW+N1), (W_, oW+N2), (W_, oW+N3), (IWORK_, oIWORK+N1), (IWORK_, oIWORK+N2))
            _p1 = 400
        if _p1 == 400:
            if KRANK_[oKRANK] == N:
                INFO_[oINFO] = 5
            else:
                if KRANK_[oKRANK] == 0:
                    INFO_[oINFO] = 3
                    _p1 = 410
                    continue
                if not KRANK_[oKRANK] >= NP:
                    INFO_[oINFO] = 4
                    return
                INFO_[oINFO] = MODE
                if MODE == 0:
                    return
            _p1 = 410
        if _p1 == 410:
            if NB == 0:
                return
            N1 = 1
            N2 = N1 + N
            N3 = N2 + N
            if INFO_[oINFO] == 2:
                if LW < N3 - 1:
                    xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['INSUFFICIENT WORK SPACE'], 0), ([8], 0), ([1], 0))
                    INFO_[oINFO] = -1
                    return
                du12ls(_A, _MDA, _M, _N, _B, _MDB, _NB, _MODE, _KRANK, _RNORM, (W_, oW+N1), (W_, oW+N2), (IWORK_, oIWORK+N1), (IWORK_, oIWORK+N2))
                return
            if LW < N2 - 1:
                xermsg((['SLATEC'], 0), (['DLLSIA'], 0), (['INSUFFICIENT WORK SPACE'], 0), ([8], 0), ([1], 0))
                INFO_[oINFO] = -1
                return
            du12ls(_A, _MDA, _M, _N, _B, _MDB, _NB, _MODE, _KRANK, _RNORM, (W_, oW+N1), (W_, oW+N1), (IWORK_, oIWORK+N1), (IWORK_, oIWORK+N2))
            return
        break
