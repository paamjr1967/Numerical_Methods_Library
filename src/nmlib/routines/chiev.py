from .htribk import htribk
from .htridi import htridi
from .imtql2 import imtql2
from .scopy import scopy
from .scopym import scopym
from .tqlrat import tqlrat
from .xermsg import xermsg

def chiev(_A, _LDA, _N, _E, _V, _LDV, _WORK, _JOB, _INFO):
    """Compute the eigenvalues and, optionally, the eigenvectors of a complex Hermitian matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    LDV = _LDV[0][_LDV[1]]
    JOB = _JOB[0][_JOB[1]]
    INFO_, oINFO = _INFO
    I = J = K = L = M = MDIM = 0
    A_, oA_ = _A
    oA = oA_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    V_, oV_ = _V
    oV = oV_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if N > LDA:
                xermsg((['SLATEC'], 0), (['CHIEV'], 0), (['N .GT. LDA.'], 0), ([1], 0), ([1], 0))
            if N > LDA:
                return
            if N < 1:
                xermsg((['SLATEC'], 0), (['CHIEV'], 0), (['N .LT. 1'], 0), ([2], 0), ([1], 0))
            if N < 1:
                return
            if not (N == 1 and JOB == 0):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        MDIM = 2*LDA
                        if JOB != 0:
                            if N > LDV:
                                xermsg((['SLATEC'], 0), (['CHIEV'], 0), (['JOB .NE. 0 AND N .GT. LDV.'], 0), ([3], 0), ([1], 0))
                            if N > LDV:
                                return
                            if N == 1:
                                _p1 = 35
                                _j = 35
                                break
                            MDIM = min(MDIM, 2*LDV)
                            if LDA < LDV:
                                xermsg((['SLATEC'], 0), (['CHIEV'], 0), (['LDA.LT.LDV,  ELEMENTS OF V OTHER THAN THE N BY N OUTPUT ' + 'ELEMENTS HAVE BEEN CHANGED.'], 0), ([5], 0), ([0], 0))
                            if LDA <= LDV:
                                _p2 = 5
                                continue
                            xermsg((['SLATEC'], 0), (['CHIEV'], 0), (['LDA.GT.LDV, ELEMENTS OF A OTHER THAN THE N BY N INPUT ' + 'ELEMENTS HAVE BEEN CHANGED.'], 0), ([4], 0), ([0], 0))
                            L = N - 1
                            for J in range(1, L + 1):
                                M = 1 + J*2*LDV
                                K = 1 + J*2*LDA
                                scopy(([2*N], 0), (A_, oA+K), ([1], 0), (A_, oA+M), ([1], 0))
                        _p2 = 5
                    if _p2 == 5:
                        for J in range(1, N + 1):
                            K = (J - 1)*(MDIM + 2) + 1
                            if A_[oA+K+1] != 0.0:
                                xermsg((['SLATEC'], 0), (['CHIEV'], 0), (['NONREAL ELEMENT ON DIAGONAL OF A'], 0), ([6], 0), ([1], 0))
                            if A_[oA+K+1] != 0.0:
                                return
                            scopy(([N - J + 1], 0), (A_, oA+K), ([MDIM], 0), (A_, oA+K), ([2], 0))
                            scopym(([N - J + 1], 0), (A_, oA+K+1), ([MDIM], 0), (A_, oA+K+1), ([2], 0))
                        for J in range(1, N + 1):
                            K = (J - 1)*MDIM + 1
                            L = K + N
                            scopy(_N, (A_, oA+K+1), ([2], 0), (WORK_, oWORK+1), ([1], 0))
                            scopy(_N, (A_, oA+K), ([2], 0), (A_, oA+K), ([1], 0))
                            scopy(_N, (WORK_, oWORK+1), ([1], 0), (A_, oA+L), ([1], 0))
                        htridi(([MDIM], 0), _N, (A_, oA+1), (A_, oA+N+1), _E, (WORK_, oWORK+1), (WORK_, oWORK+N+1), (WORK_, oWORK+2*N+1))
                        if JOB != 0:
                            for J in range(1, N + 1):
                                K = (J - 1)*MDIM + 1
                                M = K + N - 1
                                _r3 = range(K, M + 1)
                                for I in _r3:
                                    V_[oV+I] = 0.0
                                else: I = _r3.start + len(_r3)*_r3.step
                                I = K + J - 1
                                V_[oV+I] = 1.0
                            imtql2(([MDIM], 0), _N, _E, (WORK_, oWORK+1), _V, _INFO)
                            if INFO_[oINFO] != 0:
                                return
                            htribk(([MDIM], 0), _N, (A_, oA+1), (A_, oA+N+1), (WORK_, oWORK+2*N+1), _N, (V_, oV+1), (V_, oV+N+1))
                            for J in range(1, N + 1):
                                K = (J - 1)*MDIM + 1
                                I = (J - 1)*2*LDV + 1
                                L = K + N
                                scopy(_N, (V_, oV+K), ([1], 0), (WORK_, oWORK+1), ([1], 0))
                                scopy(_N, (V_, oV+L), ([1], 0), (V_, oV+I+1), ([2], 0))
                                scopy(_N, (WORK_, oWORK+1), ([1], 0), (V_, oV+I), ([2], 0))
                            return
                        tqlrat(_N, _E, (WORK_, oWORK+N+1), _INFO)
                        return
                    break
                if _j:
                    _j = 0; continue
            _p1 = 35
        if _p1 == 35:
            if A_[oA+2] != 0.0:
                xermsg((['SLATEC'], 0), (['CHIEV'], 0), (['NONREAL ELEMENT ON DIAGONAL OF A'], 0), ([6], 0), ([1], 0))
            if A_[oA+2] != 0.0:
                return
            E_[oE+1] = A_[oA+1]
            INFO_[oINFO] = 0
            if JOB == 0:
                return
            V_[oV+1] = A_[oA+1]
            V_[oV+2] = 0.0
            return
        break
