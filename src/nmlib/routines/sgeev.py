from .balanc import balanc
from .balbak import balbak
from .hqr import hqr
from .hqr2 import hqr2
from .orthes import orthes
from .ortran import ortran
from .scopy import scopy
from .scopym import scopym
from .xermsg import xermsg

def sgeev(_A, _LDA, _N, _E, _V, _LDV, _WORK, _JOB, _INFO):
    """Compute the eigenvalues and, optionally, the eigenvectors of a real general matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    LDV = _LDV[0][_LDV[1]]
    JOB = _JOB[0][_JOB[1]]
    INFO_, oINFO = _INFO
    IHI_ = [0]
    ILO_ = [0]
    I = J = JB = K = KM = KP = L = MDIM = M = 0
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
                xermsg((['SLATEC'], 0), (['SGEEV'], 0), (['N .GT. LDA.'], 0), ([1], 0), ([1], 0))
            if N > LDA:
                return
            if N < 1:
                xermsg((['SLATEC'], 0), (['SGEEV'], 0), (['N .LT. 1'], 0), ([2], 0), ([1], 0))
            if N < 1:
                return
            if not (N == 1 and JOB == 0):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        MDIM = LDA
                        if JOB != 0:
                            if N > LDV:
                                xermsg((['SLATEC'], 0), (['SGEEV'], 0), (['JOB .NE. 0 AND N .GT. LDV.'], 0), ([3], 0), ([1], 0))
                            if N > LDV:
                                return
                            if N == 1:
                                _p1 = 35
                                _j = 35
                                break
                            MDIM = min(LDA, LDV)
                            if LDA < LDV:
                                xermsg((['SLATEC'], 0), (['SGEEV'], 0), (['LDA.LT.LDV,  ELEMENTS OF V OTHER THAN THE N BY N OUTPUT ' + 'ELEMENTS HAVE BEEN CHANGED.'], 0), ([5], 0), ([0], 0))
                            if LDA <= LDV:
                                _p2 = 5
                                continue
                            xermsg((['SLATEC'], 0), (['SGEEV'], 0), (['LDA.GT.LDV, ELEMENTS OF A OTHER THAN THE N BY N INPUT ' + 'ELEMENTS HAVE BEEN CHANGED.'], 0), ([4], 0), ([0], 0))
                            L = N - 1
                            _r3 = range(1, L + 1)
                            for J in _r3:
                                M = 1 + J*LDV
                                K = 1 + J*LDA
                                scopy(_N, (A_, oA+K), ([1], 0), (A_, oA+M), ([1], 0))
                            else: J = _r3.start + len(_r3)*_r3.step
                        _p2 = 5
                    if _p2 == 5:
                        balanc(([MDIM], 0), _N, _A, (ILO_, 0), (IHI_, 0), (WORK_, oWORK+1))
                        orthes(([MDIM], 0), _N, (ILO_, 0), (IHI_, 0), _A, (WORK_, oWORK+N+1))
                        if JOB == 0:
                            hqr(_LDA, _N, (ILO_, 0), (IHI_, 0), _A, (E_, oE+1), (E_, oE+N+1), _INFO)
                        else:
                            ortran(([MDIM], 0), _N, (ILO_, 0), (IHI_, 0), _A, (WORK_, oWORK+N+1), _V)
                            hqr2(([MDIM], 0), _N, (ILO_, 0), (IHI_, 0), _A, (E_, oE+1), (E_, oE+N+1), _V, _INFO)
                            if INFO_[oINFO] != 0:
                                _p2 = 30
                                continue
                            balbak(([MDIM], 0), _N, (ILO_, 0), (IHI_, 0), (WORK_, oWORK+1), _N, _V)
                            for JB in range(1, N + 1):
                                J = N + 1 - JB
                                I = N + J
                                K = (J - 1)*MDIM + 1
                                KP = K + MDIM
                                KM = K - MDIM
                                if E_[oE+I] >= 0.0:
                                    scopy(_N, (V_, oV+K), ([1], 0), (WORK_, oWORK+1), ([2], 0))
                                if E_[oE+I] < 0.0:
                                    scopy(_N, (V_, oV+KM), ([1], 0), (WORK_, oWORK+1), ([2], 0))
                                if E_[oE+I] == 0.0:
                                    scopy(_N, ([0.0], 0), ([0], 0), (WORK_, oWORK+2), ([2], 0))
                                if E_[oE+I] > 0.0:
                                    scopy(_N, (V_, oV+KP), ([1], 0), (WORK_, oWORK+2), ([2], 0))
                                if E_[oE+I] < 0.0:
                                    scopym(_N, (V_, oV+K), ([1], 0), (WORK_, oWORK+2), ([2], 0))
                                L = 2*(J - 1)*LDV + 1
                                scopy(([2*N], 0), (WORK_, oWORK+1), ([1], 0), (V_, oV+L), ([1], 0))
                        _p2 = 30
                    if _p2 == 30:
                        scopy(_N, (E_, oE+1), ([1], 0), (WORK_, oWORK+1), ([1], 0))
                        scopy(_N, (E_, oE+N+1), ([1], 0), (E_, oE+2), ([2], 0))
                        scopy(_N, (WORK_, oWORK+1), ([1], 0), (E_, oE+1), ([2], 0))
                        return
                    break
                if _j:
                    _j = 0; continue
            _p1 = 35
        if _p1 == 35:
            E_[oE+1] = A_[oA+1]
            E_[oE+2] = 0.0
            INFO_[oINFO] = 0
            if JOB == 0:
                return
            V_[oV+1] = A_[oA+1]
            V_[oV+2] = 0.0
            return
        break
