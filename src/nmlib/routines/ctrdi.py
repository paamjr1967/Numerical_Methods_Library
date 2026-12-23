from .._rt import _idiv, _imod
from .caxpy import caxpy
from .cscal import cscal

def ctrdi(_T, _LDT, _N, _DET, _JOB, _INFO):
    """Compute the determinant and inverse of a triangular matrix."""
    LDT = _LDT[0][_LDT[1]]
    N = _N[0][_N[1]]
    JOB = _JOB[0][_JOB[1]]
    INFO_, oINFO = _INFO
    TEMP = ZDUM = complex(0.0, 0.0)
    TEN = 0.0
    I = J = K = KB = KM1 = KP1 = 0
    T_, oT_ = _T
    s1T = LDT
    oT = oT_ - s1T - 1
    DET_, oDET_ = _DET
    oDET = oDET_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    _j = 0
    if _idiv(JOB, 100) != 0:
        _p1 = 0
        while True:
            if _p1 == 0:
                DET_[oDET+1] = complex(1.0, 0.0)
                DET_[oDET+2] = complex(0.0, 0.0)
                TEN = 10.0
                for I in range(1, N + 1):
                    DET_[oDET+1] = T_[oT+I+I*s1T]*DET_[oDET+1]
                    if CABS1(DET_[oDET+1]) == 0.0:
                        _p1 = 60
                        _j = 60
                        break
                    while True:
                        if not CABS1(DET_[oDET+1]) >= 1.0:
                            DET_[oDET+1] = complex(TEN, 0.0)*DET_[oDET+1]
                            DET_[oDET+2] = DET_[oDET+2] - complex(1.0, 0.0)
                            continue
                        break
                    while True:
                        if not CABS1(DET_[oDET+1]) < TEN:
                            DET_[oDET+1] = DET_[oDET+1]/complex(TEN, 0.0)
                            DET_[oDET+2] = DET_[oDET+2] + complex(1.0, 0.0)
                            continue
                        break
                if _j:
                    _j = 0; continue
                _p1 = 60
            if _p1 == 60:
                pass
            break
    if _imod(_idiv(JOB, 10), 10) == 0:
        return
    if _imod(JOB, 10) != 0:
        _p2 = 0
        while True:
            if _p2 == 0:
                _r3 = range(1, N + 1)
                for K in _r3:
                    INFO_[oINFO] = K
                    if CABS1(T_[oT+K+K*s1T]) == 0.0:
                        _p2 = 110
                        _j = 110
                        break
                    T_[oT+K+K*s1T] = complex(1.0, 0.0)/T_[oT+K+K*s1T]
                    TEMP = -T_[oT+K+K*s1T]
                    cscal(([K - 1], 0), ([TEMP], 0), (T_, oT+K*s1T+1), ([1], 0))
                    KP1 = K + 1
                    if not N < KP1:
                        for J in range(KP1, N + 1):
                            TEMP = T_[oT+K+J*s1T]
                            T_[oT+K+J*s1T] = complex(0.0, 0.0)
                            caxpy(([K], 0), ([TEMP], 0), (T_, oT+K*s1T+1), ([1], 0), (T_, oT+J*s1T+1), ([1], 0))
                else: K = _r3.start + len(_r3)*_r3.step
                if _j:
                    _j = 0; continue
                INFO_[oINFO] = 0
                _p2 = 110
            if _p2 == 110:
                pass
            break
    else:
        for KB in range(1, N + 1):
            K = N + 1 - KB
            INFO_[oINFO] = K
            if CABS1(T_[oT+K+K*s1T]) == 0.0:
                return
            T_[oT+K+K*s1T] = complex(1.0, 0.0)/T_[oT+K+K*s1T]
            TEMP = -T_[oT+K+K*s1T]
            if K != N:
                cscal(([N - K], 0), ([TEMP], 0), (T_, oT+K+K*s1T+1), ([1], 0))
            KM1 = K - 1
            if not KM1 < 1:
                for J in range(1, KM1 + 1):
                    TEMP = T_[oT+K+J*s1T]
                    T_[oT+K+J*s1T] = complex(0.0, 0.0)
                    caxpy(([N - K + 1], 0), ([TEMP], 0), (T_, oT+K+K*s1T), ([1], 0), (T_, oT+K+J*s1T), ([1], 0))
        INFO_[oINFO] = 0
    return
