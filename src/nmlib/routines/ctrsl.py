from .._rt import _idiv, _imod
from .caxpy import caxpy
from .cdotc import cdotc

def ctrsl(_T, _LDT, _N, _B, _JOB, _INFO):
    """Solve a system of the form  T*X=B or CTRANS(T)*X=B, where T is a triangular matrix.  Here CTRANS(T) is the conjugate transpose."""
    LDT = _LDT[0][_LDT[1]]
    N = _N[0][_N[1]]
    JOB = _JOB[0][_JOB[1]]
    INFO_, oINFO = _INFO
    TEMP = ZDUM = complex(0.0, 0.0)
    CASE = J = JJ = 0
    T_, oT_ = _T
    s1T = LDT
    oT = oT_ - s1T - 1
    B_, oB_ = _B
    oB = oB_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    _p1 = 0
    while True:
        if _p1 == 0:
            _r2 = range(1, N + 1)
            for INFO_[oINFO] in _r2:
                if CABS1(T_[oT+INFO_[oINFO]+INFO_[oINFO]*s1T]) == 0.0:
                    return
            else: INFO_[oINFO] = _r2.start + len(_r2)*_r2.step
            INFO_[oINFO] = 0
            CASE = 1
            if _imod(JOB, 10) != 0:
                CASE = 2
            if _idiv(_imod(JOB, 100), 10) != 0:
                CASE = CASE + 2
            _t3 = CASE
            if _t3 == 1:
                _p1 = 20
                continue
            if _t3 == 2:
                _p1 = 50
                continue
            if _t3 == 3:
                _p1 = 80
                continue
            if _t3 == 4:
                _p1 = 110
                continue
            _p1 = 20
        if _p1 == 20:
            B_[oB+1] = B_[oB+1]/T_[oT+s1T+1]
            if N < 2:
                return
            _r4 = range(2, N + 1)
            for J in _r4:
                TEMP = -B_[oB+J-1]
                caxpy(([N - J + 1], 0), ([TEMP], 0), (T_, oT+J+(J - 1)*s1T), ([1], 0), (B_, oB+J), ([1], 0))
                B_[oB+J] = B_[oB+J]/T_[oT+J+J*s1T]
            else: J = _r4.start + len(_r4)*_r4.step
            return
        if _p1 == 50:
            B_[oB+N] = B_[oB+N]/T_[oT+N+N*s1T]
            if N < 2:
                return
            for JJ in range(2, N + 1):
                J = N - JJ + 1
                TEMP = -B_[oB+J+1]
                caxpy(([J], 0), ([TEMP], 0), (T_, oT+(J + 1)*s1T+1), ([1], 0), (B_, oB+1), ([1], 0))
                B_[oB+J] = B_[oB+J]/T_[oT+J+J*s1T]
            return
        if _p1 == 80:
            B_[oB+N] = B_[oB+N]/T_[oT+N+N*s1T].conjugate()
            if N < 2:
                return
            for JJ in range(2, N + 1):
                J = N - JJ + 1
                B_[oB+J] = B_[oB+J] - cdotc(([JJ - 1], 0), (T_, oT+J+J*s1T+1), ([1], 0), (B_, oB+J+1), ([1], 0))
                B_[oB+J] = B_[oB+J]/T_[oT+J+J*s1T].conjugate()
            return
        if _p1 == 110:
            B_[oB+1] = B_[oB+1]/T_[oT+s1T+1].conjugate()
            if not N < 2:
                _r5 = range(2, N + 1)
                for J in _r5:
                    B_[oB+J] = B_[oB+J] - cdotc(([J - 1], 0), (T_, oT+J*s1T+1), ([1], 0), (B_, oB+1), ([1], 0))
                    B_[oB+J] = B_[oB+J]/T_[oT+J+J*s1T].conjugate()
                else: J = _r5.start + len(_r5)*_r5.step
            return
        break
