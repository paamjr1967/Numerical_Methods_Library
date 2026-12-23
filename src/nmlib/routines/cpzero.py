from .._rt import _pow, cos, sin
from .cpevl import cpevl

def cpzero(_IN, _A, _R, _T, _IFLG, _S):
    """Find the zeros of a polynomial with complex coefficients."""
    IN = _IN[0][_IN[1]]
    IFLG_, oIFLG = _IFLG
    PN_ = [complex(0.0, 0.0)]
    TEMP_ = [complex(0.0, 0.0)]
    N = N1 = IMAX = I = NR = NMAX = NIT = J = 0
    X = U = V = 0.0
    A_, oA_ = _A
    oA = oA_ - 1
    R_, oR_ = _R
    oR = oR_ - 1
    T_, oT_ = _T
    oT = oT_ - 1
    S_, oS_ = _S
    oS = oS_ - 1
    if IN <= 0 or abs(A_[oA+1]) == 0.0:
        IFLG_[oIFLG] = 1
        return
    N = IN
    N1 = N + 1
    if IFLG_[oIFLG] == 0:
        while True:
            N1 = N + 1
            if not N > 1:
                R_[oR+1] = -(A_[oA+2]/A_[oA+1])
                S_[oS+1] = 0.0
                return
            if abs(A_[oA+N1]) == 0.0:
                R_[oR+N] = complex(0.0)
                S_[oS+N] = 0.0
                N = N - 1
                continue
            break
        TEMP_[0] = -(A_[oA+2]/(A_[oA+1]*N))
        cpevl(([N], 0), ([N], 0), _A, (TEMP_, 0), _T, _T, ([False], 0))
        IMAX = N + 2
        T_[oT+N1] = complex(abs(T_[oT+N1]))
        for I in range(2, N1 + 1):
            T_[oT+N + I] = complex(-abs(T_[oT+N + 2 - I]))
            if T_[oT+N + I].real < T_[oT+IMAX].real:
                IMAX = N + I
        X = _pow(-(T_[oT+IMAX].real/T_[oT+N1].real), 1.0/(IMAX - N1))
        while True:
            X = 2.0*X
            cpevl(([N], 0), ([0], 0), (T_, oT+N1), ([complex(X, 0.0)], 0), (PN_, 0), (PN_, 0), ([False], 0))
            if PN_[0].real < 0.0:
                continue
            break
        U = 0.5*X
        V = X
        while True:
            X = 0.5*(U + V)
            cpevl(([N], 0), ([0], 0), (T_, oT+N1), ([complex(X, 0.0)], 0), (PN_, 0), (PN_, 0), ([False], 0))
            if PN_[0].real > 0.0:
                V = X
            if PN_[0].real <= 0.0:
                U = X
            if V - U > 0.001*(1.0 + V):
                continue
            break
        for I in range(1, N + 1):
            U = 3.14159265/N*(2*I - 1.5)
            R_[oR+I] = max(X, 0.001*abs(TEMP_[0]))*complex(cos(U), sin(U)) + TEMP_[0]
    NR = 0
    NMAX = 25*N
    for NIT in range(1, NMAX + 1):
        for I in range(1, N + 1):
            if not (NIT != 1 and abs(T_[oT+I]) == 0.0):
                cpevl(([N], 0), ([0], 0), _A, (R_, oR+I), (PN_, 0), (TEMP_, 0), ([True], 0))
                if not abs(PN_[0].real) + abs(PN_[0].imag) > TEMP_[0].real + TEMP_[0].imag:
                    T_[oT+I] = complex(0.0)
                    NR = NR + 1
                    continue
                TEMP_[0] = A_[oA+1]
                for J in range(1, N + 1):
                    if J != I:
                        TEMP_[0] = TEMP_[0]*(R_[oR+I] - R_[oR+J])
                T_[oT+I] = PN_[0]/TEMP_[0]
        for I in range(1, N + 1):
            R_[oR+I] = R_[oR+I] - T_[oT+I]
        if NR == N:
            _r1 = range(1, N + 1)
            for NR in _r1:
                cpevl(([N], 0), ([N], 0), _A, (R_, oR+NR), _T, (T_, oT+N+2), ([True], 0))
                X = abs(complex(abs(T_[oT+1].real), abs(T_[oT+1].imag)) + T_[oT+N+2])
                S_[oS+NR] = 0.0
                for I in range(1, N + 1):
                    X = X*float(N1 - I)/I
                    TEMP_[0] = complex(max(abs(T_[oT+I+1].real) - T_[oT+N1 + I].real, 0.0), max(abs(T_[oT+I+1].imag) - T_[oT+N1 + I].imag, 0.0))
                    S_[oS+NR] = max(S_[oS+NR], _pow(abs(TEMP_[0])/X, 1.0/I))
                S_[oS+NR] = 1.0/S_[oS+NR]
            else: NR = _r1.start + len(_r1)*_r1.step
            return
    IFLG_[oIFLG] = 2
    return
