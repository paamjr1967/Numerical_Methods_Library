from .._rt import _pow
from .i1mach import i1mach

D1_ = [0.0]

def cpevl(_N, _M, _A, _Z, _C, _B, _KBD):
    """Subsidiary to CPZERO"""
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    Z = _Z[0][_Z[1]]
    KBD = _KBD[0][_KBD[1]]
    CI = CIM1 = BI = BIM1 = T = Q = complex(0.0, 0.0)
    NP1 = J = MINI = I = 0
    R = S = 0.0
    A_, oA_ = _A
    oA = oA_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    def ZA(Q_f): return complex(abs(Q_f.real), abs(Q_f.imag))
    if D1_[0] == 0.0:
        D1_[0] = _pow(float(i1mach(([10], 0))), 1 - i1mach(([11], 0)))
    NP1 = N + 1
    for J in range(1, NP1 + 1):
        CI = complex(0.0)
        CIM1 = A_[oA+J]
        BI = complex(0.0)
        BIM1 = complex(0.0)
        MINI = min(M + 1, N + 2 - J)
        for I in range(1, MINI + 1):
            if J != 1:
                CI = C_[oC+I]
            if I != 1:
                CIM1 = C_[oC+I-1]
            C_[oC+I] = CIM1 + Z*CI
            if KBD:
                if J != 1:
                    BI = B_[oB+I]
                if I != 1:
                    BIM1 = B_[oB+I-1]
                T = BI + (3.0*D1_[0] + 4.0*D1_[0]*D1_[0])*ZA(CI)
                R = (ZA(Z)*complex(T.real, -T.imag)).real
                S = (ZA(Z)*T).imag
                B_[oB+I] = (1.0 + 8.0*D1_[0])*(BIM1 + D1_[0]*ZA(CIM1) + complex(R, S))
                if J == 1:
                    B_[oB+I] = complex(0.0)
    return
