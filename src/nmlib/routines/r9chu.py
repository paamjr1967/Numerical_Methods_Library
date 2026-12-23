from .._rt import sqrt
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
EPS_ = [0.0]
SQEPS_ = [0.0]

def r9chu(_A, _B, _Z):
    """Evaluate for large Z  Z**A * U(A,B,Z) where U is the logarithmic confluent hypergeometric function."""
    R9CHU = 0.0
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    Z = _Z[0][_Z[1]]
    BP = AB = CT2 = SAB = CT3 = ANBN = CT1 = X2I1 = C2 = D1Z = G1 = G2 = 0.0
    G3 = 0.0
    I = J = 0
    AA = [0.0, 0.0, 0.0, 0.0]
    BB = [0.0, 0.0, 0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                EPS_[0] = 4.0*r1mach(([4], 0))
                SQEPS_[0] = sqrt(r1mach(([4], 0)))
            FIRST_[0] = False
            BP = 1.0 + A - B
            AB = A*BP
            CT2 = 2.0*(Z - AB)
            SAB = A + BP
            BB[0] = 1.0
            AA[0] = 1.0
            CT3 = SAB + 1.0 + AB
            BB[1] = 1.0 + 2.0*Z/CT3
            AA[1] = 1.0 + CT2/CT3
            ANBN = CT3 + SAB + 3.0
            CT1 = 1.0 + 2.0*Z/ANBN
            BB[2] = 1.0 + 6.0*CT1*Z/CT3
            AA[2] = 1.0 + 6.0*AB/ANBN + 3.0*CT1*CT2/CT3
            for I in range(4, 301):
                X2I1 = float(2*I - 3)
                CT1 = X2I1/(X2I1 - 2.0)
                ANBN = ANBN + X2I1 + SAB
                CT2 = (X2I1 - 1.0)/ANBN
                C2 = X2I1*CT2 - 1.0
                D1Z = X2I1*2.0*Z/ANBN
                CT3 = SAB*CT2
                G1 = D1Z + CT1*(C2 + CT3)
                G2 = D1Z - C2
                G3 = CT1*(1.0 - CT3 - 2.0*CT2)
                BB[3] = G1*BB[2] + G2*BB[1] + G3*BB[0]
                AA[3] = G1*AA[2] + G2*AA[1] + G3*AA[0]
                if abs(AA[3]*BB[0] - AA[0]*BB[3]) < EPS_[0]*abs(BB[3]*BB[0]):
                    _p1 = 40
                    _j = 40
                    break
                for J in range(1, 4):
                    BB[J-1] = BB[J]
                    AA[J-1] = AA[J]
            if _j:
                _j = 0; continue
            xermsg((['SLATEC'], 0), (['R9CHU'], 0), (['NO CONVERGENCE IN 300 TERMS'], 0), ([1], 0), ([2], 0))
            _p1 = 40
        if _p1 == 40:
            R9CHU = AA[3]/BB[3]
            if R9CHU < SQEPS_[0] or R9CHU > 1.0/SQEPS_[0]:
                xermsg((['SLATEC'], 0), (['R9CHU'], 0), (['ANSWER LESS THAN HALF PRECISION'], 0), ([2], 0), ([1], 0))
            return R9CHU
        break
    return R9CHU
