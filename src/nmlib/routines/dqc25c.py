from .._rt import _idiv, log
from .dqcheb import dqcheb
from .dqk15w import dqk15w
from .dqwgtc import dqwgtc

X = [0.9914448613738104, 0.9659258262890683, 0.9238795325112868, 0.8660254037844386, 0.7933533402912352, 
    0.7071067811865475, 0.6087614290087205, 0.5, 0.3826834323650898, 0.2588190451025208, 0.1305261922200516]

def dqc25c(_F, _A, _B, _C, _RESULT, _ABSERR, _KRUL, _NEVAL):
    """To compute I = Integral of F*W over (A,B) with error estimate, where W(X) = 1/(X-C)"""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    C_, oC = _C
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    KRUL_, oKRUL = _KRUL
    NEVAL_, oNEVAL = _NEVAL
    CENTR_ = [0.0]
    P2_ = [0.0]
    P3_ = [0.0]
    P4_ = [0.0]
    RESABS_ = [0.0]
    RESASC_ = [0.0]
    KP_ = [0]
    AK22 = AMOM0 = AMOM1 = AMOM2 = CC = HLGTH = RES12 = RES24 = U = 0.0
    I = ISYM = K = 0
    CHEB12 = [0.0]*13
    CHEB24 = [0.0]*25
    FVAL = [0.0]*25
    CC = (2.0*C_[oC] - B - A)/(B - A)
    if abs(CC) < 1.1:
        HLGTH = 0.5*(B - A)
        CENTR_[0] = 0.5*(B + A)
        NEVAL_[oNEVAL] = 25
        FVAL[0] = 0.5*_F(([HLGTH + CENTR_[0]], 0))
        FVAL[12] = _F((CENTR_, 0))
        FVAL[24] = 0.5*_F(([CENTR_[0] - HLGTH], 0))
        for I in range(2, 13):
            U = HLGTH*X[I-2]
            ISYM = 26 - I
            FVAL[I-1] = _F(([U + CENTR_[0]], 0))
            FVAL[ISYM-1] = _F(([CENTR_[0] - U], 0))
        dqcheb((X, 0), (FVAL, 0), (CHEB12, 0), (CHEB24, 0))
        AMOM0 = log(abs((1.0 - CC)/(1.0 + CC)))
        AMOM1 = 2.0 + CC*AMOM0
        RES12 = CHEB12[0]*AMOM0 + CHEB12[1]*AMOM1
        RES24 = CHEB24[0]*AMOM0 + CHEB24[1]*AMOM1
        for K in range(3, 14):
            AMOM2 = 2.0*CC*AMOM1 - AMOM0
            AK22 = float((K - 2)*(K - 2))
            if _idiv(K, 2)*2 == K:
                AMOM2 = AMOM2 - 4.0/(AK22 - 1.0)
            RES12 = RES12 + CHEB12[K-1]*AMOM2
            RES24 = RES24 + CHEB24[K-1]*AMOM2
            AMOM0 = AMOM1
            AMOM1 = AMOM2
        for K in range(14, 26):
            AMOM2 = 2.0*CC*AMOM1 - AMOM0
            AK22 = float((K - 2)*(K - 2))
            if _idiv(K, 2)*2 == K:
                AMOM2 = AMOM2 - 4.0/(AK22 - 1.0)
            RES24 = RES24 + CHEB24[K-1]*AMOM2
            AMOM0 = AMOM1
            AMOM1 = AMOM2
        RESULT_[oRESULT] = RES24
        ABSERR_[oABSERR] = abs(RES24 - RES12)
        return
    KRUL_[oKRUL] = KRUL_[oKRUL] - 1
    dqk15w(_F, dqwgtc, _C, (P2_, 0), (P3_, 0), (P4_, 0), (KP_, 0), _A, _B, _RESULT, _ABSERR, (RESABS_, 0), (RESASC_, 0))
    NEVAL_[oNEVAL] = 15
    if RESASC_[0] == ABSERR_[oABSERR]:
        KRUL_[oKRUL] = KRUL_[oKRUL] + 1
    return
