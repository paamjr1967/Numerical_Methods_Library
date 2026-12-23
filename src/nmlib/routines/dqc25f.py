from .._rt import cos, sin
from .d1mach import d1mach
from .dgtsl import dgtsl
from .dqcheb import dqcheb
from .dqk15w import dqk15w
from .dqwgtf import dqwgtf

X = [0.9914448613738104, 0.9659258262890683, 0.9238795325112868, 0.8660254037844386, 0.7933533402912352, 
    0.7071067811865475, 0.6087614290087205, 0.5, 0.3826834323650898, 0.2588190451025208, 0.1305261922200516]

def dqc25f(_F, _A, _B, _OMEGA, _INTEGR, _NRMOM, _MAXP1, _KSAVE, _RESULT, _ABSERR, _NEVAL, _RESABS, _RESASC, _MOMCOM, _CHEBMO):
    """To compute the integral I=Integral of F(X) over (A,B) Where W(X) = COS(OMEGA*X) or W(X)=SIN(OMEGA*X) and to compute J = Integral of ABS(F) over (A,B). For small value of OMEGA or small intervals (A,B) the 15-point GAUSS-KRONRO Rule is used. Otherwise a generalized CLENSHAW-CURTIS method is used."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    OMEGA_, oOMEGA = _OMEGA
    INTEGR_, oINTEGR = _INTEGR
    NRMOM = _NRMOM[0][_NRMOM[1]]
    MAXP1 = _MAXP1[0][_MAXP1[1]]
    KSAVE = _KSAVE[0][_KSAVE[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    RESABS_, oRESABS = _RESABS
    RESASC_, oRESASC = _RESASC
    MOMCOM_, oMOMCOM = _MOMCOM
    CENTR_ = [0.0]
    P2_ = [0.0]
    P3_ = [0.0]
    P4_ = [0.0]
    IERS_ = [0]
    AC = AN = AN2 = AS = ASAP = ASS = CONC = CONS = COSPAR = ESTC = ESTS = HLGTH = 0.0
    OFLOW = PARINT = PAR2 = PAR22 = RESC12 = RESC24 = RESS12 = RESS24 = SINPAR = 0.0
    I = ISYM = J = K = M = NOEQU = NOEQ1 = 0
    CHEBMO_, oCHEBMO_ = _CHEBMO
    s1CHEBMO = MAXP1
    oCHEBMO = oCHEBMO_ - s1CHEBMO - 1
    CHEB12 = [0.0]*13
    CHEB24 = [0.0]*25
    D = [0.0]*25
    D1 = [0.0]*25
    D2 = [0.0]*25
    FVAL = [0.0]*25
    V = [0.0]*28
    OFLOW = d1mach(([2], 0))
    CENTR_[0] = 0.5*(B + A)
    HLGTH = 0.5*(B - A)
    PARINT = OMEGA_[oOMEGA]*HLGTH
    if not abs(PARINT) > 2.0:
        dqk15w(_F, dqwgtf, _OMEGA, (P2_, 0), (P3_, 0), (P4_, 0), _INTEGR, _A, _B, _RESULT, _ABSERR, _RESABS, _RESASC)
        NEVAL_[oNEVAL] = 15
        return
    CONC = HLGTH*cos(CENTR_[0]*OMEGA_[oOMEGA])
    CONS = HLGTH*sin(CENTR_[0]*OMEGA_[oOMEGA])
    RESASC_[oRESASC] = OFLOW
    NEVAL_[oNEVAL] = 25
    if not (NRMOM < MOMCOM_[oMOMCOM] or KSAVE == 1):
        M = MOMCOM_[oMOMCOM] + 1
        PAR2 = PARINT*PARINT
        PAR22 = PAR2 + 2.0
        SINPAR = sin(PARINT)
        COSPAR = cos(PARINT)
        V[0] = 2.0*SINPAR/PARINT
        V[1] = (8.0*COSPAR + (PAR2 + PAR2 - 8.0)*SINPAR/PARINT)/PAR2
        V[2] = (32.0*(PAR2 - 12.0)*COSPAR + 2.0*((PAR2 - 80.0)*PAR2 + 192.0)*SINPAR/PARINT)/(PAR2*PAR2)
        AC = 8.0*COSPAR
        AS = 24.0*PARINT*SINPAR
        if not abs(PARINT) > 24.0:
            NOEQU = 25
            NOEQ1 = NOEQU - 1
            AN = 6.0
            _r1 = range(1, NOEQ1 + 1)
            for K in _r1:
                AN2 = AN*AN
                D[K-1] = -(2.0*(AN2 - 4.0)*(PAR22 - AN2 - AN2))
                D2[K-1] = (AN - 1.0)*(AN - 2.0)*PAR2
                D1[K] = (AN + 3.0)*(AN + 4.0)*PAR2
                V[K+2] = AS - (AN2 - 4.0)*AC
                AN = AN + 2.0
            else: K = _r1.start + len(_r1)*_r1.step
            AN2 = AN*AN
            D[NOEQU-1] = -(2.0*(AN2 - 4.0)*(PAR22 - AN2 - AN2))
            V[NOEQU+2] = AS - (AN2 - 4.0)*AC
            V[3] = V[3] - 56.0*PAR2*V[2]
            ASS = PARINT*SINPAR
            ASAP = (((((210.0*PAR2 - 1.0)*COSPAR - (105.0*PAR2 - 63.0)*ASS)/AN2 - (1.0 - 15.0*PAR2)*COSPAR + 15.0*ASS)/AN2 - COSPAR + 3.0*ASS)/AN2 - COSPAR)/AN2
            V[NOEQU+2] = V[NOEQU+2] - 2.0*ASAP*PAR2*(AN - 1.0)*(AN - 2.0)
            dgtsl(([NOEQU], 0), (D1, 0), (D, 0), (D2, 0), (V, 3), (IERS_, 0))
        else:
            AN = 4.0
            for I in range(4, 14):
                AN2 = AN*AN
                V[I-1] = ((AN2 - 4.0)*(2.0*(PAR22 - AN2 - AN2)*V[I-2] - AC) + AS - PAR2*(AN + 1.0)*(AN + 2.0)*V[I-3])/(PAR2*(AN - 1.0)*(AN - 2.0))
                AN = AN + 2.0
        for J in range(1, 14):
            CHEBMO_[oCHEBMO+M+(2*J - 1)*s1CHEBMO] = V[J-1]
        V[0] = 2.0*(SINPAR - PARINT*COSPAR)/PAR2
        V[1] = (18.0 - 48.0/PAR2)*SINPAR/PAR2 + (-2.0 + 48.0/PAR2)*COSPAR/PARINT
        AC = -(24.0*PARINT*COSPAR)
        AS = -(8.0*SINPAR)
        if not abs(PARINT) > 24.0:
            AN = 5.0
            _r2 = range(1, NOEQ1 + 1)
            for K in _r2:
                AN2 = AN*AN
                D[K-1] = -(2.0*(AN2 - 4.0)*(PAR22 - AN2 - AN2))
                D2[K-1] = (AN - 1.0)*(AN - 2.0)*PAR2
                D1[K] = (AN + 3.0)*(AN + 4.0)*PAR2
                V[K+1] = AC + (AN2 - 4.0)*AS
                AN = AN + 2.0
            else: K = _r2.start + len(_r2)*_r2.step
            AN2 = AN*AN
            D[NOEQU-1] = -(2.0*(AN2 - 4.0)*(PAR22 - AN2 - AN2))
            V[NOEQU+1] = AC + (AN2 - 4.0)*AS
            V[2] = V[2] - 42.0*PAR2*V[1]
            ASS = PARINT*COSPAR
            ASAP = (((((105.0*PAR2 - 63.0)*ASS + (210.0*PAR2 - 1.0)*SINPAR)/AN2 + (15.0*PAR2 - 1.0)*SINPAR - 15.0*ASS)/AN2 - 3.0*ASS - SINPAR)/AN2 - SINPAR)/AN2
            V[NOEQU+1] = V[NOEQU+1] - 2.0*ASAP*PAR2*(AN - 1.0)*(AN - 2.0)
            dgtsl(([NOEQU], 0), (D1, 0), (D, 0), (D2, 0), (V, 2), (IERS_, 0))
        else:
            AN = 3.0
            for I in range(3, 13):
                AN2 = AN*AN
                V[I-1] = ((AN2 - 4.0)*(2.0*(PAR22 - AN2 - AN2)*V[I-2] + AS) + AC - PAR2*(AN + 1.0)*(AN + 2.0)*V[I-3])/(PAR2*(AN - 1.0)*(AN - 2.0))
                AN = AN + 2.0
        for J in range(1, 13):
            CHEBMO_[oCHEBMO+M+(2*J)*s1CHEBMO] = V[J-1]
    if NRMOM < MOMCOM_[oMOMCOM]:
        M = NRMOM + 1
    if MOMCOM_[oMOMCOM] < MAXP1 - 1 and NRMOM >= MOMCOM_[oMOMCOM]:
        MOMCOM_[oMOMCOM] = MOMCOM_[oMOMCOM] + 1
    FVAL[0] = 0.5*_F(([CENTR_[0] + HLGTH], 0))
    FVAL[12] = _F((CENTR_, 0))
    FVAL[24] = 0.5*_F(([CENTR_[0] - HLGTH], 0))
    for I in range(2, 13):
        ISYM = 26 - I
        FVAL[I-1] = _F(([HLGTH*X[I-2] + CENTR_[0]], 0))
        FVAL[ISYM-1] = _F(([CENTR_[0] - HLGTH*X[I-2]], 0))
    dqcheb((X, 0), (FVAL, 0), (CHEB12, 0), (CHEB24, 0))
    RESC12 = CHEB12[12]*CHEBMO_[oCHEBMO+M+13*s1CHEBMO]
    RESS12 = 0.0
    K = 11
    for J in range(1, 7):
        RESC12 = RESC12 + CHEB12[K-1]*CHEBMO_[oCHEBMO+M+K*s1CHEBMO]
        RESS12 = RESS12 + CHEB12[K]*CHEBMO_[oCHEBMO+M+(K + 1)*s1CHEBMO]
        K = K - 2
    RESC24 = CHEB24[24]*CHEBMO_[oCHEBMO+M+25*s1CHEBMO]
    RESS24 = 0.0
    RESABS_[oRESABS] = abs(CHEB24[24])
    K = 23
    for J in range(1, 13):
        RESC24 = RESC24 + CHEB24[K-1]*CHEBMO_[oCHEBMO+M+K*s1CHEBMO]
        RESS24 = RESS24 + CHEB24[K]*CHEBMO_[oCHEBMO+M+(K + 1)*s1CHEBMO]
        RESABS_[oRESABS] = abs(CHEB24[K-1]) + abs(CHEB24[K])
        K = K - 2
    ESTC = abs(RESC24 - RESC12)
    ESTS = abs(RESS24 - RESS12)
    RESABS_[oRESABS] = RESABS_[oRESABS]*abs(HLGTH)
    if INTEGR_[oINTEGR] == 2:
        RESULT_[oRESULT] = CONC*RESS24 + CONS*RESC24
        ABSERR_[oABSERR] = abs(CONC*ESTS) + abs(CONS*ESTC)
        return
    RESULT_[oRESULT] = CONC*RESC24 - CONS*RESS24
    ABSERR_[oABSERR] = abs(CONC*ESTC) + abs(CONS*ESTS)
    return
