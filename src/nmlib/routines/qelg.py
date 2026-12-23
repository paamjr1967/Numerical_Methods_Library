from .._rt import _idiv
from .r1mach import r1mach

def qelg(_N, _EPSTAB, _RESULT, _ABSERR, _RES3LA, _NRES):
    """The routine determines the limit of a given sequence of approximations, by means of the Epsilon algorithm of P. Wynn. An estimate of the absolute error is also given. The condensed Epsilon table is computed. Only those elements needed for the computation of the next diagonal are preserved."""
    N_, oN = _N
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NRES_, oNRES = _NRES
    DELTA1 = DELTA2 = DELTA3 = EPMACH = EPSINF = ERROR = ERR1 = ERR2 = ERR3 = E0 = E1 = E1ABS = 0.0
    E2 = E3 = OFLOW = RES = SS = TOL1 = TOL2 = TOL3 = 0.0
    I = IB = IB2 = IE = INDX = K1 = K2 = K3 = LIMEXP = NEWELM = NUM = 0
    EPSTAB_, oEPSTAB_ = _EPSTAB
    oEPSTAB = oEPSTAB_ - 1
    RES3LA_, oRES3LA_ = _RES3LA
    oRES3LA = oRES3LA_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            EPMACH = r1mach(([4], 0))
            OFLOW = r1mach(([2], 0))
            NRES_[oNRES] = NRES_[oNRES] + 1
            ABSERR_[oABSERR] = OFLOW
            RESULT_[oRESULT] = EPSTAB_[oEPSTAB+N_[oN]]
            if N_[oN] < 3:
                ABSERR_[oABSERR] = max(ABSERR_[oABSERR], 5.0*EPMACH*abs(RESULT_[oRESULT]))
                return
            LIMEXP = 50
            EPSTAB_[oEPSTAB+N_[oN]+2] = EPSTAB_[oEPSTAB+N_[oN]]
            NEWELM = _idiv(N_[oN] - 1, 2)
            EPSTAB_[oEPSTAB+N_[oN]] = OFLOW
            NUM = N_[oN]
            K1 = N_[oN]
            for I in range(1, NEWELM + 1):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        K2 = K1 - 1
                        K3 = K1 - 2
                        RES = EPSTAB_[oEPSTAB+K1+2]
                        E0 = EPSTAB_[oEPSTAB+K3]
                        E1 = EPSTAB_[oEPSTAB+K2]
                        E2 = RES
                        E1ABS = abs(E1)
                        DELTA2 = E2 - E1
                        ERR2 = abs(DELTA2)
                        TOL2 = max(abs(E2), E1ABS)*EPMACH
                        DELTA3 = E1 - E0
                        ERR3 = abs(DELTA3)
                        TOL3 = max(E1ABS, abs(E0))*EPMACH
                        if not (ERR2 > TOL2 or ERR3 > TOL3):
                            RESULT_[oRESULT] = RES
                            ABSERR_[oABSERR] = ERR2 + ERR3
                            ABSERR_[oABSERR] = max(ABSERR_[oABSERR], 5.0*EPMACH*abs(RESULT_[oRESULT]))
                            return
                        E3 = EPSTAB_[oEPSTAB+K1]
                        EPSTAB_[oEPSTAB+K1] = E1
                        DELTA1 = E1 - E3
                        ERR1 = abs(DELTA1)
                        TOL1 = max(E1ABS, abs(E3))*EPMACH
                        if not (ERR1 <= TOL1 or ERR2 <= TOL2 or ERR3 <= TOL3):
                            SS = 1.0/DELTA1 + 1.0/DELTA2 - 1.0/DELTA3
                            EPSINF = abs(SS*E1)
                            if EPSINF > 0.0001:
                                _p2 = 30
                                continue
                        N_[oN] = I + I - 1
                        _p1 = 50
                        _j = 50
                        break
                    if _p2 == 30:
                        RES = E1 + 1.0/SS
                        EPSTAB_[oEPSTAB+K1] = RES
                        K1 = K1 - 2
                        ERROR = ERR2 + abs(RES - E2) + ERR3
                        if not ERROR > ABSERR_[oABSERR]:
                            ABSERR_[oABSERR] = ERROR
                            RESULT_[oRESULT] = RES
                    break
                if _j: break
            if _j:
                _j = 0; continue
            _p1 = 50
        if _p1 == 50:
            if N_[oN] == LIMEXP:
                N_[oN] = 2*_idiv(LIMEXP, 2) - 1
            IB = 1
            if _idiv(NUM, 2)*2 == NUM:
                IB = 2
            IE = NEWELM + 1
            for I in range(1, IE + 1):
                IB2 = IB + 2
                EPSTAB_[oEPSTAB+IB] = EPSTAB_[oEPSTAB+IB2]
                IB = IB2
            if NUM != N_[oN]:
                INDX = NUM - N_[oN] + 1
                for I in range(1, N_[oN] + 1):
                    EPSTAB_[oEPSTAB+I] = EPSTAB_[oEPSTAB+INDX]
                    INDX = INDX + 1
            if NRES_[oNRES] >= 4:
                ABSERR_[oABSERR] = abs(RESULT_[oRESULT] - RES3LA_[oRES3LA+3]) + abs(RESULT_[oRESULT] - RES3LA_[oRES3LA+2]) + abs(RESULT_[oRESULT] - RES3LA_[oRES3LA+1])
                RES3LA_[oRES3LA+1] = RES3LA_[oRES3LA+2]
                RES3LA_[oRES3LA+2] = RES3LA_[oRES3LA+3]
                RES3LA_[oRES3LA+3] = RESULT_[oRESULT]
                ABSERR_[oABSERR] = max(ABSERR_[oABSERR], 5.0*EPMACH*abs(RESULT_[oRESULT]))
                return
            RES3LA_[oRES3LA+NRES_[oNRES]] = RESULT_[oRESULT]
            ABSERR_[oABSERR] = OFLOW
            ABSERR_[oABSERR] = max(ABSERR_[oABSERR], 5.0*EPMACH*abs(RESULT_[oRESULT]))
            return
        break
