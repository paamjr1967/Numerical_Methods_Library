from .d1mach import d1mach
from .dqagie import dqagie
from .dqawoe import dqawoe
from .dqelg import dqelg

P = 0.9
PI = 3.141592653589793

def dqawfe(_F, _A, _OMEGA, _INTEGR, _EPSABS, _LIMLST, _LIMIT, _MAXP1, _RESULT, _ABSERR, _NEVAL, _IER, _RSLST, _ERLST, _IERLST, _LST, _ALIST, _BLIST, _RLIST, _ELIST, _IORD, _NNLOG, _CHEBMO):
    """The routine calculates an approximation result to a given Fourier integral I = Integral of F(X)*W(X) over (A,INFINITY) where W(X)=COS(OMEGA*X) or W(X)=SIN(OMEGA*X), hopefully satisfying following claim for accuracy ABS(I-RESULT).LE.EPSABS."""
    A = _A[0][_A[1]]
    OMEGA = _OMEGA[0][_OMEGA[1]]
    INTEGR_, oINTEGR = _INTEGR
    EPSABS = _EPSABS[0][_EPSABS[1]]
    LIMLST = _LIMLST[0][_LIMLST[1]]
    LIMIT = _LIMIT[0][_LIMIT[1]]
    MAXP1 = _MAXP1[0][_MAXP1[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    IER_, oIER = _IER
    LST_, oLST = _LST
    ABSEPS_ = [0.0]
    RESEPS_ = [0.0]
    LAST_ = [0]
    MOMCOM_ = [0]
    NEV_ = [0]
    NRES_ = [0]
    NUMRL2_ = [0]
    CORREC = CYCLE = C1 = C2 = DL = DRL = EP = EPS = EPSA = ERRSUM = FACT = P1 = 0.0
    UFLOW = 0.0
    KTMIN = L = LL = 0
    RSLST_, oRSLST_ = _RSLST
    oRSLST = oRSLST_ - 1
    ERLST_, oERLST_ = _ERLST
    oERLST = oERLST_ - 1
    IERLST_, oIERLST_ = _IERLST
    oIERLST = oIERLST_ - 1
    ALIST_, oALIST_ = _ALIST
    oALIST = oALIST_ - 1
    BLIST_, oBLIST_ = _BLIST
    oBLIST = oBLIST_ - 1
    RLIST_, oRLIST_ = _RLIST
    oRLIST = oRLIST_ - 1
    ELIST_, oELIST_ = _ELIST
    oELIST = oELIST_ - 1
    IORD_, oIORD_ = _IORD
    oIORD = oIORD_ - 1
    NNLOG_, oNNLOG_ = _NNLOG
    oNNLOG = oNNLOG_ - 1
    CHEBMO_, oCHEBMO_ = _CHEBMO
    s1CHEBMO = MAXP1
    oCHEBMO = oCHEBMO_ - s1CHEBMO - 1
    PSUM = [0.0]*52
    RES3LA = [0.0, 0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            RESULT_[oRESULT] = 0.0
            ABSERR_[oABSERR] = 0.0
            NEVAL_[oNEVAL] = 0
            LST_[oLST] = 0
            IER_[oIER] = 0
            if INTEGR_[oINTEGR] != 1 and INTEGR_[oINTEGR] != 2 or EPSABS <= 0.0 or LIMLST < 3:
                IER_[oIER] = 6
            if IER_[oIER] == 6:
                return
            if OMEGA == 0.0:
                if INTEGR_[oINTEGR] == 1:
                    dqagie(_F, _A, ([1], 0), _EPSABS, ([0.0], 0), _LIMIT, _RESULT, _ABSERR, _NEVAL, _IER, _ALIST, _BLIST, _RLIST, _ELIST, _IORD, (LAST_, 0))
                RSLST_[oRSLST+1] = RESULT_[oRESULT]
                ERLST_[oERLST+1] = ABSERR_[oABSERR]
                IERLST_[oIERLST+1] = IER_[oIER]
                LST_[oLST] = 1
                return
            L = int(abs(OMEGA))
            DL = float(2*L + 1)
            CYCLE = DL*PI/abs(OMEGA)
            IER_[oIER] = 0
            KTMIN = 0
            NEVAL_[oNEVAL] = 0
            NUMRL2_[0] = 0
            NRES_[0] = 0
            C1 = A
            C2 = CYCLE + A
            P1 = 1.0 - P
            UFLOW = d1mach(([1], 0))
            EPS = EPSABS
            if EPSABS > UFLOW/P1:
                EPS = EPSABS*P1
            EP = EPS
            FACT = 1.0
            CORREC = 0.0
            ABSERR_[oABSERR] = 0.0
            ERRSUM = 0.0
            _r2 = range(1, LIMLST + 1)
            for LST_[oLST] in _r2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        EPSA = EPS*FACT
                        dqawoe(_F, ([C1], 0), ([C2], 0), _OMEGA, _INTEGR, ([EPSA], 0), ([0.0], 0), _LIMIT, _LST, _MAXP1, (RSLST_, oRSLST+LST_[oLST]), (ERLST_, oERLST+LST_[oLST]), (NEV_, 0), (IERLST_, oIERLST+LST_[oLST]), (LAST_, 0), _ALIST, _BLIST, _RLIST, _ELIST, _IORD, _NNLOG, (MOMCOM_, 0), _CHEBMO)
                        NEVAL_[oNEVAL] = NEVAL_[oNEVAL] + NEV_[0]
                        FACT = FACT*P
                        ERRSUM = ERRSUM + ERLST_[oERLST+LST_[oLST]]
                        DRL = 50.0*abs(RSLST_[oRSLST+LST_[oLST]])
                        if ERRSUM + DRL <= EPSABS and LST_[oLST] >= 6:
                            RESULT_[oRESULT] = PSUM[NUMRL2_[0]-1]
                            ABSERR_[oABSERR] = ERRSUM + DRL
                            return
                        CORREC = max(CORREC, ERLST_[oERLST+LST_[oLST]])
                        if IERLST_[oIERLST+LST_[oLST]] != 0:
                            EPS = max(EP, CORREC*P1)
                        if IERLST_[oIERLST+LST_[oLST]] != 0:
                            IER_[oIER] = 7
                        if IER_[oIER] == 7 and ERRSUM + DRL <= CORREC*10.0 and LST_[oLST] > 5:
                            RESULT_[oRESULT] = PSUM[NUMRL2_[0]-1]
                            ABSERR_[oABSERR] = ERRSUM + DRL
                            return
                        NUMRL2_[0] = NUMRL2_[0] + 1
                        if not LST_[oLST] > 1:
                            PSUM[0] = RSLST_[oRSLST+1]
                        else:
                            PSUM[NUMRL2_[0]-1] = PSUM[LL-1] + RSLST_[oRSLST+LST_[oLST]]
                            if LST_[oLST] == 2:
                                _p3 = 40
                                continue
                            if LST_[oLST] == LIMLST:
                                IER_[oIER] = 1
                            dqelg((NUMRL2_, 0), (PSUM, 0), (RESEPS_, 0), (ABSEPS_, 0), (RES3LA, 0), (NRES_, 0))
                            KTMIN = KTMIN + 1
                            if KTMIN >= 15 and ABSERR_[oABSERR] <= 0.001*(ERRSUM + DRL):
                                IER_[oIER] = 4
                            if not (ABSEPS_[0] > ABSERR_[oABSERR] and LST_[oLST] != 3):
                                ABSERR_[oABSERR] = ABSEPS_[0]
                                RESULT_[oRESULT] = RESEPS_[0]
                                KTMIN = 0
                                if ABSERR_[oABSERR] + 10.0*CORREC <= EPSABS or ABSERR_[oABSERR] <= EPSABS and 10.0*CORREC >= EPSABS:
                                    _p1 = 60
                                    _j = 60
                                    break
                            if IER_[oIER] != 0 and IER_[oIER] != 7:
                                _p1 = 60
                                _j = 60
                                break
                        _p3 = 40
                    if _p3 == 40:
                        LL = NUMRL2_[0]
                        C1 = C2
                        C2 = C2 + CYCLE
                    break
                if _j: break
            else: LST_[oLST] = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            _p1 = 60
        if _p1 == 60:
            ABSERR_[oABSERR] = ABSERR_[oABSERR] + 10.0*CORREC
            if IER_[oIER] == 0:
                return
            if not (RESULT_[oRESULT] != 0.0 and PSUM[NUMRL2_[0]-1] != 0.0):
                if ABSERR_[oABSERR] > ERRSUM:
                    RESULT_[oRESULT] = PSUM[NUMRL2_[0]-1]
                    ABSERR_[oABSERR] = ERRSUM + DRL
                    return
                if PSUM[NUMRL2_[0]-1] == 0.0:
                    return
            if ABSERR_[oABSERR]/abs(RESULT_[oRESULT]) > (ERRSUM + DRL)/abs(PSUM[NUMRL2_[0]-1]):
                RESULT_[oRESULT] = PSUM[NUMRL2_[0]-1]
                ABSERR_[oABSERR] = ERRSUM + DRL
                return
            if IER_[oIER] >= 1 and IER_[oIER] != 7:
                ABSERR_[oABSERR] = ABSERR_[oABSERR] + DRL
            return
        break
