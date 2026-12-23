from .._rt import _pow, sqrt
from .cdcor import cdcor
from .cdcst import cdcst
from .cdntl import cdntl
from .cdpsc import cdpsc
from .cdpst import cdpst
from .cdscl import cdscl
from .scnrm2 import scnrm2

IER_ = [False]

def cdstp(_EPS, _F, _FA, _HMAX, _IMPL, _IERROR, _JACOBN, _MATDIM, _MAXORD, _MINT, _MITER, _ML, _MU, _N, _NDE, _YWT, _UROUND, _USERS, _AVGH, _AVGORD, _H, _HUSED, _JTASK, _MNTOLD, _MTROLD, _NFE, _NJE, _NQUSED, _NSTEP, _T, _Y, _YH, _A, _CONVRG, _DFDY, _EL, _FAC, _HOLD, _IPVT, _JSTATE, _JSTEPL, _NQ, _NWAIT, _RC, _RMAX, _SAVE1, _SAVE2, _TQ, _TREND, _ISWFLG, _MTRSV, _MXRDSV):
    """CDSTP performs one step of the integration of an initial value problem for a system of ordinary differential equations."""
    EPS = _EPS[0][_EPS[1]]
    HMAX = _HMAX[0][_HMAX[1]]
    IMPL_, oIMPL = _IMPL
    IERROR = _IERROR[0][_IERROR[1]]
    MATDIM_, oMATDIM = _MATDIM
    MAXORD_, oMAXORD = _MAXORD
    MINT_, oMINT = _MINT
    MITER_, oMITER = _MITER
    ML_, oML = _ML
    MU_, oMU = _MU
    N_, oN = _N
    NDE_, oNDE = _NDE
    UROUND = _UROUND[0][_UROUND[1]]
    AVGH_, oAVGH = _AVGH
    AVGORD_, oAVGORD = _AVGORD
    H_, oH = _H
    HUSED_, oHUSED = _HUSED
    JTASK_, oJTASK = _JTASK
    MNTOLD_, oMNTOLD = _MNTOLD
    MTROLD_, oMTROLD = _MTROLD
    NFE_, oNFE = _NFE
    NJE_, oNJE = _NJE
    NQUSED_, oNQUSED = _NQUSED
    NSTEP_, oNSTEP = _NSTEP
    T_, oT = _T
    CONVRG_, oCONVRG = _CONVRG
    HOLD_, oHOLD = _HOLD
    JSTATE_, oJSTATE = _JSTATE
    JSTEPL_, oJSTEPL = _JSTEPL
    NQ_, oNQ = _NQ
    NWAIT_, oNWAIT = _NWAIT
    RC_, oRC = _RC
    RMAX_, oRMAX = _RMAX
    TREND_, oTREND = _TREND
    ISWFLG = _ISWFLG[0][_ISWFLG[1]]
    MTRSV = _MTRSV[0][_MTRSV[1]]
    MXRDSV = _MXRDSV[0][_MXRDSV[1]]
    BND_ = [0.0]
    D_ = [0.0]
    RH_ = [0.0]
    EVALFA_ = [False]
    I = ITER = J = NFAIL = NSV = NTRY = 0
    CTEST = DENOM = D1 = ERDN = ERUP = ETEST = HN = HS = NUMER = RH1 = RH2 = RH3 = 0.0
    TOLD = Y0NRM = 0.0
    EVALJC = SWITCH = False
    YWT_, oYWT_ = _YWT
    oYWT = oYWT_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    YH_, oYH_ = _YH
    s1YH = N_[oN]
    oYH = oYH_ - s1YH - 1
    A_, oA_ = _A
    s1A = MATDIM_[oMATDIM]
    oA = oA_ - s1A - 1
    DFDY_, oDFDY_ = _DFDY
    s1DFDY = MATDIM_[oMATDIM]
    oDFDY = oDFDY_ - s1DFDY - 1
    EL_, oEL_ = _EL
    oEL = oEL_ - 14
    FAC_, oFAC_ = _FAC
    oFAC = oFAC_ - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    SAVE1_, oSAVE1_ = _SAVE1
    oSAVE1 = oSAVE1_ - 1
    SAVE2_, oSAVE2_ = _SAVE2
    oSAVE2 = oSAVE2_ - 1
    TQ_, oTQ_ = _TQ
    oTQ = oTQ_ - 4
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NSV = N_[oN]
            BND_[0] = 0.0
            SWITCH = False
            NTRY = 0
            TOLD = T_[oT]
            NFAIL = 0
            if JTASK_[oJTASK] <= 0:
                cdntl(_EPS, _F, _FA, _HMAX, _HOLD, _IMPL, _JTASK, _MATDIM, _MAXORD, _MINT, _MITER, _ML, _MU, _N, _NDE, _SAVE1, _T, _UROUND, _USERS, _Y, _YWT, _H, _MNTOLD, _MTROLD, _NFE, _RC, _YH, _A, _CONVRG, _EL, _FAC, (IER_, 0), _IPVT, _NQ, _NWAIT, (RH_, 0), _RMAX, _SAVE2, _TQ, _TREND, _ISWFLG, _JSTATE)
                if N_[oN] == 0:
                    HOLD_[oHOLD] = H_[oH]
                    return
                if H_[oH] == 0.0:
                    _p1 = 400
                    continue
                if IER_[0]:
                    JSTATE_[oJSTATE] = 4
                    HOLD_[oHOLD] = H_[oH]
                    return
            while True:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        NTRY = NTRY + 1
                        if NTRY > 50:
                            JSTATE_[oJSTATE] = 3
                            HOLD_[oHOLD] = H_[oH]
                            return
                        T_[oT] = T_[oT] + H_[oH]
                        cdpsc(([1], 0), _N, _NQ, _YH)
                        EVALJC = (abs(RC_[oRC] - 1.0) > 0.3 or NSTEP_[oNSTEP] >= JSTEPL_[oJSTEPL] + 10) and MITER_[oMITER] != 0
                        EVALFA_[0] = not EVALJC
                        while True:
                            ITER = 0
                            for I in range(1, N_[oN] + 1):
                                Y_[oY+I] = YH_[oYH+I+s1YH]
                            _F(_N, _T, _Y, _SAVE2)
                            if N_[oN] == 0:
                                JSTATE_[oJSTATE] = 6
                                _p1 = 430
                                _j = 430
                                break
                            NFE_[oNFE] = NFE_[oNFE] + 1
                            if EVALJC or IER_[0]:
                                cdpst(_EL, _F, _FA, _H, _IMPL, _JACOBN, _MATDIM, _MITER, _ML, _MU, _N, _NDE, _NQ, _SAVE2, _T, _USERS, _Y, _YH, _YWT, _UROUND, _NFE, _NJE, _A, _DFDY, _FAC, (IER_, 0), _IPVT, _SAVE1, _ISWFLG, (BND_, 0), _JSTATE)
                                if N_[oN] == 0:
                                    _p1 = 430
                                    _j = 430
                                    break
                                if IER_[0]:
                                    _p2 = 160
                                    _j = 160
                                    break
                                CONVRG_[oCONVRG] = False
                                RC_[oRC] = 1.0
                                JSTEPL_[oJSTEPL] = NSTEP_[oNSTEP]
                            for I in range(1, N_[oN] + 1):
                                SAVE1_[oSAVE1+I] = complex(0.0)
                            while True:
                                cdcor(_DFDY, _EL, _FA, _H, _IERROR, _IMPL, _IPVT, _MATDIM, _MITER, _ML, _MU, _N, _NDE, _NQ, _T, _USERS, _Y, _YH, _YWT, (EVALFA_, 0), _SAVE1, _SAVE2, _A, (D_, 0), _JSTATE)
                                if N_[oN] == 0:
                                    _p1 = 430
                                    _j = 430
                                    break
                                if ISWFLG == 3 and MINT_[oMINT] == 1:
                                    if ITER == 0:
                                        NUMER = scnrm2(_N, _SAVE1, ([1], 0))
                                        for I in range(1, N_[oN] + 1):
                                            DFDY_[oDFDY+I*s1DFDY+1] = SAVE1_[oSAVE1+I]
                                        Y0NRM = scnrm2(_N, _YH, ([1], 0))
                                    else:
                                        DENOM = NUMER
                                        for I in range(1, N_[oN] + 1):
                                            DFDY_[oDFDY+I*s1DFDY+1] = SAVE1_[oSAVE1+I] - DFDY_[oDFDY+I*s1DFDY+1]
                                        NUMER = scnrm2(_N, _DFDY, _MATDIM)
                                        if EL_[oEL+NQ_[oNQ]*13+1]*NUMER <= 100.0*UROUND*Y0NRM:
                                            if RMAX_[oRMAX] == 2.0:
                                                SWITCH = True
                                                _p2 = 170
                                                _j = 170
                                                break
                                        for I in range(1, N_[oN] + 1):
                                            DFDY_[oDFDY+I*s1DFDY+1] = SAVE1_[oSAVE1+I]
                                        if DENOM != 0.0:
                                            BND_[0] = max(BND_[0], NUMER/(DENOM*abs(H_[oH])*EL_[oEL+NQ_[oNQ]*13+1]))
                                if ITER > 0:
                                    TREND_[oTREND] = max(0.9*TREND_[oTREND], D_[0]/D1)
                                D1 = D_[0]
                                CTEST = min(2.0*TREND_[oTREND], 1.0)*D_[0]
                                if CTEST <= EPS:
                                    _p2 = 170
                                    _j = 170
                                    break
                                ITER = ITER + 1
                                if ITER < 3:
                                    for I in range(1, N_[oN] + 1):
                                        Y_[oY+I] = YH_[oYH+I+s1YH] + EL_[oEL+NQ_[oNQ]*13+1]*SAVE1_[oSAVE1+I]
                                    _F(_N, _T, _Y, _SAVE2)
                                    if N_[oN] == 0:
                                        JSTATE_[oJSTATE] = 6
                                        _p1 = 430
                                        _j = 430
                                        break
                                    NFE_[oNFE] = NFE_[oNFE] + 1
                                    continue
                                break
                            if _j: break
                            if CONVRG_[oCONVRG]:
                                EVALJC = True
                                EVALFA_[0] = False
                                continue
                            break
                        if _j in (160, 170,):
                            _j = 0; continue
                        if _j: break
                        _p2 = 160
                    if _p2 == 160:
                        T_[oT] = TOLD
                        cdpsc(([-1], 0), _N, _NQ, _YH)
                        NWAIT_[oNWAIT] = NQ_[oNQ] + 2
                        if JTASK_[oJTASK] != 0 and JTASK_[oJTASK] != 2:
                            RMAX_[oRMAX] = 2.0
                        if ITER == 0:
                            RH_[0] = 0.3
                        else:
                            RH_[0] = 0.9*_pow(EPS/CTEST, 0.2)
                        if RH_[0]*H_[oH] == 0.0:
                            _p1 = 400
                            _j = 400
                            break
                        cdscl(_HMAX, _N, _NQ, _RMAX, _H, _RC, (RH_, 0), _YH)
                        _j = 100
                        break
                    if _p2 == 170:
                        CONVRG_[oCONVRG] = MITER_[oMITER] != 0
                        if IERROR == 1 or IERROR == 5:
                            for I in range(1, NDE_[oNDE] + 1):
                                SAVE2_[oSAVE2+I] = SAVE1_[oSAVE1+I]/YWT_[oYWT+I]
                        else:
                            for I in range(1, NDE_[oNDE] + 1):
                                SAVE2_[oSAVE2+I] = SAVE1_[oSAVE1+I]/max(abs(Y_[oY+I]), abs(YWT_[oYWT+I]))
                        ETEST = scnrm2(_NDE, _SAVE2, ([1], 0))/(TQ_[oTQ+NQ_[oNQ]*3+2]*sqrt(float(NDE_[oNDE])))
                        if ETEST > EPS:
                            T_[oT] = TOLD
                            cdpsc(([-1], 0), _N, _NQ, _YH)
                            NFAIL = NFAIL + 1
                            if NFAIL < 3 or NQ_[oNQ] == 1:
                                if JTASK_[oJTASK] != 0 and JTASK_[oJTASK] != 2:
                                    RMAX_[oRMAX] = 2.0
                                RH2 = 1.0/(1.2*_pow(ETEST/EPS, 1.0/(NQ_[oNQ] + 1)))
                                if NQ_[oNQ] > 1:
                                    if IERROR == 1 or IERROR == 5:
                                        for I in range(1, NDE_[oNDE] + 1):
                                            SAVE2_[oSAVE2+I] = YH_[oYH+I+(NQ_[oNQ] + 1)*s1YH]/YWT_[oYWT+I]
                                    else:
                                        for I in range(1, NDE_[oNDE] + 1):
                                            SAVE2_[oSAVE2+I] = YH_[oYH+I+(NQ_[oNQ] + 1)*s1YH]/max(abs(Y_[oY+I]), abs(YWT_[oYWT+I]))
                                    ERDN = scnrm2(_NDE, _SAVE2, ([1], 0))/(TQ_[oTQ+NQ_[oNQ]*3+1]*sqrt(float(NDE_[oNDE])))
                                    RH1 = 1.0/max(1.0, 1.3*_pow(ERDN/EPS, 1.0/NQ_[oNQ]))
                                    if RH2 < RH1:
                                        NQ_[oNQ] = NQ_[oNQ] - 1
                                        RC_[oRC] = RC_[oRC]*EL_[oEL+NQ_[oNQ]*13+1]/EL_[oEL+NQ_[oNQ]*13+14]
                                        RH_[0] = RH1
                                    else:
                                        RH_[0] = RH2
                                else:
                                    RH_[0] = RH2
                                NWAIT_[oNWAIT] = NQ_[oNQ] + 2
                                if RH_[0]*H_[oH] == 0.0:
                                    _p1 = 400
                                    _j = 400
                                    break
                                cdscl(_HMAX, _N, _NQ, _RMAX, _H, _RC, (RH_, 0), _YH)
                                _j = 100
                                break
                            NFAIL = 0
                            JTASK_[oJTASK] = 2
                            for I in range(1, N_[oN] + 1):
                                Y_[oY+I] = YH_[oYH+I+s1YH]
                            cdntl(_EPS, _F, _FA, _HMAX, _HOLD, _IMPL, _JTASK, _MATDIM, _MAXORD, _MINT, _MITER, _ML, _MU, _N, _NDE, _SAVE1, _T, _UROUND, _USERS, _Y, _YWT, _H, _MNTOLD, _MTROLD, _NFE, _RC, _YH, _A, _CONVRG, _EL, _FAC, (IER_, 0), _IPVT, _NQ, _NWAIT, (RH_, 0), _RMAX, _SAVE2, _TQ, _TREND, _ISWFLG, _JSTATE)
                            RMAX_[oRMAX] = 10.0
                            if N_[oN] == 0:
                                HOLD_[oHOLD] = H_[oH]
                                return
                            if H_[oH] == 0.0:
                                _p1 = 400
                                _j = 400
                                break
                            if IER_[0]:
                                JSTATE_[oJSTATE] = 4
                                HOLD_[oHOLD] = H_[oH]
                                return
                            _j = 100
                            break
                    break
                if _j in (100,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            NSTEP_[oNSTEP] = NSTEP_[oNSTEP] + 1
            HUSED_[oHUSED] = H_[oH]
            NQUSED_[oNQUSED] = NQ_[oNQ]
            AVGH_[oAVGH] = ((NSTEP_[oNSTEP] - 1)*AVGH_[oAVGH] + H_[oH])/NSTEP_[oNSTEP]
            AVGORD_[oAVGORD] = ((NSTEP_[oNSTEP] - 1)*AVGORD_[oAVGORD] + NQ_[oNQ])/NSTEP_[oNSTEP]
            for J in range(1, NQ_[oNQ] + 1 + 1):
                for I in range(1, N_[oN] + 1):
                    YH_[oYH+I+J*s1YH] = YH_[oYH+I+J*s1YH] + EL_[oEL+J+NQ_[oNQ]*13]*SAVE1_[oSAVE1+I]
            for I in range(1, N_[oN] + 1):
                Y_[oY+I] = YH_[oYH+I+s1YH]
            if ISWFLG == 3:
                if BND_[0] != 0.0:
                    if MINT_[oMINT] == 1 and NQ_[oNQ] <= 5:
                        HN = abs(H_[oH])/max(UROUND, _pow(ETEST/EPS, 1.0/(NQ_[oNQ] + 1)))
                        HN = min(HN, 1.0/(2.0*EL_[oEL+NQ_[oNQ]*13+1]*BND_[0]))
                        HS = abs(H_[oH])/max(UROUND, _pow(ETEST/(EPS*EL_[oEL+NQ_[oNQ]+14]), 1.0/(NQ_[oNQ] + 1)))
                        if HS > 1.2*HN:
                            MINT_[oMINT] = 2
                            MNTOLD_[oMNTOLD] = MINT_[oMINT]
                            MITER_[oMITER] = MTRSV
                            MTROLD_[oMTROLD] = MITER_[oMITER]
                            MAXORD_[oMAXORD] = min(MXRDSV, 5)
                            RC_[oRC] = 0.0
                            RMAX_[oRMAX] = 10.0
                            TREND_[oTREND] = 1.0
                            cdcst(_MAXORD, _MINT, _ISWFLG, _EL, _TQ)
                            NWAIT_[oNWAIT] = NQ_[oNQ] + 2
                    elif MINT_[oMINT] == 2:
                        HS = abs(H_[oH])/max(UROUND, _pow(ETEST/EPS, 1.0/(NQ_[oNQ] + 1)))
                        HN = abs(H_[oH])/max(UROUND, _pow(ETEST*EL_[oEL+NQ_[oNQ]+14]/EPS, 1.0/(NQ_[oNQ] + 1)))
                        HN = min(HN, 1.0/(2.0*EL_[oEL+NQ_[oNQ]*13+1]*BND_[0]))
                        if HN >= HS:
                            MINT_[oMINT] = 1
                            MNTOLD_[oMNTOLD] = MINT_[oMINT]
                            MITER_[oMITER] = 0
                            MTROLD_[oMTROLD] = MITER_[oMITER]
                            MAXORD_[oMAXORD] = min(MXRDSV, 12)
                            RMAX_[oRMAX] = 10.0
                            TREND_[oTREND] = 1.0
                            CONVRG_[oCONVRG] = False
                            cdcst(_MAXORD, _MINT, _ISWFLG, _EL, _TQ)
                            NWAIT_[oNWAIT] = NQ_[oNQ] + 2
            if SWITCH:
                MINT_[oMINT] = 2
                MNTOLD_[oMNTOLD] = MINT_[oMINT]
                MITER_[oMITER] = MTRSV
                MTROLD_[oMTROLD] = MITER_[oMITER]
                MAXORD_[oMAXORD] = min(MXRDSV, 5)
                NQ_[oNQ] = min(NQ_[oNQ], MAXORD_[oMAXORD])
                RC_[oRC] = 0.0
                RMAX_[oRMAX] = 10.0
                TREND_[oTREND] = 1.0
                cdcst(_MAXORD, _MINT, _ISWFLG, _EL, _TQ)
                NWAIT_[oNWAIT] = NQ_[oNQ] + 2
            if JTASK_[oJTASK] == 0 or JTASK_[oJTASK] == 2:
                RH_[0] = 1.0/max(UROUND, 1.2*_pow(ETEST/EPS, 1.0/(NQ_[oNQ] + 1)))
                if RH_[0] > 1.0:
                    cdscl(_HMAX, _N, _NQ, _RMAX, _H, _RC, (RH_, 0), _YH)
            elif NWAIT_[oNWAIT] > 1:
                NWAIT_[oNWAIT] = NWAIT_[oNWAIT] - 1
                if NWAIT_[oNWAIT] == 1 and NQ_[oNQ] < MAXORD_[oMAXORD]:
                    for I in range(1, NDE_[oNDE] + 1):
                        YH_[oYH+I+(MAXORD_[oMAXORD] + 1)*s1YH] = SAVE1_[oSAVE1+I]
            else:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        if NQ_[oNQ] == 1:
                            RH1 = 0.0
                        else:
                            if IERROR == 1 or IERROR == 5:
                                for I in range(1, NDE_[oNDE] + 1):
                                    SAVE2_[oSAVE2+I] = YH_[oYH+I+(NQ_[oNQ] + 1)*s1YH]/YWT_[oYWT+I]
                            else:
                                for I in range(1, NDE_[oNDE] + 1):
                                    SAVE2_[oSAVE2+I] = YH_[oYH+I+(NQ_[oNQ] + 1)*s1YH]/max(abs(Y_[oY+I]), abs(YWT_[oYWT+I]))
                            ERDN = scnrm2(_NDE, _SAVE2, ([1], 0))/(TQ_[oTQ+NQ_[oNQ]*3+1]*sqrt(float(NDE_[oNDE])))
                            RH1 = 1.0/max(UROUND, 1.3*_pow(ERDN/EPS, 1.0/NQ_[oNQ]))
                        RH2 = 1.0/max(UROUND, 1.2*_pow(ETEST/EPS, 1.0/(NQ_[oNQ] + 1)))
                        if NQ_[oNQ] == MAXORD_[oMAXORD]:
                            RH3 = 0.0
                        else:
                            if IERROR == 1 or IERROR == 5:
                                for I in range(1, NDE_[oNDE] + 1):
                                    SAVE2_[oSAVE2+I] = (SAVE1_[oSAVE1+I] - YH_[oYH+I+(MAXORD_[oMAXORD] + 1)*s1YH])/YWT_[oYWT+I]
                            else:
                                for I in range(1, NDE_[oNDE] + 1):
                                    SAVE2_[oSAVE2+I] = (SAVE1_[oSAVE1+I] - YH_[oYH+I+(MAXORD_[oMAXORD] + 1)*s1YH])/max(abs(Y_[oY+I]), abs(YWT_[oYWT+I]))
                            ERUP = scnrm2(_NDE, _SAVE2, ([1], 0))/(TQ_[oTQ+NQ_[oNQ]*3+3]*sqrt(float(NDE_[oNDE])))
                            RH3 = 1.0/max(UROUND, 1.4*_pow(ERUP/EPS, 1.0/(NQ_[oNQ] + 2)))
                        if RH1 > RH2 and RH1 >= RH3:
                            RH_[0] = RH1
                            if RH_[0] <= 1.0:
                                _p3 = 380
                                continue
                            NQ_[oNQ] = NQ_[oNQ] - 1
                            RC_[oRC] = RC_[oRC]*EL_[oEL+NQ_[oNQ]*13+1]/EL_[oEL+NQ_[oNQ]*13+14]
                        elif RH2 >= RH1 and RH2 >= RH3:
                            RH_[0] = RH2
                            if RH_[0] <= 1.0:
                                _p3 = 380
                                continue
                        else:
                            RH_[0] = RH3
                            if RH_[0] <= 1.0:
                                _p3 = 380
                                continue
                            for I in range(1, N_[oN] + 1):
                                YH_[oYH+I+(NQ_[oNQ] + 2)*s1YH] = SAVE1_[oSAVE1+I]*EL_[oEL+NQ_[oNQ]+NQ_[oNQ]*13+1]/(NQ_[oNQ] + 1)
                            NQ_[oNQ] = NQ_[oNQ] + 1
                            RC_[oRC] = RC_[oRC]*EL_[oEL+NQ_[oNQ]*13+1]/EL_[oEL+NQ_[oNQ]*13-12]
                        if ISWFLG == 3 and MINT_[oMINT] == 1:
                            if BND_[0] != 0.0:
                                RH_[0] = min(RH_[0], 1.0/(2.0*EL_[oEL+NQ_[oNQ]*13+1]*BND_[0]*abs(H_[oH])))
                        cdscl(_HMAX, _N, _NQ, _RMAX, _H, _RC, (RH_, 0), _YH)
                        RMAX_[oRMAX] = 10.0
                        _p3 = 380
                    if _p3 == 380:
                        NWAIT_[oNWAIT] = NQ_[oNQ] + 2
                    break
            JSTATE_[oJSTATE] = 1
            HOLD_[oHOLD] = H_[oH]
            return
        if _p1 == 400:
            JSTATE_[oJSTATE] = 2
            HOLD_[oHOLD] = H_[oH]
            for I in range(1, N_[oN] + 1):
                Y_[oY+I] = YH_[oYH+I+s1YH]
            return
        if _p1 == 430:
            T_[oT] = TOLD
            cdpsc(([-1], 0), ([NSV], 0), _NQ, _YH)
            for I in range(1, NSV + 1):
                Y_[oY+I] = YH_[oYH+I+s1YH]
            HOLD_[oHOLD] = H_[oH]
            return
        break
