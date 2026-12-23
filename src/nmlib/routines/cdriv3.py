from .._rt import _io, _pad, _sign, sqrt
from .cdntp import cdntp
from .cdstp import cdstp
from .cdzro import cdzro
from .cgbfa import cgbfa
from .cgbsl import cgbsl
from .cgefa import cgefa
from .cgesl import cgesl
from .r1mach import r1mach
from .scnrm2 import scnrm2
from .xermsg import xermsg

def cdriv3(_N, _T, _Y, _F, _NSTATE, _TOUT, _NTASK, _NROOT, _EPS, _EWT, _IERROR, _MINT, _MITER, _IMPL, _ML, _MU, _MXORD, _HMAX, _WORK, _LENW, _IWORK, _LENIW, _JACOBN, _FA, _NDE, _MXSTEP, _G, _USERS, _IERFLG):
    """The function of CDRIV3 is to solve N ordinary differential equations of the form dY(I)/dT = F(Y(I),T), given the initial conditions Y(I) = YI.  The program has options to allow the solution of both stiff and non-stiff differential equations.  Other important options are available.  CDRIV3 allows complex-valued differential equations."""
    N = _N[0][_N[1]]
    T_, oT = _T
    NSTATE_, oNSTATE = _NSTATE
    TOUT = _TOUT[0][_TOUT[1]]
    NTASK = _NTASK[0][_NTASK[1]]
    NROOT = _NROOT[0][_NROOT[1]]
    EPS_, oEPS = _EPS
    IERROR = _IERROR[0][_IERROR[1]]
    MINT = _MINT[0][_MINT[1]]
    MITER = _MITER[0][_MITER[1]]
    IMPL_, oIMPL = _IMPL
    ML_, oML = _ML
    MU_, oMU = _MU
    MXORD = _MXORD[0][_MXORD[1]]
    HMAX = _HMAX[0][_HMAX[1]]
    LENW = _LENW[0][_LENW[1]]
    LENIW = _LENIW[0][_LENIW[1]]
    NDE = _NDE[0][_NDE[1]]
    MXSTEP = _MXSTEP[0][_MXSTEP[1]]
    IERFLG_, oIERFLG = _IERFLG
    AVGH_ = [0.0]
    AVGORD_ = [0.0]
    GLAST_ = [0.0]
    GNOW_ = [0.0]
    H_ = [0.0]
    HOLD_ = [0.0]
    HUSED_ = [0.0]
    RC_ = [0.0]
    RMAX_ = [0.0]
    TLAST_ = [0.0]
    TREND_ = [0.0]
    TROOT_ = [0.0]
    I_ = [0]
    IFLAG_ = [0]
    INFO_ = [0]
    IROOT_ = [0]
    JSTATE_ = [0]
    MATDIM_ = [0]
    NDECOM_ = [0]
    NPAR_ = [0]
    CONVRG_ = [False]
    AE = BIG = HSIGN = RE = SIZE = SUM = UROUND = 0.0
    IA = IDFDY = IFAC = IGNOW = IMXERR = ISAVE1 = ISAVE2 = ITROOT = IYWT = J = JTROOT = LENCHK = 0
    LIWCHK = MAXORD = NSTEPL = 0
    INTGR1 = INTGR2 = '        '
    RL1 = RL2 = '                '
    Y_, oY_ = _Y
    oY = oY_ - 1
    EWT_, oEWT_ = _EWT
    oEWT = oEWT_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    EL = [0.0]*156
    TQ = [0.0]*36
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if NSTATE_[oNSTATE] == 12:
                IERFLG_[oIERFLG] = 999
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  The value of NSTATE is 12 .'], 0), _IERFLG, ([2], 0))
                return
            elif NSTATE_[oNSTATE] < 1 or NSTATE_[oNSTATE] > 12:
                INTGR1 = _pad(_io.sformat('(I8)', [NSTATE_[oNSTATE]]), 8)
                IERFLG_[oIERFLG] = 26
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  Improper value for NSTATE(= ' + INTGR1 + ').'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            NPAR_[0] = N
            if EPS_[oEPS] < 0.0:
                RL1 = _pad(_io.sformat('(E16.8)', [EPS_[oEPS]]), 16)
                IERFLG_[oIERFLG] = 27
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  EPS, ' + RL1 + ', is negative.'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            if N <= 0:
                INTGR1 = _pad(_io.sformat('(I8)', [N]), 8)
                IERFLG_[oIERFLG] = 22
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  Number of equations, ' + INTGR1 + ', is not positive.'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            if MXORD <= 0:
                INTGR1 = _pad(_io.sformat('(I8)', [MXORD]), 8)
                IERFLG_[oIERFLG] = 28
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  Maximum order, ' + INTGR1 + ', is not positive.'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            if MINT < 1 or MINT > 3:
                INTGR1 = _pad(_io.sformat('(I8)', [MINT]), 8)
                IERFLG_[oIERFLG] = 23
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  Improper value for the integration method ' + 'flag, ' + INTGR1 + ' .'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            elif MITER < 0 or MITER > 5:
                INTGR1 = _pad(_io.sformat('(I8)', [MITER]), 8)
                IERFLG_[oIERFLG] = 24
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  Improper value for MITER(= ' + INTGR1 + ').'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            elif IMPL_[oIMPL] < 0 or IMPL_[oIMPL] > 3:
                INTGR1 = _pad(_io.sformat('(I8)', [IMPL_[oIMPL]]), 8)
                IERFLG_[oIERFLG] = 25
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  Improper value for IMPL(= ' + INTGR1 + ').'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            elif MINT == 3 and (MITER == 0 or MITER == 3 or IMPL_[oIMPL] != 0):
                INTGR1 = _pad(_io.sformat('(I8)', [MITER]), 8)
                INTGR2 = _pad(_io.sformat('(I8)', [IMPL_[oIMPL]]), 8)
                IERFLG_[oIERFLG] = 29
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  For MINT = 3, the value of MITER, ' + INTGR1 + ', and/or IMPL, ' + INTGR2 + ', is not allowed.'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            elif IMPL_[oIMPL] >= 1 and IMPL_[oIMPL] <= 3 and MITER == 0:
                INTGR1 = _pad(_io.sformat('(I8)', [IMPL_[oIMPL]]), 8)
                IERFLG_[oIERFLG] = 30
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  For MITER = 0, the value of IMPL, ' + INTGR1 + ', is not allowed.'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            elif (IMPL_[oIMPL] == 2 or IMPL_[oIMPL] == 3) and MINT == 1:
                INTGR1 = _pad(_io.sformat('(I8)', [IMPL_[oIMPL]]), 8)
                IERFLG_[oIERFLG] = 31
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  For MINT = 1, the value of IMPL, ' + INTGR1 + ', is not allowed.'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            if MITER == 0 or MITER == 3:
                LIWCHK = 51 - 1
            elif MITER == 1 or MITER == 2 or MITER == 4 or MITER == 5:
                LIWCHK = 51 + N - 1
            if LENIW < LIWCHK:
                INTGR1 = _pad(_io.sformat('(I8)', [LIWCHK]), 8)
                IERFLG_[oIERFLG] = 33
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  Insufficient storage allocated for the ' + 'IWORK array.  Based on the value of the input parameters ' + 'involved, the required storage is ' + INTGR1 + ' .'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            if MINT == 1 or MINT == 3:
                MAXORD = min(MXORD, 12)
            elif MINT == 2:
                MAXORD = min(MXORD, 5)
            IDFDY = 251 + (MAXORD + 1)*N
            if MITER == 0 or MITER == 3:
                IYWT = IDFDY
            elif MITER == 1 or MITER == 2:
                IYWT = IDFDY + N*N
            elif MITER == 4 or MITER == 5:
                IYWT = IDFDY + (2*ML_[oML] + MU_[oMU] + 1)*N
            ISAVE1 = IYWT + N
            ISAVE2 = ISAVE1 + N
            IGNOW = ISAVE2 + N
            ITROOT = IGNOW + NROOT
            IFAC = ITROOT + NROOT
            if MITER == 2 or MITER == 5 or MINT == 3:
                IA = IFAC + N
            else:
                IA = IFAC
            if IMPL_[oIMPL] == 0 or MITER == 3:
                LENCHK = IA - 1
            elif IMPL_[oIMPL] == 1 and (MITER == 1 or MITER == 2):
                LENCHK = IA - 1 + N*N
            elif IMPL_[oIMPL] == 1 and (MITER == 4 or MITER == 5):
                LENCHK = IA - 1 + (2*ML_[oML] + MU_[oMU] + 1)*N
            elif IMPL_[oIMPL] == 2 and MITER != 3:
                LENCHK = IA - 1 + N
            elif IMPL_[oIMPL] == 3 and (MITER == 1 or MITER == 2):
                LENCHK = IA - 1 + N*NDE
            elif IMPL_[oIMPL] == 3 and (MITER == 4 or MITER == 5):
                LENCHK = IA - 1 + (2*ML_[oML] + MU_[oMU] + 1)*NDE
            if LENW < LENCHK:
                INTGR1 = _pad(_io.sformat('(I8)', [LENCHK]), 8)
                IERFLG_[oIERFLG] = 32
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['Illegal input.  Insufficient storage allocated for the ' + 'WORK array.  Based on the value of the input parameters ' + 'involved, the required storage is ' + INTGR1 + ' .'], 0), _IERFLG, ([1], 0))
                NSTATE_[oNSTATE] = 12
                return
            if MITER == 0 or MITER == 3:
                MATDIM_[0] = 1
            elif MITER == 1 or MITER == 2:
                MATDIM_[0] = N
            elif MITER == 4 or MITER == 5:
                MATDIM_[0] = 2*ML_[oML] + MU_[oMU] + 1
            if IMPL_[oIMPL] == 0 or IMPL_[oIMPL] == 1:
                NDECOM_[0] = N
            elif IMPL_[oIMPL] == 2 or IMPL_[oIMPL] == 3:
                NDECOM_[0] = NDE
            if NSTATE_[oNSTATE] == 1:
                if MINT == 1 or MINT == 3:
                    IWORK_[oIWORK+20] = min(MXORD, 12)
                elif MINT == 2:
                    IWORK_[oIWORK+20] = min(MXORD, 5)
                IWORK_[oIWORK+19] = MXORD
                if MINT == 1 or MINT == 2:
                    IWORK_[oIWORK+16] = MINT
                    IWORK_[oIWORK+18] = MITER
                    IWORK_[oIWORK+10] = MINT
                    IWORK_[oIWORK+11] = MITER
                elif MINT == 3:
                    IWORK_[oIWORK+16] = 1
                    IWORK_[oIWORK+18] = 0
                    IWORK_[oIWORK+10] = IWORK_[oIWORK+16]
                    IWORK_[oIWORK+11] = IWORK_[oIWORK+18]
                    IWORK_[oIWORK+17] = MITER
                WORK_[oWORK+161] = complex(HMAX)
                UROUND = r1mach(([4], 0))
                WORK_[oWORK+206] = complex(UROUND)
                WORK_[oWORK+205] = complex(r1mach(([1], 0)))
                if NROOT != 0:
                    RE = UROUND
                    AE = WORK_[oWORK+205].real
                H_[0] = (TOUT - T_[oT])*(1.0 - 4.0*UROUND)
                H_[0] = _sign(min(abs(H_[0]), HMAX), H_[0])
                WORK_[oWORK+160] = complex(H_[0])
                HSIGN = _sign(1.0, H_[0])
                WORK_[oWORK+163] = complex(HSIGN)
                IWORK_[oIWORK+9] = 0
                AVGH_[0] = 0.0
                AVGORD_[0] = 0.0
                WORK_[oWORK+1] = complex(0.0)
                WORK_[oWORK+2] = complex(0.0)
                WORK_[oWORK+3] = complex(0.0)
                IWORK_[oIWORK+1] = 0
                IWORK_[oIWORK+2] = 0
                IWORK_[oIWORK+3] = 0
                IWORK_[oIWORK+22] = 0
                IWORK_[oIWORK+4] = 0
                IWORK_[oIWORK+5] = 0
                IWORK_[oIWORK+6] = 0
                WORK_[oWORK+166] = complex(T_[oT])
                IWORK_[oIWORK+7] = 0
                IWORK_[oIWORK+21] = 0
                _r2 = range(1, N + 1)
                for I_[0] in _r2:
                    WORK_[oWORK+I_[0]+250] = Y_[oY+I_[0]]
                else: I_[0] = _r2.start + len(_r2)*_r2.step
                if T_[oT] == TOUT:
                    return
                _p1 = 180
                continue
            else:
                UROUND = WORK_[oWORK+206].real
                if NROOT != 0:
                    RE = UROUND
                    AE = WORK_[oWORK+205].real
            if IWORK_[oIWORK+7] == 1:
                CONVRG_[0] = True
            else:
                CONVRG_[0] = False
            AVGH_[0] = WORK_[oWORK+1].real
            AVGORD_[0] = WORK_[oWORK+3].real
            HOLD_[0] = WORK_[oWORK+162].real
            RC_[0] = WORK_[oWORK+164].real
            RMAX_[0] = WORK_[oWORK+165].real
            TREND_[0] = WORK_[oWORK+204].real
            for J in range(1, 13):
                _r3 = range(1, 14)
                for I_[0] in _r3:
                    EL[I_[0]+J*13-14] = WORK_[oWORK+I_[0] + 4 + (J - 1)*13-1].real
                else: I_[0] = _r3.start + len(_r3)*_r3.step
            for J in range(1, 13):
                _r4 = range(1, 4)
                for I_[0] in _r4:
                    TQ[I_[0]+J*3-4] = WORK_[oWORK+I_[0] + 168 + (J - 1)*3-1].real
                else: I_[0] = _r4.start + len(_r4)*_r4.step
            T_[oT] = WORK_[oWORK+166].real
            H_[0] = WORK_[oWORK+160].real
            HSIGN = WORK_[oWORK+163].real
            if IWORK_[oIWORK+9] != 0:
                if NROOT != 0:
                    if IWORK_[oIWORK+8] > 0:
                        if NSTATE_[oNSTATE] != 5:
                            if TOUT*HSIGN >= WORK_[oWORK+167].real*HSIGN:
                                TROOT_[0] = WORK_[oWORK+167].real
                                cdntp((H_, 0), ([0], 0), _N, (IWORK_, oIWORK+12), _T, (TROOT_, 0), (WORK_, oWORK+251), _Y)
                                T_[oT] = TROOT_[0]
                                NSTATE_[oNSTATE] = 5
                                IERFLG_[oIERFLG] = 0
                                _p1 = 580
                                continue
                        else:
                            _p5 = 0
                            while True:
                                if _p5 == 0:
                                    TROOT_[0] = T_[oT]
                                    IROOT_[0] = 0
                                    _r6 = range(1, IWORK_[oIWORK+13] + 1)
                                    for I_[0] in _r6:
                                        JTROOT = I_[0] + IWORK_[oIWORK+14] - 1
                                        if WORK_[oWORK+JTROOT].real*HSIGN <= TROOT_[0]*HSIGN:
                                            if WORK_[oWORK+JTROOT] == WORK_[oWORK+167] and I_[0] > IWORK_[oIWORK+6]:
                                                IROOT_[0] = I_[0]
                                                TROOT_[0] = WORK_[oWORK+JTROOT].real
                                                _p5 = 60
                                                _j = 60
                                                break
                                            if WORK_[oWORK+JTROOT].real*HSIGN > WORK_[oWORK+167].real*HSIGN:
                                                IROOT_[0] = I_[0]
                                                TROOT_[0] = WORK_[oWORK+JTROOT].real
                                    else: I_[0] = _r6.start + len(_r6)*_r6.step
                                    if _j:
                                        _j = 0; continue
                                    _p5 = 60
                                if _p5 == 60:
                                    IWORK_[oIWORK+6] = IROOT_[0]
                                    WORK_[oWORK+167] = complex(TROOT_[0])
                                    IWORK_[oIWORK+8] = NTASK
                                    if NTASK == 1:
                                        if IROOT_[0] == 0:
                                            IWORK_[oIWORK+8] = 0
                                        else:
                                            if TOUT*HSIGN >= TROOT_[0]*HSIGN:
                                                cdntp((H_, 0), ([0], 0), _N, (IWORK_, oIWORK+12), _T, (TROOT_, 0), (WORK_, oWORK+251), _Y)
                                                NSTATE_[oNSTATE] = 5
                                                T_[oT] = TROOT_[0]
                                                IERFLG_[oIERFLG] = 0
                                                _p1 = 580
                                                _j = 580
                                                break
                                    elif NTASK == 2 or NTASK == 3:
                                        if IROOT_[0] == 0 or TOUT*HSIGN < TROOT_[0]*HSIGN:
                                            IWORK_[oIWORK+8] = 0
                                        else:
                                            cdntp((H_, 0), ([0], 0), _N, (IWORK_, oIWORK+12), _T, (TROOT_, 0), (WORK_, oWORK+251), _Y)
                                            NSTATE_[oNSTATE] = 5
                                            T_[oT] = TROOT_[0]
                                            IERFLG_[oIERFLG] = 0
                                            _p1 = 580
                                            _j = 580
                                            break
                                break
                            if _j:
                                _j = 0; continue
                if NTASK == 1:
                    NSTATE_[oNSTATE] = 2
                    if T_[oT]*HSIGN >= TOUT*HSIGN:
                        cdntp((H_, 0), ([0], 0), _N, (IWORK_, oIWORK+12), _T, _TOUT, (WORK_, oWORK+251), _Y)
                        T_[oT] = TOUT
                        IERFLG_[oIERFLG] = 0
                        _p1 = 580
                        continue
                elif NTASK == 2:
                    if T_[oT]*HSIGN > TOUT*HSIGN:
                        RL1 = _pad(_io.sformat('(E16.8)', [T_[oT]]), 16)
                        RL2 = _pad(_io.sformat('(E16.8)', [TOUT]), 16)
                        IERFLG_[oIERFLG] = 11
                        xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['While integrating exactly to TOUT, T, ' + RL1 + ', was beyond TOUT, ' + RL2 + ' .  Solution obtained by ' + 'interpolation.'], 0), _IERFLG, ([0], 0))
                        NSTATE_[oNSTATE] = 11
                        cdntp((H_, 0), ([0], 0), _N, (IWORK_, oIWORK+12), _T, _TOUT, (WORK_, oWORK+251), _Y)
                        T_[oT] = TOUT
                        _p1 = 580
                        continue
                    if abs(TOUT - T_[oT]) <= 20.0*UROUND*max(abs(T_[oT]), abs(TOUT)):
                        T_[oT] = TOUT
                        NSTATE_[oNSTATE] = 2
                        IERFLG_[oIERFLG] = 0
                        _p1 = 560
                        continue
                    if NSTATE_[oNSTATE] == 5:
                        NSTATE_[oNSTATE] = 2
                        IERFLG_[oIERFLG] = 0
                        _p1 = 560
                        continue
                    NSTATE_[oNSTATE] = 2
                    if (T_[oT] + H_[0])*HSIGN > TOUT*HSIGN:
                        H_[0] = TOUT - T_[oT]
                        if (T_[oT] + H_[0])*HSIGN > TOUT*HSIGN:
                            H_[0] = H_[0]*(1.0 - 4.0*UROUND)
                        WORK_[oWORK+160] = complex(H_[0])
                        if H_[0] == 0.0:
                            _p1 = 670
                            continue
                        IWORK_[oIWORK+9] = -1
                elif NTASK == 3:
                    NSTATE_[oNSTATE] = 2
                    if T_[oT]*HSIGN > TOUT*HSIGN:
                        RL1 = _pad(_io.sformat('(E16.8)', [T_[oT]]), 16)
                        RL2 = _pad(_io.sformat('(E16.8)', [TOUT]), 16)
                        IERFLG_[oIERFLG] = 11
                        xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['While integrating exactly to TOUT, T, ' + RL1 + ', was beyond TOUT, ' + RL2 + ' .  Solution obtained by ' + 'interpolation.'], 0), _IERFLG, ([0], 0))
                        NSTATE_[oNSTATE] = 11
                        cdntp((H_, 0), ([0], 0), _N, (IWORK_, oIWORK+12), _T, _TOUT, (WORK_, oWORK+251), _Y)
                        T_[oT] = TOUT
                        _p1 = 580
                        continue
                    if abs(TOUT - T_[oT]) <= 20.0*UROUND*max(abs(T_[oT]), abs(TOUT)):
                        T_[oT] = TOUT
                        IERFLG_[oIERFLG] = 0
                        _p1 = 560
                        continue
                    if (T_[oT] + H_[0])*HSIGN > TOUT*HSIGN:
                        H_[0] = TOUT - T_[oT]
                        if (T_[oT] + H_[0])*HSIGN > TOUT*HSIGN:
                            H_[0] = H_[0]*(1.0 - 4.0*UROUND)
                        WORK_[oWORK+160] = complex(H_[0])
                        if H_[0] == 0.0:
                            _p1 = 670
                            continue
                        IWORK_[oIWORK+9] = -1
                if (MINT != IWORK_[oIWORK+10] or MITER != IWORK_[oIWORK+11]) and MINT != 3 and IWORK_[oIWORK+10] != 3:
                    IWORK_[oIWORK+9] = -1
                if HMAX != WORK_[oWORK+161]:
                    H_[0] = _sign(min(abs(H_[0]), HMAX), H_[0])
                    if H_[0] != WORK_[oWORK+160]:
                        IWORK_[oIWORK+9] = -1
                        WORK_[oWORK+160] = complex(H_[0])
                    WORK_[oWORK+161] = complex(HMAX)
            _p1 = 180
        if _p1 == 180:
            NSTEPL = IWORK_[oIWORK+3]
            _r7 = range(1, N + 1)
            for I_[0] in _r7:
                Y_[oY+I_[0]] = WORK_[oWORK+I_[0]+250]
            else: I_[0] = _r7.start + len(_r7)*_r7.step
            if NROOT != 0:
                _r8 = range(1, NROOT + 1)
                for I_[0] in _r8:
                    WORK_[oWORK+I_[0] + IGNOW-1] = complex(_G((NPAR_, 0), _T, _Y, (I_, 0)))
                    if NPAR_[0] == 0:
                        IWORK_[oIWORK+6] = I_[0]
                        NSTATE_[oNSTATE] = 7
                        return
                else: I_[0] = _r8.start + len(_r8)*_r8.step
            if IERROR == 1:
                _r9 = range(1, N + 1)
                for I_[0] in _r9:
                    WORK_[oWORK+I_[0] + IYWT-1] = complex(1.0)
                else: I_[0] = _r9.start + len(_r9)*_r9.step
                _p1 = 410
                continue
            elif IERROR == 5:
                _r10 = range(1, N + 1)
                for I_[0] in _r10:
                    WORK_[oWORK+I_[0] + IYWT-1] = complex(EWT_[oEWT+I_[0]])
                else: I_[0] = _r10.start + len(_r10)*_r10.step
                _p1 = 410
                continue
            _p1 = 260
        if _p1 == 260:
            if IERROR == 2:
                _p11 = 0
                while True:
                    if _p11 == 0:
                        _r12 = range(1, N + 1)
                        for I_[0] in _r12:
                            if Y_[oY+I_[0]] == 0.0:
                                _p11 = 290
                                _j = 290
                                break
                            WORK_[oWORK+I_[0] + IYWT-1] = Y_[oY+I_[0]]
                        else: I_[0] = _r12.start + len(_r12)*_r12.step
                        if _j:
                            _j = 0; continue
                        _p1 = 410
                        _j = 410
                        break
                    if _p11 == 290:
                        if IWORK_[oIWORK+9] == 0:
                            _F((NPAR_, 0), _T, _Y, (WORK_, oWORK+ISAVE2))
                            if NPAR_[0] == 0:
                                NSTATE_[oNSTATE] = 6
                                return
                            IWORK_[oIWORK+4] = IWORK_[oIWORK+4] + 1
                            if MITER == 3 and IMPL_[oIMPL] != 0:
                                IFLAG_[0] = 0
                                _USERS(_Y, (WORK_, oWORK+251), (WORK_, oWORK+IYWT), (WORK_, oWORK+ISAVE1), (WORK_, oWORK+ISAVE2), _T, (H_, 0), ([WORK_[oWORK+4].real], 0), _IMPL, (NPAR_, 0), (NDECOM_, 0), (IFLAG_, 0))
                                if IFLAG_[0] == -1:
                                    _p1 = 690
                                    _j = 690
                                    break
                                if NPAR_[0] == 0:
                                    NSTATE_[oNSTATE] = 10
                                    return
                            elif IMPL_[oIMPL] == 1:
                                if MITER == 1 or MITER == 2:
                                    _FA((NPAR_, 0), _T, _Y, (WORK_, oWORK+IA), (MATDIM_, 0), _ML, _MU, (NDECOM_, 0))
                                    if NPAR_[0] == 0:
                                        NSTATE_[oNSTATE] = 9
                                        return
                                    cgefa((WORK_, oWORK+IA), (MATDIM_, 0), _N, (IWORK_, oIWORK+51), (INFO_, 0))
                                    if INFO_[0] != 0:
                                        _p1 = 690
                                        _j = 690
                                        break
                                    cgesl((WORK_, oWORK+IA), (MATDIM_, 0), _N, (IWORK_, oIWORK+51), (WORK_, oWORK+ISAVE2), ([0], 0))
                                elif MITER == 4 or MITER == 5:
                                    _FA((NPAR_, 0), _T, _Y, (WORK_, oWORK+IA + ML_[oML]), (MATDIM_, 0), _ML, _MU, (NDECOM_, 0))
                                    if NPAR_[0] == 0:
                                        NSTATE_[oNSTATE] = 9
                                        return
                                    cgbfa((WORK_, oWORK+IA), (MATDIM_, 0), _N, _ML, _MU, (IWORK_, oIWORK+51), (INFO_, 0))
                                    if INFO_[0] != 0:
                                        _p1 = 690
                                        _j = 690
                                        break
                                    cgbsl((WORK_, oWORK+IA), (MATDIM_, 0), _N, _ML, _MU, (IWORK_, oIWORK+51), (WORK_, oWORK+ISAVE2), ([0], 0))
                            elif IMPL_[oIMPL] == 2:
                                _FA((NPAR_, 0), _T, _Y, (WORK_, oWORK+IA), (MATDIM_, 0), _ML, _MU, (NDECOM_, 0))
                                if NPAR_[0] == 0:
                                    NSTATE_[oNSTATE] = 9
                                    return
                                _r13 = range(1, NDECOM_[0] + 1)
                                for I_[0] in _r13:
                                    if WORK_[oWORK+I_[0] + IA-1] == 0.0:
                                        _p1 = 690
                                        _j = 690
                                        break
                                    WORK_[oWORK+I_[0] + ISAVE2-1] = WORK_[oWORK+I_[0] + ISAVE2-1]/WORK_[oWORK+I_[0] + IA-1]
                                else: I_[0] = _r13.start + len(_r13)*_r13.step
                                if _j: break
                            elif IMPL_[oIMPL] == 3:
                                if MITER == 1 or MITER == 2:
                                    _FA((NPAR_, 0), _T, _Y, (WORK_, oWORK+IA), (MATDIM_, 0), _ML, _MU, (NDECOM_, 0))
                                    if NPAR_[0] == 0:
                                        NSTATE_[oNSTATE] = 9
                                        return
                                    cgefa((WORK_, oWORK+IA), (MATDIM_, 0), _NDE, (IWORK_, oIWORK+51), (INFO_, 0))
                                    if INFO_[0] != 0:
                                        _p1 = 690
                                        _j = 690
                                        break
                                    cgesl((WORK_, oWORK+IA), (MATDIM_, 0), _NDE, (IWORK_, oIWORK+51), (WORK_, oWORK+ISAVE2), ([0], 0))
                                elif MITER == 4 or MITER == 5:
                                    _FA((NPAR_, 0), _T, _Y, (WORK_, oWORK+IA + ML_[oML]), (MATDIM_, 0), _ML, _MU, (NDECOM_, 0))
                                    if NPAR_[0] == 0:
                                        NSTATE_[oNSTATE] = 9
                                        return
                                    cgbfa((WORK_, oWORK+IA), (MATDIM_, 0), _NDE, _ML, _MU, (IWORK_, oIWORK+51), (INFO_, 0))
                                    if INFO_[0] != 0:
                                        _p1 = 690
                                        _j = 690
                                        break
                                    cgbsl((WORK_, oWORK+IA), (MATDIM_, 0), _NDE, _ML, _MU, (IWORK_, oIWORK+51), (WORK_, oWORK+ISAVE2), ([0], 0))
                        for J in range(I_[0], N + 1):
                            if Y_[oY+J] != 0.0:
                                WORK_[oWORK+J + IYWT-1] = Y_[oY+J]
                            else:
                                if IWORK_[oIWORK+9] == 0:
                                    WORK_[oWORK+J + IYWT-1] = H_[0]*WORK_[oWORK+J + ISAVE2-1]
                                else:
                                    WORK_[oWORK+J + IYWT-1] = WORK_[oWORK+J + 251 + N-1]
                            if WORK_[oWORK+J + IYWT-1] == 0.0:
                                WORK_[oWORK+J + IYWT-1] = complex(UROUND)
                    break
                if _j:
                    _j = 0; continue
            elif IERROR == 3:
                _r14 = range(1, N + 1)
                for I_[0] in _r14:
                    WORK_[oWORK+I_[0] + IYWT-1] = complex(max(EWT_[oEWT+1], abs(Y_[oY+I_[0]])))
                else: I_[0] = _r14.start + len(_r14)*_r14.step
            elif IERROR == 4:
                _r15 = range(1, N + 1)
                for I_[0] in _r15:
                    WORK_[oWORK+I_[0] + IYWT-1] = complex(max(EWT_[oEWT+I_[0]], abs(Y_[oY+I_[0]])))
                else: I_[0] = _r15.start + len(_r15)*_r15.step
            _p1 = 410
        if _p1 == 410:
            _r16 = range(1, N + 1)
            for I_[0] in _r16:
                WORK_[oWORK+I_[0] + ISAVE2-1] = Y_[oY+I_[0]]/WORK_[oWORK+I_[0] + IYWT-1]
            else: I_[0] = _r16.start + len(_r16)*_r16.step
            SUM = scnrm2(_N, (WORK_, oWORK+ISAVE2), ([1], 0))/sqrt(float(N))
            SUM = max(1.0, SUM)
            if EPS_[oEPS] < SUM*UROUND:
                EPS_[oEPS] = SUM*UROUND*(1.0 + 10.0*UROUND)
                RL1 = _pad(_io.sformat('(E16.8)', [T_[oT]]), 16)
                RL2 = _pad(_io.sformat('(E16.8)', [EPS_[oEPS]]), 16)
                IERFLG_[oIERFLG] = 4
                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['At T, ' + RL1 + ', the requested accuracy, EPS, was not ' + 'obtainable with the machine precision.  EPS has been ' + 'increased to ' + RL2 + ' .'], 0), _IERFLG, ([0], 0))
                NSTATE_[oNSTATE] = 4
            else:
                _p17 = 0
                while True:
                    if _p17 == 0:
                        if abs(H_[0]) >= UROUND*abs(T_[oT]):
                            IWORK_[oIWORK+21] = 0
                        elif IWORK_[oIWORK+21] == 0:
                            RL1 = _pad(_io.sformat('(E16.8)', [T_[oT]]), 16)
                            RL2 = _pad(_io.sformat('(E16.8)', [H_[0]]), 16)
                            IERFLG_[oIERFLG] = 15
                            xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['At T, ' + RL1 + ', the step size, ' + RL2 + ', is smaller ' + 'than the roundoff level of T.  This may occur if there is ' + 'an abrupt change in the right hand side of the ' + 'differential equations.'], 0), _IERFLG, ([0], 0))
                            IWORK_[oIWORK+21] = 1
                        if NTASK != 2:
                            if IWORK_[oIWORK+3] - NSTEPL == MXSTEP:
                                RL1 = _pad(_io.sformat('(E16.8)', [T_[oT]]), 16)
                                INTGR1 = _pad(_io.sformat('(I8)', [MXSTEP]), 8)
                                RL2 = _pad(_io.sformat('(E16.8)', [TOUT]), 16)
                                IERFLG_[oIERFLG] = 3
                                xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['At T, ' + RL1 + ', ' + INTGR1 + ' steps have been taken ' + 'without reaching TOUT, ' + RL2 + ' .'], 0), _IERFLG, ([0], 0))
                                NSTATE_[oNSTATE] = 3
                                _p1 = 560
                                _j = 560
                                break
                        cdstp(_EPS, _F, _FA, _HMAX, _IMPL, _IERROR, _JACOBN, (MATDIM_, 0), (IWORK_, oIWORK+20), (IWORK_, oIWORK+16), (IWORK_, oIWORK+18), _ML, _MU, (NPAR_, 0), (NDECOM_, 0), (WORK_, oWORK+IYWT), ([UROUND], 0), _USERS, (AVGH_, 0), (AVGORD_, 0), (H_, 0), (HUSED_, 0), (IWORK_, oIWORK+9), (IWORK_, oIWORK+10), (IWORK_, oIWORK+11), (IWORK_, oIWORK+4), (IWORK_, oIWORK+5), (IWORK_, oIWORK+2), (IWORK_, oIWORK+3), _T, _Y, (WORK_, oWORK+251), (WORK_, oWORK+IA), (CONVRG_, 0), (WORK_, oWORK+IDFDY), (EL, 0), (WORK_, oWORK+IFAC), (HOLD_, 0), (IWORK_, oIWORK+51), (JSTATE_, 0), (IWORK_, oIWORK+22), (IWORK_, oIWORK+12), (IWORK_, oIWORK+15), (RC_, 0), (RMAX_, 0), (WORK_, oWORK+ISAVE1), (WORK_, oWORK+ISAVE2), (TQ, 0), (TREND_, 0), _MINT, (IWORK_, oIWORK+17), (IWORK_, oIWORK+19))
                        WORK_[oWORK+160] = complex(H_[0])
                        WORK_[oWORK+166] = complex(T_[oT])
                        _t18 = JSTATE_[0]
                        if _t18 == 1:
                            _p17 = 470
                            continue
                        if _t18 == 2:
                            _p1 = 670
                            _j = 670
                            break
                        if _t18 == 3:
                            _p1 = 680
                            _j = 680
                            break
                        if _t18 == 4:
                            _p1 = 690
                            _j = 690
                            break
                        if _t18 == 5:
                            _p1 = 690
                            _j = 690
                            break
                        if _t18 == 6:
                            _p1 = 660
                            _j = 660
                            break
                        if _t18 == 7:
                            _p1 = 660
                            _j = 660
                            break
                        if _t18 == 8:
                            _p1 = 660
                            _j = 660
                            break
                        if _t18 == 9:
                            _p1 = 660
                            _j = 660
                            break
                        if _t18 == 10:
                            _p1 = 660
                            _j = 660
                            break
                        _p17 = 470
                    if _p17 == 470:
                        IWORK_[oIWORK+9] = 1
                        if NROOT != 0:
                            IROOT_[0] = 0
                            _r19 = range(1, NROOT + 1)
                            for I_[0] in _r19:
                                GLAST_[0] = WORK_[oWORK+I_[0] + IGNOW-1].real
                                GNOW_[0] = _G((NPAR_, 0), _T, _Y, (I_, 0))
                                if NPAR_[0] == 0:
                                    IWORK_[oIWORK+6] = I_[0]
                                    NSTATE_[oNSTATE] = 7
                                    return
                                WORK_[oWORK+I_[0] + IGNOW-1] = complex(GNOW_[0])
                                if GLAST_[0]*GNOW_[0] > 0.0:
                                    WORK_[oWORK+I_[0] + ITROOT-1] = complex(T_[oT] + H_[0])
                                else:
                                    if GNOW_[0] == 0.0:
                                        WORK_[oWORK+I_[0] + ITROOT-1] = complex(T_[oT])
                                        IROOT_[0] = I_[0]
                                    else:
                                        if GLAST_[0] == 0.0:
                                            WORK_[oWORK+I_[0] + ITROOT-1] = complex(T_[oT] + H_[0])
                                        else:
                                            if abs(HUSED_[0]) >= UROUND*abs(T_[oT]):
                                                TLAST_[0] = T_[oT] - HUSED_[0]
                                                IROOT_[0] = I_[0]
                                                TROOT_[0] = T_[oT]
                                                cdzro(([AE], 0), _G, (H_, 0), (NPAR_, 0), (IWORK_, oIWORK+12), (IROOT_, 0), ([RE], 0), _T, (WORK_, oWORK+251), ([UROUND], 0), (TROOT_, 0), (TLAST_, 0), (GNOW_, 0), (GLAST_, 0), _Y)
                                                for J in range(1, N + 1):
                                                    Y_[oY+J] = WORK_[oWORK+251 + J-1]
                                                if NPAR_[0] == 0:
                                                    IWORK_[oIWORK+6] = I_[0]
                                                    NSTATE_[oNSTATE] = 7
                                                    return
                                                WORK_[oWORK+I_[0] + ITROOT-1] = complex(TROOT_[0])
                                            else:
                                                WORK_[oWORK+I_[0] + ITROOT-1] = complex(T_[oT])
                                                IROOT_[0] = I_[0]
                            else: I_[0] = _r19.start + len(_r19)*_r19.step
                            if IROOT_[0] == 0:
                                IWORK_[oIWORK+8] = 0
                            else:
                                IWORK_[oIWORK+8] = NTASK
                                IWORK_[oIWORK+13] = NROOT
                                IWORK_[oIWORK+14] = ITROOT
                                TROOT_[0] = T_[oT] + H_[0]
                                _r20 = range(1, NROOT + 1)
                                for I_[0] in _r20:
                                    if WORK_[oWORK+I_[0] + ITROOT-1].real*HSIGN < TROOT_[0]*HSIGN:
                                        TROOT_[0] = WORK_[oWORK+I_[0] + ITROOT-1].real
                                        IROOT_[0] = I_[0]
                                else: I_[0] = _r20.start + len(_r20)*_r20.step
                                IWORK_[oIWORK+6] = IROOT_[0]
                                WORK_[oWORK+167] = complex(TROOT_[0])
                                if TROOT_[0]*HSIGN <= TOUT*HSIGN:
                                    cdntp((H_, 0), ([0], 0), _N, (IWORK_, oIWORK+12), _T, (TROOT_, 0), (WORK_, oWORK+251), _Y)
                                    NSTATE_[oNSTATE] = 5
                                    T_[oT] = TROOT_[0]
                                    IERFLG_[oIERFLG] = 0
                                    _p1 = 580
                                    _j = 580
                                    break
                        NSTATE_[oNSTATE] = 2
                        if NTASK == 1:
                            if T_[oT]*HSIGN < TOUT*HSIGN:
                                _p1 = 260
                                _j = 260
                                break
                            cdntp((H_, 0), ([0], 0), _N, (IWORK_, oIWORK+12), _T, _TOUT, (WORK_, oWORK+251), _Y)
                            T_[oT] = TOUT
                            IERFLG_[oIERFLG] = 0
                            _p1 = 580
                            _j = 580
                            break
                        elif NTASK == 2:
                            if abs(TOUT - T_[oT]) <= 20.0*UROUND*max(abs(T_[oT]), abs(TOUT)):
                                T_[oT] = TOUT
                            else:
                                if (T_[oT] + H_[0])*HSIGN > TOUT*HSIGN:
                                    H_[0] = TOUT - T_[oT]
                                    if (T_[oT] + H_[0])*HSIGN > TOUT*HSIGN:
                                        H_[0] = H_[0]*(1.0 - 4.0*UROUND)
                                    WORK_[oWORK+160] = complex(H_[0])
                                    if H_[0] == 0.0:
                                        _p1 = 670
                                        _j = 670
                                        break
                                    IWORK_[oIWORK+9] = -1
                        elif NTASK == 3:
                            if abs(TOUT - T_[oT]) <= 20.0*UROUND*max(abs(T_[oT]), abs(TOUT)):
                                T_[oT] = TOUT
                            else:
                                if (T_[oT] + H_[0])*HSIGN > TOUT*HSIGN:
                                    H_[0] = TOUT - T_[oT]
                                    if (T_[oT] + H_[0])*HSIGN > TOUT*HSIGN:
                                        H_[0] = H_[0]*(1.0 - 4.0*UROUND)
                                    WORK_[oWORK+160] = complex(H_[0])
                                    if H_[0] == 0.0:
                                        _p1 = 670
                                        _j = 670
                                        break
                                    IWORK_[oIWORK+9] = -1
                                _p1 = 260
                                _j = 260
                                break
                        IERFLG_[oIERFLG] = 0
                    break
                if _j:
                    _j = 0; continue
            _p1 = 560
        if _p1 == 560:
            _r21 = range(1, N + 1)
            for I_[0] in _r21:
                Y_[oY+I_[0]] = WORK_[oWORK+I_[0]+250]
            else: I_[0] = _r21.start + len(_r21)*_r21.step
            _p1 = 580
        if _p1 == 580:
            if CONVRG_[0]:
                IWORK_[oIWORK+7] = 1
            else:
                IWORK_[oIWORK+7] = 0
            WORK_[oWORK+1] = complex(AVGH_[0])
            WORK_[oWORK+3] = complex(AVGORD_[0])
            WORK_[oWORK+2] = complex(HUSED_[0])
            WORK_[oWORK+162] = complex(HOLD_[0])
            WORK_[oWORK+164] = complex(RC_[0])
            WORK_[oWORK+165] = complex(RMAX_[0])
            WORK_[oWORK+204] = complex(TREND_[0])
            for J in range(1, 13):
                _r22 = range(1, 14)
                for I_[0] in _r22:
                    WORK_[oWORK+I_[0] + 4 + (J - 1)*13-1] = complex(EL[I_[0]+J*13-14])
                else: I_[0] = _r22.start + len(_r22)*_r22.step
            for J in range(1, 13):
                _r23 = range(1, 4)
                for I_[0] in _r23:
                    WORK_[oWORK+I_[0] + 168 + (J - 1)*3-1] = complex(TQ[I_[0]+J*3-4])
                else: I_[0] = _r23.start + len(_r23)*_r23.step
            if IWORK_[oIWORK+9] == 0:
                return
            BIG = 0.0
            IMXERR = 1
            _r24 = range(1, N + 1)
            for I_[0] in _r24:
                SIZE = abs(WORK_[oWORK+I_[0] + ISAVE1-1]/WORK_[oWORK+I_[0] + IYWT-1])
                if BIG < SIZE:
                    BIG = SIZE
                    IMXERR = I_[0]
            else: I_[0] = _r24.start + len(_r24)*_r24.step
            IWORK_[oIWORK+1] = IMXERR
            return
        if _p1 == 660:
            NSTATE_[oNSTATE] = JSTATE_[0]
            _r25 = range(1, N + 1)
            for I_[0] in _r25:
                Y_[oY+I_[0]] = WORK_[oWORK+I_[0]+250]
            else: I_[0] = _r25.start + len(_r25)*_r25.step
            if CONVRG_[0]:
                IWORK_[oIWORK+7] = 1
            else:
                IWORK_[oIWORK+7] = 0
            WORK_[oWORK+1] = complex(AVGH_[0])
            WORK_[oWORK+3] = complex(AVGORD_[0])
            WORK_[oWORK+2] = complex(HUSED_[0])
            WORK_[oWORK+162] = complex(HOLD_[0])
            WORK_[oWORK+164] = complex(RC_[0])
            WORK_[oWORK+165] = complex(RMAX_[0])
            WORK_[oWORK+204] = complex(TREND_[0])
            for J in range(1, 13):
                _r26 = range(1, 14)
                for I_[0] in _r26:
                    WORK_[oWORK+I_[0] + 4 + (J - 1)*13-1] = complex(EL[I_[0]+J*13-14])
                else: I_[0] = _r26.start + len(_r26)*_r26.step
            for J in range(1, 13):
                _r27 = range(1, 4)
                for I_[0] in _r27:
                    WORK_[oWORK+I_[0] + 168 + (J - 1)*3-1] = complex(TQ[I_[0]+J*3-4])
                else: I_[0] = _r27.start + len(_r27)*_r27.step
            return
        if _p1 == 670:
            RL1 = _pad(_io.sformat('(E16.8)', [T_[oT]]), 16)
            IERFLG_[oIERFLG] = 41
            xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['At T, ' + RL1 + ', the attempted step size has gone to ' + 'zero.  Often this occurs if the problem setup is incorrect.'], 0), _IERFLG, ([1], 0))
            NSTATE_[oNSTATE] = 12
            return
        if _p1 == 680:
            RL1 = _pad(_io.sformat('(E16.8)', [T_[oT]]), 16)
            IERFLG_[oIERFLG] = 42
            xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['At T, ' + RL1 + ', the step size has been reduced about 50 ' + 'times without advancing the solution.  Often this occurs ' + 'if the problem setup is incorrect.'], 0), _IERFLG, ([1], 0))
            NSTATE_[oNSTATE] = 12
            return
        if _p1 == 690:
            RL1 = _pad(_io.sformat('(E16.8)', [T_[oT]]), 16)
            IERFLG_[oIERFLG] = 43
            xermsg((['SLATEC'], 0), (['CDRIV3'], 0), (['At T, ' + RL1 + ', while solving A*YDOT = F, A is singular.'], 0), _IERFLG, ([1], 0))
            NSTATE_[oNSTATE] = 12
            return
        break
