from .._rt import _idiv

def dintrv(_XT, _LXT, _X, _ILO, _ILEFT, _MFLAG):
    """Compute the largest integer ILEFT in 1 .LE. ILEFT .LE. LXT such that XT(ILEFT) .LE. X where XT(*) is a subdivision of the X interval."""
    LXT = _LXT[0][_LXT[1]]
    X = _X[0][_X[1]]
    ILO_, oILO = _ILO
    ILEFT_, oILEFT = _ILEFT
    MFLAG_, oMFLAG = _MFLAG
    IHI = ISTEP = MIDDLE = 0
    XT_, oXT_ = _XT
    oXT = oXT_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IHI = ILO_[oILO] + 1
            if not IHI < LXT:
                if X >= XT_[oXT+LXT]:
                    MFLAG_[oMFLAG] = 1
                    ILEFT_[oILEFT] = LXT
                    return
                if LXT <= 1:
                    MFLAG_[oMFLAG] = -1
                    ILEFT_[oILEFT] = 1
                    return
                ILO_[oILO] = LXT - 1
                IHI = LXT
            if not X >= XT_[oXT+IHI]:
                if X >= XT_[oXT+ILO_[oILO]]:
                    MFLAG_[oMFLAG] = 0
                    ILEFT_[oILEFT] = ILO_[oILO]
                    return
                ISTEP = 1
                while True:
                    IHI = ILO_[oILO]
                    ILO_[oILO] = IHI - ISTEP
                    if not ILO_[oILO] <= 1:
                        if X >= XT_[oXT+ILO_[oILO]]:
                            _p1 = 70
                            _j = 70
                            break
                        ISTEP = ISTEP*2
                        continue
                    break
                if _j:
                    _j = 0; continue
                ILO_[oILO] = 1
                if X < XT_[oXT+1]:
                    MFLAG_[oMFLAG] = -1
                    ILEFT_[oILEFT] = 1
                    return
            else:
                ISTEP = 1
                while True:
                    ILO_[oILO] = IHI
                    IHI = ILO_[oILO] + ISTEP
                    if not IHI >= LXT:
                        if X < XT_[oXT+IHI]:
                            _p1 = 70
                            _j = 70
                            break
                        ISTEP = ISTEP*2
                        continue
                    break
                if _j:
                    _j = 0; continue
                if X >= XT_[oXT+LXT]:
                    MFLAG_[oMFLAG] = 1
                    ILEFT_[oILEFT] = LXT
                    return
                IHI = LXT
            _p1 = 70
        if _p1 == 70:
            MIDDLE = _idiv(ILO_[oILO] + IHI, 2)
            if MIDDLE == ILO_[oILO]:
                MFLAG_[oMFLAG] = 0
                ILEFT_[oILEFT] = ILO_[oILO]
                return
            if not X < XT_[oXT+MIDDLE]:
                ILO_[oILO] = MIDDLE
                _p1 = 70
                continue
            IHI = MIDDLE
            _p1 = 70
            continue
        break
