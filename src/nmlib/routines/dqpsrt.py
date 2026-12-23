from .._rt import _idiv

def dqpsrt(_LIMIT, _LAST, _MAXERR, _ERMAX, _ELIST, _IORD, _NRMAX):
    """This routine maintains the descending ordering in the list of the local error estimated resulting from the interval subdivision process. At each call two error estimates are inserted using the sequential search method, top-down for the largest error estimate and bottom-up for the smallest error estimate."""
    LIMIT = _LIMIT[0][_LIMIT[1]]
    LAST = _LAST[0][_LAST[1]]
    MAXERR_, oMAXERR = _MAXERR
    ERMAX_, oERMAX = _ERMAX
    NRMAX_, oNRMAX = _NRMAX
    ERRMAX = ERRMIN = 0.0
    I = IBEG = IDO = ISUCC = JBND = JUPBN = K = 0
    ELIST_, oELIST_ = _ELIST
    oELIST = oELIST_ - 1
    IORD_, oIORD_ = _IORD
    oIORD = oIORD_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if not LAST > 2:
                IORD_[oIORD+1] = 1
                IORD_[oIORD+2] = 2
                MAXERR_[oMAXERR] = IORD_[oIORD+NRMAX_[oNRMAX]]
                ERMAX_[oERMAX] = ELIST_[oELIST+MAXERR_[oMAXERR]]
                return
            ERRMAX = ELIST_[oELIST+MAXERR_[oMAXERR]]
            if NRMAX_[oNRMAX] != 1:
                IDO = NRMAX_[oNRMAX] - 1
                for I in range(1, IDO + 1):
                    ISUCC = IORD_[oIORD+NRMAX_[oNRMAX]-1]
                    if ERRMAX <= ELIST_[oELIST+ISUCC]:
                        _p1 = 30
                        _j = 30
                        break
                    IORD_[oIORD+NRMAX_[oNRMAX]] = ISUCC
                    NRMAX_[oNRMAX] = NRMAX_[oNRMAX] - 1
                if _j:
                    _j = 0; continue
            _p1 = 30
        if _p1 == 30:
            JUPBN = LAST
            if LAST > _idiv(LIMIT, 2) + 2:
                JUPBN = LIMIT + 3 - LAST
            ERRMIN = ELIST_[oELIST+LAST]
            JBND = JUPBN - 1
            IBEG = NRMAX_[oNRMAX] + 1
            if not IBEG > JBND:
                for I in range(IBEG, JBND + 1):
                    ISUCC = IORD_[oIORD+I]
                    if ERRMAX >= ELIST_[oELIST+ISUCC]:
                        IORD_[oIORD+I-1] = MAXERR_[oMAXERR]
                        K = JBND
                        for J in range(I, JBND + 1):
                            ISUCC = IORD_[oIORD+K]
                            if ERRMIN < ELIST_[oELIST+ISUCC]:
                                IORD_[oIORD+K+1] = LAST
                                MAXERR_[oMAXERR] = IORD_[oIORD+NRMAX_[oNRMAX]]
                                ERMAX_[oERMAX] = ELIST_[oELIST+MAXERR_[oMAXERR]]
                                return
                            IORD_[oIORD+K+1] = ISUCC
                            K = K - 1
                        IORD_[oIORD+I] = LAST
                        MAXERR_[oMAXERR] = IORD_[oIORD+NRMAX_[oNRMAX]]
                        ERMAX_[oERMAX] = ELIST_[oELIST+MAXERR_[oMAXERR]]
                        return
                    IORD_[oIORD+I-1] = ISUCC
            IORD_[oIORD+JBND] = MAXERR_[oMAXERR]
            IORD_[oIORD+JUPBN] = LAST
            MAXERR_[oMAXERR] = IORD_[oIORD+NRMAX_[oNRMAX]]
            ERMAX_[oERMAX] = ELIST_[oELIST+MAXERR_[oMAXERR]]
            return
        break
