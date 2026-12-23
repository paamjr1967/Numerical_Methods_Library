from .._rt import _pow, log
from .ddot import ddot

TEN20 = 1e+20
TEN4 = 10000.0

def dcscal(_A, _NRDA, _NROW, _NCOL, _COLS, _COLSAV, _ROWS, _ROWSAV, _ANORM, _SCALES, _ISCALE, _IC):
    """Subsidiary to DBVSUP and DSUDS"""
    NRDA = _NRDA[0][_NRDA[1]]
    NROW = _NROW[0][_NROW[1]]
    NCOL = _NCOL[0][_NCOL[1]]
    ANORM_, oANORM = _ANORM
    ISCALE = _ISCALE[0][_ISCALE[1]]
    IC = _IC[0][_IC[1]]
    IP = J = K = 0
    ALOG2 = ASCALE = CS = P = S = 0.0
    A_, oA_ = _A
    s1A = NRDA
    oA = oA_ - s1A - 1
    COLS_, oCOLS_ = _COLS
    oCOLS = oCOLS_ - 1
    COLSAV_, oCOLSAV_ = _COLSAV
    oCOLSAV = oCOLSAV_ - 1
    ROWS_, oROWS_ = _ROWS
    oROWS = oROWS_ - 1
    ROWSAV_, oROWSAV_ = _ROWSAV
    oROWSAV = oROWSAV_ - 1
    SCALES_, oSCALES_ = _SCALES
    oSCALES = oSCALES_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if ISCALE == -1:
                if IC != 0:
                    for K in range(1, NCOL + 1):
                        COLS_[oCOLS+K] = ddot(_NROW, (A_, oA+K*s1A+1), ([1], 0), (A_, oA+K*s1A+1), ([1], 0))
                ASCALE = ANORM_[oANORM]/NCOL
                for K in range(1, NCOL + 1):
                    CS = COLS_[oCOLS+K]
                    if CS > TEN4*ASCALE or TEN4*CS < ASCALE:
                        _p1 = 60
                        _j = 60
                        break
                    if CS < 1.0/TEN20 or CS > TEN20:
                        _p1 = 60
                        _j = 60
                        break
                if _j:
                    _j = 0; continue
            for K in range(1, NCOL + 1):
                SCALES_[oSCALES+K] = 1.0
            return
        if _p1 == 60:
            ALOG2 = log(2.0)
            ANORM_[oANORM] = 0.0
            for K in range(1, NCOL + 1):
                CS = COLS_[oCOLS+K]
                if CS == 0.0:
                    SCALES_[oSCALES+K] = 1.0
                else:
                    P = log(CS)/ALOG2
                    IP = int(-(0.5*P))
                    S = _pow(2.0, IP)
                    SCALES_[oSCALES+K] = S
                    if IC != 1:
                        COLS_[oCOLS+K] = S*S*COLS_[oCOLS+K]
                        ANORM_[oANORM] = ANORM_[oANORM] + COLS_[oCOLS+K]
                        COLSAV_[oCOLSAV+K] = COLS_[oCOLS+K]
                    for J in range(1, NROW + 1):
                        A_[oA+J+K*s1A] = S*A_[oA+J+K*s1A]
            if IC == 0:
                return
            for K in range(1, NROW + 1):
                ROWS_[oROWS+K] = ddot(_NCOL, (A_, oA+K+s1A), _NRDA, (A_, oA+K+s1A), _NRDA)
                ROWSAV_[oROWSAV+K] = ROWS_[oROWS+K]
                ANORM_[oANORM] = ANORM_[oANORM] + ROWS_[oROWS+K]
            return
        break
