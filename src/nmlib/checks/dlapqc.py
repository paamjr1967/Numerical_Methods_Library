from .._rt import _common, _io
from ..routines.d1mach import d1mach
from ..routines.dcpplt import dcpplt
from .dfill import dfill
from .drmgen import drmgen
from ..routines.ds2y import ds2y
from ..routines.dsdbcg import dsdbcg
from ..routines.dsdcg import dsdcg
from ..routines.dsdcgn import dsdcgn
from ..routines.dsdcgs import dsdcgs
from ..routines.dsdgmr import dsdgmr
from ..routines.dsdomn import dsdomn
from ..routines.dsgs import dsgs
from ..routines.dsiccg import dsiccg
from ..routines.dsilur import dsilur
from ..routines.dsjac import dsjac
from ..routines.dslubc import dslubc
from ..routines.dslucn import dslucn
from ..routines.dslucs import dslucs
from ..routines.dslugm import dslugm
from ..routines.dsluom import dsluom
from .duterr import duterr

C_DSLBLK = _common('DSLBLK', 25)

def dlapqc(_LUN, _KPRINT, _IPASS):
    """Quick check for testing Sparse Linear Algebra Package (SLAP) Version 2.0.2."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    ERR_ = [0.0]
    TOL_ = [0.0]
    IERR_ = [0]
    ISYM_ = [0]
    ITER_ = [0]
    N_ = [0]
    NELT_ = [0]
    NFAIL_ = [0]
    DENS = FACTOR = 0.0
    ITMAX = ITOL = ITOLGM = IUNIT = K = KASE = LENIW = LENW = NELTMX = NMAX = NSAVE = 0
    A = [0.0]*800
    F = [0.0]*325
    RWORK = [0.0]*1300
    XITER = [0.0]*325
    IA = [0]*800
    IWORK = [0]*1300
    JA = [0]*800
    NELTMX = 500
    NMAX = 25
    LENIW = 1000
    LENW = 1000
    N_[0] = NMAX
    ITMAX = N_[0]
    FACTOR = 1.2
    if KPRINT < 3:
        IUNIT = 0
    else:
        IUNIT = LUN
    TOL_[0] = max(1000.0*d1mach(([3], 0)), 1e-06)
    NFAIL_[0] = 0
    for KASE in range(1, 4):
        if KASE == 1 or KASE == 2:
            ITOL = KASE
        if KASE == 3:
            ITOL = 11
        for ISYM_[0] in range(0, 2):
            if KPRINT >= 2:
                _io.write(LUN, "'1'/' Running tests with  N =',I3,',  KASE =',I2,                                    ',  ISYM =',I2", [N_[0], KASE, ISYM_[0]])
            drmgen(([NELTMX], 0), ([FACTOR], 0), (IERR_, 0), (N_, 0), (NELT_, 0), (ISYM_, 0), (IA, 0), (JA, 0), (A, 0), (F, 0), (C_DSLBLK, 0), (RWORK, 0), (IWORK, 0), (IWORK, N_[0]))
            if IERR_[0] != 0:
                _io.write(LUN, "/1X, 'DLAPQC -- Fatal error ', I1, ' generating ',                '*RANDOM* Matrix.'", [IERR_[0]])
                NFAIL_[0] = NFAIL_[0] + 1
            else:
                if ISYM_[0] == 0:
                    DENS = float(NELT_[0])/(N_[0]*N_[0])
                else:
                    DENS = float(2*NELT_[0])/(N_[0]*N_[0])
                if KPRINT >= 2:
                    _io.write(LUN, "/'                * RANDOM Matrix of size',I5,'*'               /'                ',                                              'Number of non-zeros & Density = ', I5,1P,D16.7", [N_[0], NELT_[0], DENS])
                    _io.write(LUN, "'                Error tolerance = ',1P,D16.7", [TOL_[0]])
                ds2y((N_, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0))
                if KPRINT >= 4:
                    _io.write(LUN, "/'  ***** SLAP Column Matrix *****'/                               ' Indx   ia   ja     a'/(1X,I4,1X,I4,1X,I4,1X,1P,D16.7)", [*[_x for K_i in range(1, NELT_[0] + 1) for _x in [K_i, IA[K_i-1], JA[K_i-1], A[K_i-1]]]])
                    dcpplt((N_, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), _LUN)
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSJAC ', ITOL, ISYM_[0]])
                dfill((N_, 0), (XITER, 0), ([0.0], 0))
                dsjac((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([2*ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                duterr((['DSJAC '], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSGS  ', ITOL, ISYM_[0]])
                dfill((N_, 0), (XITER, 0), ([0.0], 0))
                dsgs((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                duterr((['DSGS  '], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSILUR', ITOL, ISYM_[0]])
                dfill((N_, 0), (XITER, 0), ([0.0], 0))
                dsilur((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                duterr((['DSILUR'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if ISYM_[0] == 1:
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSDCG', ITOL, ISYM_[0]])
                    dfill((N_, 0), (XITER, 0), ([0.0], 0))
                    dsdcg((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    duterr((['DSDCG '], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if ISYM_[0] == 1:
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSICCG', ITOL, ISYM_[0]])
                    dfill((N_, 0), (XITER, 0), ([0.0], 0))
                    dsiccg((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    duterr((['DSICCG'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSDCGN', ITOL, ISYM_[0]])
                dfill((N_, 0), (XITER, 0), ([0.0], 0))
                dsdcgn((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                duterr((['DSDCGN'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSLUCN', ITOL, ISYM_[0]])
                dfill((N_, 0), (XITER, 0), ([0.0], 0))
                dslucn((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                duterr((['DSLUCN'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSDBCG', ITOL, ISYM_[0]])
                dfill((N_, 0), (XITER, 0), ([0.0], 0))
                dsdbcg((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                duterr((['DSDBCG'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSLUBC', ITOL, ISYM_[0]])
                dfill((N_, 0), (XITER, 0), ([0.0], 0))
                dslubc((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                duterr((['DSLUBC'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSDCGS', ITOL, ISYM_[0]])
                dfill((N_, 0), (XITER, 0), ([0.0], 0))
                dsdcgs((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                duterr((['DSDCGS'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['DSLUCS', ITOL, ISYM_[0]])
                dfill((N_, 0), (XITER, 0), ([0.0], 0))
                dslucs((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                duterr((['DSLUCS'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                for NSAVE in range(0, 4):
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1,' NSAVE = ',I2", ['DSDOMN', ITOL, ISYM_[0], NSAVE])
                    dfill((N_, 0), (XITER, 0), ([0.0], 0))
                    dsdomn((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([NSAVE], 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    duterr((['DSDOMN'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                for NSAVE in range(0, 4):
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1,' NSAVE = ',I2", ['DSLUOM', ITOL, ISYM_[0], NSAVE])
                    dfill((N_, 0), (XITER, 0), ([0.0], 0))
                    dsluom((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([NSAVE], 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    duterr((['DSLUOM'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                for NSAVE in range(5, 13):
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1,' NSAVE = ',I2", ['DSDGMR', ITOL, ISYM_[0], NSAVE])
                    dfill((N_, 0), (XITER, 0), ([0.0], 0))
                    ITOLGM = 0
                    dsdgmr((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([NSAVE], 0), ([ITOLGM], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    duterr((['DSDGMR'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                for NSAVE in range(5, 13):
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1,' NSAVE = ',I2", ['DSLUGM', ITOL, ISYM_[0], NSAVE])
                    dfill((N_, 0), (XITER, 0), ([0.0], 0))
                    dslugm((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([NSAVE], 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    duterr((['DSLUGM'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
    if NFAIL_[0] == 0:
        IPASS_[oIPASS] = 1
        if KPRINT >= 2:
            _io.write(LUN, "'--------- All double precision SLAP tests passed ',              '---------'", [])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "'*********',I3,' double precision SLAP tests failed ',            '*********'", [NFAIL_[0]])
    return
