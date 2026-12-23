from .._rt import _common, _io
from .outerr import outerr
from ..routines.r1mach import r1mach
from ..routines.scpplt import scpplt
from .srmgen import srmgen
from ..routines.ss2y import ss2y
from ..routines.ssdbcg import ssdbcg
from ..routines.ssdcg import ssdcg
from ..routines.ssdcgn import ssdcgn
from ..routines.ssdcgs import ssdcgs
from ..routines.ssdgmr import ssdgmr
from ..routines.ssdomn import ssdomn
from ..routines.ssgs import ssgs
from ..routines.ssiccg import ssiccg
from ..routines.ssilur import ssilur
from ..routines.ssjac import ssjac
from ..routines.sslubc import sslubc
from ..routines.sslucn import sslucn
from ..routines.sslucs import sslucs
from ..routines.sslugm import sslugm
from ..routines.ssluom import ssluom
from .vfill import vfill

C_SSLBLK = _common('SSLBLK', 25)

def slapqc(_LUN, _KPRINT, _IPASS):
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
    TOL_[0] = max(1000.0*r1mach(([3], 0)), 1e-06)
    NFAIL_[0] = 0
    for KASE in range(1, 4):
        if KASE == 1 or KASE == 2:
            ITOL = KASE
        if KASE == 3:
            ITOL = 11
        for ISYM_[0] in range(0, 2):
            if KPRINT >= 2:
                _io.write(LUN, "'1'/' Running tests with  N =',I3,',  KASE =',I2,                                    ',  ISYM =',I2", [N_[0], KASE, ISYM_[0]])
            srmgen(([NELTMX], 0), ([FACTOR], 0), (IERR_, 0), (N_, 0), (NELT_, 0), (ISYM_, 0), (IA, 0), (JA, 0), (A, 0), (F, 0), (C_SSLBLK, 0), (RWORK, 0), (IWORK, 0), (IWORK, N_[0]))
            if IERR_[0] != 0:
                _io.write(LUN, "/1X, 'SLAPQC -- Fatal error ', I1, ' generating ',                '*RANDOM* Matrix.'", [IERR_[0]])
                NFAIL_[0] = NFAIL_[0] + 1
            else:
                if ISYM_[0] == 0:
                    DENS = float(NELT_[0])/(N_[0]*N_[0])
                else:
                    DENS = float(2*NELT_[0])/(N_[0]*N_[0])
                if KPRINT >= 2:
                    _io.write(LUN, "/'                * RANDOM Matrix of size',I5,'*'               /'                ',                                              'Number of non-zeros & Density = ', I5,1P,E16.7", [N_[0], NELT_[0], DENS])
                    _io.write(LUN, "'                Error tolerance = ',1P,E16.7", [TOL_[0]])
                ss2y((N_, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0))
                if KPRINT >= 4:
                    _io.write(LUN, "/'  ***** SLAP Column Matrix *****'/                               ' Indx   ia   ja     a'/(1X,I4,1X,I4,1X,I4,1X,1P,E16.7)", [*[_x for K_i in range(1, NELT_[0] + 1) for _x in [K_i, IA[K_i-1], JA[K_i-1], A[K_i-1]]]])
                    scpplt((N_, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), _LUN)
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSJAC ', ITOL, ISYM_[0]])
                vfill((N_, 0), (XITER, 0), ([0.0], 0))
                ssjac((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([2*ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                outerr((['SSJAC '], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSGS  ', ITOL, ISYM_[0]])
                vfill((N_, 0), (XITER, 0), ([0.0], 0))
                ssgs((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                outerr((['SSGS  '], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSILUR', ITOL, ISYM_[0]])
                vfill((N_, 0), (XITER, 0), ([0.0], 0))
                ssilur((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                outerr((['SSILUR'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if ISYM_[0] == 1:
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSDCG', ITOL, ISYM_[0]])
                    vfill((N_, 0), (XITER, 0), ([0.0], 0))
                    ssdcg((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    outerr((['SSDCG '], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if ISYM_[0] == 1:
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSICCG', ITOL, ISYM_[0]])
                    vfill((N_, 0), (XITER, 0), ([0.0], 0))
                    ssiccg((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    outerr((['SSICCG'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSDCGN', ITOL, ISYM_[0]])
                vfill((N_, 0), (XITER, 0), ([0.0], 0))
                ssdcgn((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                outerr((['SSDCGN'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSLUCN', ITOL, ISYM_[0]])
                vfill((N_, 0), (XITER, 0), ([0.0], 0))
                sslucn((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                outerr((['SSLUCN'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSDBCG', ITOL, ISYM_[0]])
                vfill((N_, 0), (XITER, 0), ([0.0], 0))
                ssdbcg((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                outerr((['SSDBCG'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSLUBC', ITOL, ISYM_[0]])
                vfill((N_, 0), (XITER, 0), ([0.0], 0))
                sslubc((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                outerr((['SSLUBC'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSDCGS', ITOL, ISYM_[0]])
                vfill((N_, 0), (XITER, 0), ([0.0], 0))
                ssdcgs((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                outerr((['SSDCGS'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                if KPRINT >= 3:
                    _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1", ['SSLUCS', ITOL, ISYM_[0]])
                vfill((N_, 0), (XITER, 0), ([0.0], 0))
                sslucs((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                outerr((['SSLUCS'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                for NSAVE in range(0, 4):
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1,' NSAVE = ',I2", ['SSDOMN', ITOL, ISYM_[0], NSAVE])
                    vfill((N_, 0), (XITER, 0), ([0.0], 0))
                    ssdomn((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([NSAVE], 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    outerr((['SSDOMN'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                for NSAVE in range(0, 4):
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1,' NSAVE = ',I2", ['SSLUOM', ITOL, ISYM_[0], NSAVE])
                    vfill((N_, 0), (XITER, 0), ([0.0], 0))
                    ssluom((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([NSAVE], 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    outerr((['SSLUOM'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                for NSAVE in range(5, 13):
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1,' NSAVE = ',I2", ['SSDGMR', ITOL, ISYM_[0], NSAVE])
                    vfill((N_, 0), (XITER, 0), ([0.0], 0))
                    ITOLGM = 0
                    ssdgmr((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([NSAVE], 0), ([ITOLGM], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    outerr((['SSDGMR'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
                for NSAVE in range(5, 13):
                    if KPRINT >= 3:
                        _io.write(LUN, "/1X,A6,' : ITOL = ',I2,'   ISYM = ',I1,' NSAVE = ',I2", ['SSLUGM', ITOL, ISYM_[0], NSAVE])
                    vfill((N_, 0), (XITER, 0), ([0.0], 0))
                    sslugm((N_, 0), (F, 0), (XITER, 0), (NELT_, 0), (IA, 0), (JA, 0), (A, 0), (ISYM_, 0), ([NSAVE], 0), ([ITOL], 0), (TOL_, 0), ([ITMAX], 0), (ITER_, 0), (ERR_, 0), (IERR_, 0), ([IUNIT], 0), (RWORK, 0), ([LENW], 0), (IWORK, 0), ([LENIW], 0))
                    outerr((['SSLUGM'], 0), (IERR_, 0), _KPRINT, (NFAIL_, 0), _LUN, (ITER_, 0), (ERR_, 0))
    if NFAIL_[0] == 0:
        IPASS_[oIPASS] = 1
        if KPRINT >= 2:
            _io.write(LUN, "'--------- All single precision SLAP tests passed ',              '---------'", [])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "'*********',I3,' single precision SLAP tests failed ',            '*********'", [NFAIL_[0]])
    return
