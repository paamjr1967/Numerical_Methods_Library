from .._rt import _common, _rview, _stop
from ..routines.caxpy import caxpy
from ..routines.ccopy import ccopy
from ..routines.cdotc import cdotc
from ..routines.cdotu import cdotu
from ..routines.cswap import cswap
from ..routines.daxpy import daxpy
from ..routines.dcopy import dcopy
from ..routines.ddot import ddot
from ..routines.dqdota import dqdota
from ..routines.dqdoti import dqdoti
from ..routines.drot import drot
from ..routines.drotm import drotm
from ..routines.dsdot import dsdot
from ..routines.dswap import dswap
from .dtest import dtest
from ..routines.saxpy import saxpy
from ..routines.scopy import scopy
from ..routines.sdot import sdot
from ..routines.sdsdot import sdsdot
from ..routines.srot import srot
from ..routines.srotm import srotm
from ..routines.sswap import sswap
from .stest import stest

C_COMBLA = _common('COMBLA', 7)
DA = 0.3
DB = 0.25
DC = 0.8
DS = 0.6
CA = complex(0.4, -0.7)
SB = 0.1
SA = 0.3
SC = 0.8
SS = 0.6
EQ1 = [0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.8, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.0, -0.9, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.1, 0.0, 0.0, 0.0, 
    0.0, 0.0, -0.8, 3.8, 0.0, 0.0, 0.0, 0.0, 0.0, -0.9, 2.8, 0.0, 0.0, 0.0, 0.0, 0.0, 3.5, -0.4, 0.0, 0.0, 
    0.0, 0.0, 0.0, 0.6, 0.1, -0.5, 0.8, 0.0, 0.0, 0.0, -0.8, 3.8, -2.2, -1.2, 0.0, 0.0, 0.0, -0.9, 2.8, 
    -1.4, -1.3, 0.0, 0.0, 0.0, 3.5, -0.4, -2.2, 4.7, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.8, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.9, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 
    3.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.1, -0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.1, -3.0, 0.0, 0.0, 0.0, 
    0.0, -0.3, 0.1, -2.0, 0.0, 0.0, 0.0, 0.0, 3.3, 0.1, -2.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.1, -0.5, 0.8, 0.9, 
    -0.3, -0.4, -2.0, 0.1, 1.4, 0.8, 0.6, -0.3, -2.8, -1.8, 0.1, 1.3, 0.8, 0.0, -0.3, -1.9, 3.8, 0.1, -3.1, 
    0.8, 4.8, -0.3, -1.5, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.8, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.9, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.6, 0.1, -0.5, 0.0, 0.0, 0.0, 0.0, 4.8, 0.1, -3.0, 0.0, 0.0, 0.0, 0.0, 3.3, 0.1, -2.0, 0.0, 0.0, 0.0, 
    0.0, 2.1, 0.1, -2.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.1, -0.5, 0.8, 0.9, -0.3, -0.4, -1.6, 0.1, -2.2, 0.8, 
    5.4, -0.3, -2.8, -1.5, 0.1, -1.4, 0.8, 3.6, -0.3, -1.9, 3.7, 0.1, -2.2, 0.8, 3.6, -0.3, -1.5, 0.6, 0.0, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.8, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.9, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0, 
    -0.8, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.9, -0.8, 0.0, 0.0, 0.0, 0.0, 0.0, 3.5, 0.8, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.6, 0.1, -0.5, 0.8, 0.0, 0.0, 0.0, -0.8, -1.0, 1.4, -1.6, 0.0, 0.0, 0.0, -0.9, -0.8, 1.3, -1.6, 
    0.0, 0.0, 0.0, 3.5, 0.8, -3.1, 4.8, 0.0, 0.0, 0.0]
EQ2 = [0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.7, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 
    1.7, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -2.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, -0.9, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.7, -4.8, 0.0, 0.0, 0.0, 0.0, 0.0, 1.7, -0.7, 0.0, 0.0, 0.0, 0.0, 0.0, -2.6, 3.5, 0.0, 0.0, 0.0, 
    0.0, 0.0, 0.5, -0.9, 0.3, 0.7, 0.0, 0.0, 0.0, 0.7, -4.8, 3.0, 1.1, 0.0, 0.0, 0.0, 1.7, -0.7, -0.7, 2.3, 
    0.0, 0.0, 0.0, -2.6, 3.5, -0.7, -3.6, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 
    0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 
    0.0, 0.0, 0.0, 0.0, 0.7, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.7, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -2.6, 0.0, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.5, -0.9, 0.3, 0.0, 0.0, 0.0, 0.0, 4.0, -0.9, -0.3, 0.0, 0.0, 0.0, 0.0, -0.5, 
    -0.9, 1.5, 0.0, 0.0, 0.0, 0.0, -1.5, -0.9, -1.8, 0.0, 0.0, 0.0, 0.0, 0.5, -0.9, 0.3, 0.7, -0.6, 0.2, 
    0.8, 3.7, -0.9, -1.2, 0.7, -1.5, 0.2, 2.2, -0.3, -0.9, 2.1, 0.7, -1.6, 0.2, 2.0, -1.6, -0.9, -2.1, 0.7, 
    2.9, 0.2, -3.8, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 
    0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.7, 0.0, 0.0, 
    0.0, 0.0, 0.0, 0.0, 1.7, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -2.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, -0.9, 
    0.0, 0.0, 0.0, 0.0, 0.0, 4.0, -6.3, 0.0, 0.0, 0.0, 0.0, 0.0, -0.5, 0.3, 0.0, 0.0, 0.0, 0.0, 0.0, -1.5, 
    3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, -0.9, 0.3, 0.7, 0.0, 0.0, 0.0, 3.7, -7.2, 3.0, 1.7, 0.0, 0.0, 0.0, 
    -0.3, 0.9, -0.7, 1.9, 0.0, 0.0, 0.0, -1.6, 2.7, -0.7, -3.4, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.7, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.7, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.0, -2.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, -0.9, 0.3, 0.0, 0.0, 0.0, 0.0, 0.7, -0.9, 1.2, 0.0, 0.0, 
    0.0, 0.0, 1.7, -0.9, 0.5, 0.0, 0.0, 0.0, 0.0, -2.6, -0.9, -1.3, 0.0, 0.0, 0.0, 0.0, 0.5, -0.9, 0.3, 0.7, 
    -0.6, 0.2, 0.8, 0.7, -0.9, 1.2, 0.7, -1.5, 0.2, 1.6, 1.7, -0.9, 0.5, 0.7, -1.6, 0.2, 2.4, -2.6, -0.9, 
    -1.3, 0.7, 2.9, 0.2, -4.0]
INCXS = [1, 2, -2, -1]
INCYS = [1, -2, 1, -2]
LENS = [1, 1, 2, 4, 1, 1, 3, 7]
NS = [0, 1, 2, 4]
SSIZE1 = [0.0, 0.3, 1.6, 3.2]
SSIZE2 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.17, 1.17, 1.17, 1.17, 1.17, 
    1.17, 1.17, 1.17, 1.17, 1.17, 1.17, 1.17, 1.17, 1.17]
ST7B = [0.1, 0.4, 0.31, 0.72, 0.1, 0.4, 0.03, 0.95, 0.1, 0.4, -0.69, -0.64, 0.1, 0.4, 0.43, 1.37]
SSIZE3 = [0.1, 0.4, 1.7, 3.3]
DX1 = [0.6, 0.1, -0.5, 0.8, 0.9, -0.3, -0.4]
DY1 = [0.5, -0.9, 0.3, 0.7, -0.6, 0.2, 0.8]
DT7 = [0.0, 0.3, 0.21, 0.62, 0.0, 0.3, -0.07, 0.85, 0.0, 0.3, -0.79, -0.74, 0.0, 0.3, 0.33, 1.27]
DT8 = [0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.68, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.68, -0.87, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.68, -0.87, 0.15, 0.94, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.68, 0.0, 0.0, 0.0, 
    0.0, 0.0, 0.0, 0.35, -0.9, 0.48, 0.0, 0.0, 0.0, 0.0, 0.38, -0.9, 0.57, 0.7, -0.75, 0.2, 0.98, 0.5, 0.0, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.68, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.35, -0.72, 0.0, 0.0, 0.0, 0.0, 0.0, 0.38, 
    -0.63, 0.15, 0.88, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.68, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.68, -0.9, 0.33, 0.0, 0.0, 0.0, 0.0, 0.68, -0.9, 0.33, 0.7, -0.75, 0.2, 1.04]
DX2 = [1.0, 0.01, 0.02, 1.0, 0.06, 2.0, 1.0]
DY2 = [1.0, 0.04, -0.03, -1.0, 0.05, 3.0, -1.0]
DT2 = [0.25, 1.25, 1.2504, 0.2498, 0.25, 1.25, 0.24, 0.2492, 0.25, 1.25, 0.31, 0.2518, 0.25, 1.25, 1.2497, 
    0.2507, 0.0, 2.0, 2.0008, -0.0004, 0.0, 2.0, -0.02, -0.0016, 0.0, 2.0, 0.12, 0.0036, 0.0, 2.0, 1.9994, 
    0.0014]
DPAR = [-2.0, 0.0, 0.0, 0.0, 0.0, -1.0, 2.0, -3.0, -4.0, 5.0, 0.0, 0.0, 2.0, -3.0, 0.0, 1.0, 5.0, 2.0, 0.0, 
    -4.0]
DT10X = [0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, -0.9, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.5, -0.9, 0.3, 0.7, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.0, 0.3, 0.1, 0.5, 0.0, 0.0, 0.0, 0.0, 0.8, 0.1, -0.6, 0.8, 0.3, -0.3, 0.5, 0.6, 0.0, 0.0, 0.0, 
    0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.9, 0.1, 0.5, 0.0, 0.0, 0.0, 0.0, 0.7, 0.1, 0.3, 
    0.8, -0.9, -0.3, 0.5, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.3, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.3, -0.6, 0.8, 0.0, 0.0, 0.0]
DT10Y = [0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.1, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.6, 0.1, -0.5, 0.8, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.0, -0.5, -0.9, 0.6, 0.0, 0.0, 0.0, 0.0, -0.4, -0.9, 0.9, 0.7, -0.5, 0.2, 0.6, 0.5, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.5, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, -0.4, 0.9, -0.5, 0.6, 
    0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.6, -0.9, 0.1, 
    0.0, 0.0, 0.0, 0.0, 0.6, -0.9, 0.1, 0.7, -0.5, 0.2, 0.8]
DSIZE1 = [0.0, 0.3, 1.6, 3.2]
DSIZE2 = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.17, 1.17, 1.17, 1.17, 1.17, 1.17, 1.17]
DT9X = [0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.78, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.78, -0.46, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.78, -0.46, -0.22, 1.06, 0.0, 0.0, 0.0, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.78, 0.0, 0.0, 0.0, 
    0.0, 0.0, 0.0, 0.66, 0.1, -0.1, 0.0, 0.0, 0.0, 0.0, 0.96, 0.1, -0.76, 0.8, 0.9, -0.3, -0.02, 0.6, 0.0, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.78, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -0.06, 0.1, -0.1, 0.0, 0.0, 0.0, 0.0, 0.9, 
    0.1, -0.22, 0.8, 0.18, -0.3, -0.02, 0.6, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.78, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.78, 0.26, 0.0, 0.0, 0.0, 0.0, 0.0, 0.78, 0.26, -0.76, 1.12, 0.0, 0.0, 0.0]
DT9Y = [0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.04, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.04, -0.78, 0.0, 0.0, 0.0, 0.0, 
    0.0, 0.04, -0.78, 0.54, 0.08, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.04, 0.0, 0.0, 0.0, 
    0.0, 0.0, 0.0, 0.7, -0.9, -0.12, 0.0, 0.0, 0.0, 0.0, 0.64, -0.9, -0.3, 0.7, -0.18, 0.2, 0.28, 0.5, 0.0, 
    0.0, 0.0, 0.0, 0.0, 0.0, 0.04, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.7, -1.08, 0.0, 0.0, 0.0, 0.0, 0.0, 0.64, 
    -1.26, 0.54, 0.2, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.04, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 
    0.04, -0.9, 0.18, 0.0, 0.0, 0.0, 0.0, 0.04, -0.9, 0.18, 0.7, -0.18, 0.2, 0.16]
CX1 = [complex(0.7, -0.8), complex(-0.4, -0.7), complex(-0.1, -0.9), complex(0.2, -0.8), complex(-0.9, -0.4), 
    complex(0.1, 0.4), complex(-0.6, 0.6)]
CY1 = [complex(0.6, -0.6), complex(-0.9, 0.5), complex(0.7, -0.6), complex(0.1, -0.5), complex(-0.1, -0.2), 
    complex(-0.5, -0.3), complex(0.8, -0.7)]
CT6 = [complex(0.0, 0.0), complex(0.9, 0.06), complex(0.91, -0.77), complex(1.8, -0.1), complex(0.0, 0.0), 
    complex(0.9, 0.06), complex(1.45, 0.74), complex(0.2, 0.9), complex(0.0, 0.0), complex(0.9, 0.06), 
    complex(-0.55, 0.23), complex(0.83, -0.39), complex(0.0, 0.0), complex(0.9, 0.06), complex(1.04, 0.79), 
    complex(1.95, 1.22)]
CT7 = [complex(0.0, 0.0), complex(-0.06, -0.9), complex(0.65, -0.47), complex(-0.34, -1.22), complex(0.0, 0.0), 
    complex(-0.06, -0.9), complex(-0.59, -1.46), complex(-1.04, -0.04), complex(0.0, 0.0), 
    complex(-0.06, -0.9), complex(-0.83, 0.59), complex(0.07, -0.37), complex(0.0, 0.0), 
    complex(-0.06, -0.9), complex(-0.76, -1.15), complex(-1.33, -1.82)]
CT8 = [complex(0.6, -0.6), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.32, -1.41), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.32, -1.41), 
    complex(-1.55, 0.5), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.32, -1.41), complex(-1.55, 0.5), complex(0.03, -0.89), 
    complex(-0.38, -0.96), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.6, -0.6), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.32, -1.41), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(-0.07, -0.89), complex(-0.9, 0.5), 
    complex(0.42, -1.41), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.78, 0.06), complex(-0.9, 0.5), complex(0.06, -0.13), complex(0.1, -0.5), 
    complex(-0.77, -0.49), complex(-0.5, -0.3), complex(0.52, -1.51), complex(0.6, -0.6), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.32, -1.41), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(-0.07, -0.89), complex(-1.18, -0.31), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.78, 0.06), 
    complex(-1.54, 0.97), complex(0.03, -0.89), complex(-0.18, -1.31), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.6, -0.6), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.32, -1.41), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.32, -1.41), complex(-0.9, 0.5), complex(0.05, -0.6), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.32, -1.41), complex(-0.9, 0.5), complex(0.05, -0.6), 
    complex(0.1, -0.5), complex(-0.77, -0.49), complex(-0.5, -0.3), complex(0.32, -1.16)]
CSIZE1 = [complex(0.0, 0.0), complex(0.9, 0.9), complex(1.63, 1.73), complex(2.9, 2.78)]
CSIZE2 = [complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(1.54, 1.54), complex(1.54, 1.54), complex(1.54, 1.54), 
    complex(1.54, 1.54), complex(1.54, 1.54), complex(1.54, 1.54), complex(1.54, 1.54)]
CT10X = [complex(0.7, -0.8), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.6, -0.6), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.6, -0.6), 
    complex(-0.9, 0.5), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.6, -0.6), complex(-0.9, 0.5), complex(0.7, -0.6), complex(0.1, -0.5), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.7, -0.8), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.6, -0.6), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.7, -0.6), complex(-0.4, -0.7), complex(0.6, -0.6), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.8, -0.7), 
    complex(-0.4, -0.7), complex(-0.1, -0.2), complex(0.2, -0.8), complex(0.7, -0.6), complex(0.1, 0.4), 
    complex(0.6, -0.6), complex(0.7, -0.8), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.6, -0.6), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(-0.9, 0.5), complex(-0.4, -0.7), complex(0.6, -0.6), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.1, -0.5), complex(-0.4, -0.7), complex(0.7, -0.6), 
    complex(0.2, -0.8), complex(-0.9, 0.5), complex(0.1, 0.4), complex(0.6, -0.6), complex(0.7, -0.8), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.6, -0.6), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.6, -0.6), complex(0.7, -0.6), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.6, -0.6), complex(0.7, -0.6), complex(-0.1, -0.2), complex(0.8, -0.7), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0)]
CT10Y = [complex(0.6, -0.6), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.7, -0.8), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.7, -0.8), 
    complex(-0.4, -0.7), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.7, -0.8), complex(-0.4, -0.7), complex(-0.1, -0.9), complex(0.2, -0.8), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.6, -0.6), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.7, -0.8), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(-0.1, -0.9), complex(-0.9, 0.5), complex(0.7, -0.8), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(-0.6, 0.6), 
    complex(-0.9, 0.5), complex(-0.9, -0.4), complex(0.1, -0.5), complex(-0.1, -0.9), complex(-0.5, -0.3), 
    complex(0.7, -0.8), complex(0.6, -0.6), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.7, -0.8), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(-0.1, -0.9), complex(0.7, -0.8), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(-0.6, 0.6), complex(-0.9, -0.4), complex(-0.1, -0.9), 
    complex(0.7, -0.8), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.6, -0.6), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.7, -0.8), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.7, -0.8), complex(-0.9, 0.5), 
    complex(-0.4, -0.7), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), complex(0.0, 0.0), 
    complex(0.7, -0.8), complex(-0.9, 0.5), complex(-0.4, -0.7), complex(0.1, -0.5), complex(-0.1, -0.9), 
    complex(-0.5, -0.3), complex(0.2, -0.8)]

def check2(_SFAC, _SDFAC, _DFAC, _DQFAC, _KPRINT):
    """(UNKNOWN)"""
    SFAC = _SFAC[0][_SFAC[1]]
    SDFAC = _SDFAC[0][_SDFAC[1]]
    DFAC = _DFAC[0][_DFAC[1]]
    DQFAC = _DQFAC[0][_DQFAC[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    KI = MX = MY = KN = KSIZE = LENX = LENY = I = J = KNI = KPAR = 0
    SX = [0.0]*307
    SY = [0.0]*307
    STX = [0.0]*307
    STY = [0.0]*307
    SSIZE = [0.0]*307
    QC = [0.0]*330
    SPARAM = [0.0]*305
    DX = [0.0]*307
    DY = [0.0]*307
    DPARAM = [0.0]*305
    DSIZE = [0.0]*307
    DTX = [0.0]*307
    DTY = [0.0]*307
    CX = [complex(0.0, 0.0)]*307
    CY = [complex(0.0, 0.0)]*307
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            for KI in range(1, 5):
                C_COMBLA[3] = INCXS[KI-1]
                C_COMBLA[4] = INCYS[KI-1]
                MX = abs(C_COMBLA[3])
                MY = abs(C_COMBLA[4])
                for KN in range(1, 5):
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            C_COMBLA[2] = NS[KN-1]
                            KSIZE = min(2, KN)
                            LENX = LENS[KN+MX*4-5]
                            LENY = LENS[KN+MY*4-5]
                            for I in range(1, 8):
                                SX[I-1] = DX1[I-1]
                                SY[I-1] = DY1[I-1]
                                DX[I-1] = DX1[I-1]
                                DY[I-1] = DY1[I-1]
                                CX[I-1] = CX1[I-1]
                                CY[I-1] = CY1[I-1]
                            _t3 = C_COMBLA[1]
                            if _t3 == 1:
                                _p2 = 10
                                continue
                            if _t3 == 2:
                                _p2 = 20
                                continue
                            if _t3 == 3:
                                _p2 = 30
                                continue
                            if _t3 == 4:
                                _p2 = 40
                                continue
                            if _t3 == 5:
                                _p2 = 50
                                continue
                            if _t3 == 6:
                                _p2 = 60
                                continue
                            if _t3 == 7:
                                _p2 = 70
                                continue
                            if _t3 == 8:
                                _p2 = 80
                                continue
                            if _t3 == 9:
                                _p2 = 90
                                continue
                            if _t3 == 10:
                                _p2 = 100
                                continue
                            if _t3 == 11:
                                _p2 = 110
                                continue
                            if _t3 == 12:
                                _p1 = 999
                                _j = 999
                                break
                            if _t3 == 13:
                                _p1 = 999
                                _j = 999
                                break
                            if _t3 == 14:
                                _p2 = 140
                                continue
                            if _t3 == 15:
                                _p2 = 150
                                continue
                            if _t3 == 16:
                                _p1 = 999
                                _j = 999
                                break
                            if _t3 == 17:
                                _p1 = 999
                                _j = 999
                                break
                            if _t3 == 18:
                                _p2 = 180
                                continue
                            if _t3 == 19:
                                _p2 = 190
                                continue
                            if _t3 == 20:
                                _p2 = 200
                                continue
                            if _t3 == 21:
                                _p2 = 210
                                continue
                            if _t3 == 22:
                                _p2 = 220
                                continue
                            if _t3 == 23:
                                _p2 = 230
                                continue
                            if _t3 == 24:
                                _p2 = 240
                                continue
                            if _t3 == 25:
                                _p2 = 250
                                continue
                            _p2 = 10
                        if _p2 == 10:
                            stest(([1], 0), ([sdot((C_COMBLA, 2), (SX, 0), (C_COMBLA, 3), (SY, 0), (C_COMBLA, 4))], 0), ([DT7[KN+KI*4-5]], 0), (SSIZE1, KN-1), _SFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 20:
                            stest(([1], 0), ([dsdot((C_COMBLA, 2), (SX, 0), (C_COMBLA, 3), (SY, 0), (C_COMBLA, 4))], 0), ([DT7[KN+KI*4-5]], 0), (SSIZE1, KN-1), _SFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 30:
                            stest(([1], 0), ([sdsdot((C_COMBLA, 2), ([SB], 0), (SX, 0), (C_COMBLA, 3), (SY, 0), (C_COMBLA, 4))], 0), (ST7B, KN+KI*4-5), (SSIZE3, KN-1), _SFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 40:
                            dtest(([1], 0), ([ddot((C_COMBLA, 2), (DX, 0), (C_COMBLA, 3), (DY, 0), (C_COMBLA, 4))], 0), (DT7, KN+KI*4-5), (DSIZE1, KN-1), _DFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 50:
                            C_COMBLA[5] = 1
                            dtest(([1], 0), ([dqdoti((C_COMBLA, 2), ([DB], 0), (QC, 0), (DX2, 0), (C_COMBLA, 3), (DY2, 0), (C_COMBLA, 4))], 0), (DT2, KN+KI*4-5), (DT2, KN+KI*4-5), _DQFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 60:
                            C_COMBLA[5] = 1
                            dtest(([1], 0), ([dqdoti((C_COMBLA, 2), ([DB], 0), (QC, 0), (DX2, 0), (C_COMBLA, 3), (DY2, 0), (C_COMBLA, 4))], 0), (DT2, KN+KI*4-5), (DT2, KN+KI*4-5), _DQFAC, _KPRINT)
                            C_COMBLA[5] = 2
                            dtest(([1], 0), ([dqdota((C_COMBLA, 2), ([-DB], 0), (QC, 0), (DX2, 0), (C_COMBLA, 3), (DY2, 0), (C_COMBLA, 4))], 0), (DT2, KN+KI*4+11), (DT2, KN+KI*4+11), _DQFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 70:
                            stest(([2], 0), _rview([cdotc((C_COMBLA, 2), (CX, 0), (C_COMBLA, 3), (CY, 0), (C_COMBLA, 4))], 0), _rview(CT6, KN+KI*4-5), _rview(CSIZE1, KN-1), _SFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 80:
                            stest(([2], 0), _rview([cdotu((C_COMBLA, 2), (CX, 0), (C_COMBLA, 3), (CY, 0), (C_COMBLA, 4))], 0), _rview(CT7, KN+KI*4-5), _rview(CSIZE1, KN-1), _SFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 90:
                            saxpy((C_COMBLA, 2), ([SA], 0), (SX, 0), (C_COMBLA, 3), (SY, 0), (C_COMBLA, 4))
                            for J in range(1, LENY + 1):
                                STY[J-1] = DT8[J+KN*7+KI*28-36]
                            stest(([LENY], 0), (SY, 0), (STY, 0), (SSIZE2, KSIZE*14-14), _SFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 100:
                            daxpy((C_COMBLA, 2), ([DA], 0), (DX, 0), (C_COMBLA, 3), (DY, 0), (C_COMBLA, 4))
                            dtest(([LENY], 0), (DY, 0), (DT8, KN*7+KI*28-35), (DSIZE2, KSIZE*7-7), _DFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 110:
                            caxpy((C_COMBLA, 2), ([CA], 0), (CX, 0), (C_COMBLA, 3), (CY, 0), (C_COMBLA, 4))
                            stest(([2*LENY], 0), _rview(CY, 0), _rview(CT8, KN*7+KI*28-35), _rview(CSIZE2, KSIZE*7-7), _SFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 140:
                            for I in range(1, 8):
                                SX[I-1] = DX1[I-1]
                                SY[I-1] = DY1[I-1]
                                STX[I-1] = DT9X[I+KN*7+KI*28-36]
                                STY[I-1] = DT9Y[I+KN*7+KI*28-36]
                            srot((C_COMBLA, 2), (SX, 0), (C_COMBLA, 3), (SY, 0), (C_COMBLA, 4), ([SC], 0), ([SS], 0))
                            stest(([LENX], 0), (SX, 0), (STX, 0), (SSIZE2, KSIZE*14-14), _SFAC, _KPRINT)
                            stest(([LENY], 0), (SY, 0), (STY, 0), (SSIZE2, KSIZE*14-14), _SFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 150:
                            for I in range(1, 8):
                                DX[I-1] = DX1[I-1]
                                DY[I-1] = DY1[I-1]
                            drot((C_COMBLA, 2), (DX, 0), (C_COMBLA, 3), (DY, 0), (C_COMBLA, 4), ([DC], 0), ([DS], 0))
                            dtest(([LENX], 0), (DX, 0), (DT9X, KN*7+KI*28-35), (DSIZE2, KSIZE*7-7), _DFAC, _KPRINT)
                            dtest(([LENY], 0), (DY, 0), (DT9Y, KN*7+KI*28-35), (DSIZE2, KSIZE*7-7), _DFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 180:
                            KNI = KN + 4*(KI - 1)
                            for KPAR in range(1, 5):
                                for I in range(1, 8):
                                    SX[I-1] = DX1[I-1]
                                    SY[I-1] = DY1[I-1]
                                    STX[I-1] = EQ1[I+KPAR*7+KNI*28-36]
                                    STY[I-1] = EQ2[I+KPAR*7+KNI*28-36]
                                for I in range(1, 6):
                                    SPARAM[I-1] = DPAR[I+KPAR*5-6]
                                C_COMBLA[5] = int(SPARAM[0])
                                for I in range(1, LENX + 1):
                                    SSIZE[I-1] = STX[I-1]
                                if KPAR == 2 and KNI == 7:
                                    SSIZE[0] = 2.4
                                if KPAR == 3 and KNI == 8:
                                    SSIZE[4] = 1.8
                                srotm((C_COMBLA, 2), (SX, 0), (C_COMBLA, 3), (SY, 0), (C_COMBLA, 4), (SPARAM, 0))
                                stest(([LENX], 0), (SX, 0), (STX, 0), (SSIZE, 0), _SFAC, _KPRINT)
                                stest(([LENY], 0), (SY, 0), (STY, 0), (STY, 0), _SFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 190:
                            KNI = KN + 4*(KI - 1)
                            for KPAR in range(1, 5):
                                for I in range(1, 8):
                                    DX[I-1] = DX1[I-1]
                                    DY[I-1] = DY1[I-1]
                                    DTX[I-1] = EQ1[I+KPAR*7+KNI*28-36]
                                    DTY[I-1] = EQ2[I+KPAR*7+KNI*28-36]
                                for I in range(1, 6):
                                    DPARAM[I-1] = DPAR[I+KPAR*5-6]
                                C_COMBLA[5] = int(DPARAM[0])
                                for I in range(1, LENX + 1):
                                    DSIZE[I-1] = DTX[I-1]
                                if KPAR == 2 and KNI == 7:
                                    DSIZE[0] = 2.4
                                if KPAR == 3 and KNI == 8:
                                    DSIZE[4] = 1.8
                                drotm((C_COMBLA, 2), (DX, 0), (C_COMBLA, 3), (DY, 0), (C_COMBLA, 4), (DPARAM, 0))
                                dtest(([LENX], 0), (DX, 0), (DTX, 0), (DSIZE, 0), _DFAC, _KPRINT)
                                dtest(([LENY], 0), (DY, 0), (DTY, 0), (DTY, 0), _DFAC, _KPRINT)
                            _j = 500
                            break
                        if _p2 == 200:
                            for I in range(1, 8):
                                STY[I-1] = DT10Y[I+KN*7+KI*28-36]
                            scopy((C_COMBLA, 2), (SX, 0), (C_COMBLA, 3), (SY, 0), (C_COMBLA, 4))
                            stest(([LENY], 0), (SY, 0), (STY, 0), (SSIZE2, 0), ([1.0], 0), _KPRINT)
                            _j = 500
                            break
                        if _p2 == 210:
                            dcopy((C_COMBLA, 2), (DX, 0), (C_COMBLA, 3), (DY, 0), (C_COMBLA, 4))
                            dtest(([LENY], 0), (DY, 0), (DT10Y, KN*7+KI*28-35), (DSIZE2, 0), ([1.0], 0), _KPRINT)
                            _j = 500
                            break
                        if _p2 == 220:
                            ccopy((C_COMBLA, 2), (CX, 0), (C_COMBLA, 3), (CY, 0), (C_COMBLA, 4))
                            stest(([2*LENY], 0), _rview(CY, 0), _rview(CT10Y, KN*7+KI*28-35), (SSIZE2, 0), ([1.0], 0), _KPRINT)
                            _j = 500
                            break
                        if _p2 == 230:
                            sswap((C_COMBLA, 2), (SX, 0), (C_COMBLA, 3), (SY, 0), (C_COMBLA, 4))
                            for I in range(1, 8):
                                STX[I-1] = DT10X[I+KN*7+KI*28-36]
                                STY[I-1] = DT10Y[I+KN*7+KI*28-36]
                            stest(([LENX], 0), (SX, 0), (STX, 0), (SSIZE2, 0), ([1.0], 0), _KPRINT)
                            stest(([LENY], 0), (SY, 0), (STY, 0), (SSIZE2, 0), ([1.0], 0), _KPRINT)
                            _j = 500
                            break
                        if _p2 == 240:
                            dswap((C_COMBLA, 2), (DX, 0), (C_COMBLA, 3), (DY, 0), (C_COMBLA, 4))
                            dtest(([LENX], 0), (DX, 0), (DT10X, KN*7+KI*28-35), (DSIZE2, 0), ([1.0], 0), _KPRINT)
                            dtest(([LENY], 0), (DY, 0), (DT10Y, KN*7+KI*28-35), (DSIZE2, 0), ([1.0], 0), _KPRINT)
                            _j = 500
                            break
                        if _p2 == 250:
                            cswap((C_COMBLA, 2), (CX, 0), (C_COMBLA, 3), (CY, 0), (C_COMBLA, 4))
                            stest(([2*LENX], 0), _rview(CX, 0), _rview(CT10X, KN*7+KI*28-35), (SSIZE2, 0), ([1.0], 0), _KPRINT)
                            stest(([2*LENY], 0), _rview(CY, 0), _rview(CT10Y, KN*7+KI*28-35), (SSIZE2, 0), ([1.0], 0), _KPRINT)
                        break
                    if _j in (500,):
                        _j = 0; continue
                    if _j: break
                if _j: break
            if _j:
                _j = 0; continue
            return
        if _p1 == 999:
            _stop('CHECK2')
        break
