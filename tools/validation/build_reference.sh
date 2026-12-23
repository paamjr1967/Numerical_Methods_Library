#!/bin/sh
# Compile the original Fortran library as two shared objects used by compare.py:
#   fort/libslatec.so   default types (double-precision routines)
#   fort/libslatec8.so  REAL promoted to 64 bits (single-precision routines)
# usage: sh build_reference.sh /path/to/slatec/src
set -e
mkdir -p fort/so fort/so8
for d in fort fort/so fort/so8; do cp "$1"/*.f "$d"/; done
python3 declare_external.py      # keeps gfortran from replacing library functions by its own intrinsics
cp r1mach64.f fort/so8/r1mach.f; cp i1mach64.f fort/so8/i1mach.f
F="-c -fPIC -O1 -std=legacy -w -fno-automatic"
(cd fort/so && gfortran $F *.f && gfortran -shared -o ../libslatec.so *.o)
(cd fort/so8 && gfortran $F -fdefault-real-8 -fdefault-double-8 *.f && gfortran -shared -o ../libslatec8.so *.o)
