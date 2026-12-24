#!/bin/sh
# Prepares the GSL 2.9 sources (GSL_HOME) for the translator and builds the reference C library in GSL_WORK.
# IEEE double arithmetic without extended precision and without fused operations, as in Python.
set -e
: "${GSL_HOME:?set GSL_HOME to the folder gsl-2.9}" "${GSL_WORK:=$PWD/gsl-work}"
HERE=$(cd "$(dirname "$0")" && pwd); GSL_HOME=$(cd "$GSL_HOME" && pwd); mkdir -p "$GSL_WORK/o"; GSL_WORK=$(cd "$GSL_WORK" && pwd); export GSL_HOME GSL_WORK
cd "$GSL_HOME"
[ -f config.h ] || { ./configure --no-create && ./config.status config.h; } > "$GSL_WORK/configure.log"
for k in HAVE_C99_INLINE HAVE_EXTENDED_PRECISION_REGISTERS HAVE_FMA HAVE_INLINE; do sed -i "s/^#define $k 1/#undef $k/" config.h; done
mkdir -p gslinc/gsl; for h in $(find . -name 'gsl_*.h' -not -path './gslinc/*' -not -path './gsl/*'); do ln -sf "$GSL_HOME/$h" gslinc/gsl/; done
python3 "$HERE/tus.py"
python3 -c "
import json, os
for f in json.load(open(os.environ['GSL_WORK'] + '/tus.json')) + ['test/results.c']: print(f)" | xargs -P 4 -I{} sh -c 'gcc -DHAVE_CONFIG_H -w -O2 -ffp-contract=off -fPIC -I. -Igslinc -I$(dirname {}) -Ispecfunc -c {} -o "$GSL_WORK/o/$(echo {} | tr / _).o" || echo "FAILED {}"'
gcc -shared -o "$GSL_WORK/libgsl.so" "$GSL_WORK"/o/*.o -lm
