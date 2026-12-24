#!/bin/sh
# C to Python translation, catalogue and documentation.  Needs gcc and pycparser.  Usage: GSL_HOME=/path/gsl-2.9 GSL_WORK=/path/work ./translate.sh
set -e
HERE=$(cd "$(dirname "$0")" && pwd); SRC="$HERE/../../src"; export GSL_HOME GSL_WORK
sh "$HERE/prepare.sh"
for s in pp gen sig purp; do echo "== $s"; python3 "$HERE/$s.py" > "$GSL_WORK/$s.log"; tail -1 "$GSL_WORK/$s.log" | cut -c1-200; done
rm -rf "$SRC/nmlib/gsl"; cp -r "$GSL_WORK/out/gsl" "$SRC/nmlib/gsl"; cp "$GSL_HOME/COPYING" "$SRC/nmlib/gsl/COPYING"
python3 "$HERE/make_index.py" "$SRC"; python3 "$HERE/make_catalog.py" "$SRC"; python3 "$HERE/make_docs.py" "$SRC" "$GSL_HOME"
echo "Now run: python3 tools/gsl/compare.py src \$GSL_WORK/libgsl.so \$GSL_WORK/sig.json"
