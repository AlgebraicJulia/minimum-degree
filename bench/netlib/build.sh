#!/bin/sh
# Builds libamdnl.so from the netlib Fortran routines AMDEXA and AMDTRU (linalg/amd).
# Their licence restricts redistribution, so they are downloaded here, not kept in the
# repository. If the download fails, put amdexa.f and amdtru.f in this directory by hand.
# Default INTEGER is 8 bytes, so the routines use 64-bit integers like the other codes.
set -e
cd "$(dirname "$0")"
URL=${NETLIB_URL:-https://www.netlib.org/linalg/amd}
# curl runs without LD_LIBRARY_PATH: a julia module that puts Julia's own libcurl on it breaks https
for f in amdexa.f amdtru.f; do
  [ -f "$f" ] || env -u LD_LIBRARY_PATH curl -fsSL -o "$f" "$URL/$f" || { rm -f "$f"; echo "could not download $URL/$f"; exit 1; }
done
FC=${FC:-gfortran}
CC=${CC:-gcc}
$FC -O3 -march=native -fPIC -fdefault-integer-8 -c amdexa.f amdtru.f
$CC -O3 -march=native -fPIC -shared -fvisibility=hidden -o libamdnl.so amdnl.c amdexa.o amdtru.o -lgfortran -lm
echo "built netlib/libamdnl.so"
