#!/bin/sh
# usage: ./build.sh <rklib prefix> [program]
#   <rklib prefix>: the --prefix of `fpm install` (with include/ and lib/)
#   [program]:      the example to build (default: heat_example)
set -e
P=$1
PROG=${2:-heat_example}
FC=${FC:-gfortran}
CC=${CC:-cc}

$FC -O2 -I"$P/include" -c "$PROG".f90

if [ "$(uname)" = "Darwin" ]; then
    # the counter must be a dylib for dyld to apply its interposing
    $CC -O2 -dynamiclib -install_name @rpath/libmalloc_count.dylib \
        malloc_count.c -o libmalloc_count.dylib
    $FC "$PROG".o -L. -lmalloc_count -L"$P/lib" -lrklib \
        -Wl,-rpath,@executable_path -o "$PROG"
else
    $CC -O2 -c malloc_count.c
    $FC "$PROG".o malloc_count.o -L"$P/lib" -lrklib -o "$PROG"
fi
