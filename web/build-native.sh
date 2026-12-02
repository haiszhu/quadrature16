#!/usr/bin/env bash
# Native gfortran build of the web examples.
# Usage: build-native.sh   -> build/native/lap_convergence, build/native/lap_field
set -e
WEB=$(cd "$(dirname "$0")" && pwd)
SRC="$WEB/../src"
B="$WEB/build/native"; mkdir -p "$B/lib"
FF=(-O3 -fdefault-integer-8 -frecursive -ffp-contract=off -fno-unsafe-math-optimizations -fprotect-parens -J "$B" -I "$B")
gfortran "${FF[@]}" -c "$SRC/quadrature16_utils.f90" -o "$B/lib/quadrature16_utils.o"
gfortran "${FF[@]}" -cpp -c "$SRC/quadrature16_mid.f90" -o "$B/lib/quadrature16_mid.o"
for f in "$SRC"/quad[SD]*_w16.f90 "$SRC/quadrature16.f90"; do
  gfortran "${FF[@]}" -c "$f" -o "$B/lib/$(basename "${f%.f90}").o"
done
gfortran "${FF[@]}" -c "$WEB/fortran/blas_lapack.f90" -o "$B/lib/blas_lapack.o"
gfortran "${FF[@]}" -c "$WEB/fortran/lap_demo_mod.f90" -o "$B/lib/lap_demo_mod.o"
for prog in lap_convergence lap_field; do
  gfortran "${FF[@]}" -cpp -c "$WEB/fortran/$prog.f90" -o "$B/$prog.o"
  gfortran -o "$B/$prog" "$B/$prog.o" "$B"/lib/*.o
  echo "built $B/$prog"
done
