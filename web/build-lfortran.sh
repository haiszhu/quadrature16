#!/usr/bin/env bash
# LFortran build of the web examples (lap_convergence, lap_field), each as ONE translation unit.
# Usage: build-lfortran.sh native|wasm [extra lfortran flags]
#   native -> build/lf-native/<prog>                 (LFortran LLVM backend, host)
#   wasm   -> build/wasm/<prog>.{js,wasm}            (wasm32-unknown-emscripten, emcc link, node)
#             site/wasm/<prog>.{js,wasm}             (same object, Web Worker build for the pages in site/)
# Why one unit: with separate objects LFortran declares every EXTERNAL procedure (dgemm, ...,
# prepare_quadSD_targets_w16) as () -> void in the caller, and the linked wasm fails validation.
# patches/quadrature16_mid-lfortran.patch: under --realloc-lhs-arrays (needed: mid assigns to unallocated
# allocatables) LFortran fails LLVM verification on sq_x(cols+node_order,k)=...; the patch writes the
# 9 such assignments as loops.
# The wasm objects keep no local paths: all.f90 is compiled by its relative name, and the LFortran runtime
# (src/libasr/runtime/lfortran_intrinsics.c) is compiled here with its source prefix mapped to lfortran/.
# Environment: LFORTRAN (default ~/git/lfortran/build/src/bin/lfortran), EMCC (default emcc).
set -e
T=${1:?native or wasm}; shift
WEB=$(cd "$(dirname "$0")" && pwd)
SRC="$WEB/../src"
LFORTRAN=${LFORTRAN:-$HOME/git/lfortran/build/src/bin/lfortran}
EMCC=${EMCC:-emcc}
B="$WEB/build/$([[ $T == wasm ]] && echo wasm || echo lf-native)"; mkdir -p "$B"
patch -s -o "$B/quadrature16_mid.f90" "$SRC/quadrature16_mid.f90" "$WEB/patches/quadrature16_mid-lfortran.patch"
FL=(-fdefault-integer-8 --implicit-interface --cpp --realloc-lhs-arrays --fast --no-fast-math
    --no-style-suggestions --no-warnings "$@")
LFROOT=$(cd "$(dirname "$LFORTRAN")/../../.." && pwd)
RT="$B/lfortran_runtime_wasm.o"
if [[ $T == wasm ]]; then
  "$EMCC" -O2 -DCOMPILE_TO_WASM -I"$LFROOT/src" -I"$LFROOT/build/src" -ffile-prefix-map="$LFROOT/=lfortran/" \
    -c "$LFROOT/src/libasr/runtime/lfortran_intrinsics.c" -o "$RT"
fi
LINK=(-sALLOW_MEMORY_GROWTH=1 -sINITIAL_MEMORY=256MB -sMAXIMUM_MEMORY=4GB -sSTACK_SIZE=64MB -sEXIT_RUNTIME=1)
for prog in lap_convergence lap_field; do
  P="$B/$prog"; mkdir -p "$P"
  cat "$SRC/quadrature16_utils.f90" "$B/quadrature16_mid.f90" "$SRC"/quad[SD]*_w16.f90 "$SRC/quadrature16.f90" \
      "$WEB/fortran/blas_lapack.f90" "$WEB/fortran/lap_demo_mod.f90" "$WEB/fortran/$prog.f90" > "$P/all.f90"
  if [[ $T == wasm ]]; then
    (cd "$P" && "$LFORTRAN" "${FL[@]}" -J . -I . --separate-compilation --target wasm32-unknown-emscripten \
      -c all.f90 -o all.o > compile.log 2>&1) || { tail -c 3000 "$P/compile.log"; exit 1; }
    "$EMCC" -O2 "$P/all.o" "$RT" -o "$B/$prog.js" -sENVIRONMENT=node -sNODERAWFS=1 "${LINK[@]}"
    mkdir -p "$WEB/site/wasm"
    factory=create$(echo "$prog" | awk -F_ '{for(i=1;i<=NF;i++) printf "%s%s", toupper(substr($i,1,1)), substr($i,2)}')
    "$EMCC" -O2 "$P/all.o" "$RT" -o "$WEB/site/wasm/$prog.js" -sENVIRONMENT=worker -sMODULARIZE=1 \
      -sEXPORT_NAME="$factory" "${LINK[@]}"
    echo "built $B/$prog.js (node) and site/wasm/$prog.js ($factory)"
  else
    "$LFORTRAN" "${FL[@]}" -J "$P" -I "$P" --separate-compilation -c "$P/all.f90" -o "$P/all.o" \
      > "$P/compile.log" 2>&1 || { tail -c 3000 "$P/compile.log"; exit 1; }
    "$LFORTRAN" "$P/all.o" -o "$B/$prog"
    echo "built $B/$prog"
  fi
done
