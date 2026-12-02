# quadrature16 in WebAssembly

Two Laplace examples built on `examples/run_figure2_w16.m`, compiled from the Fortran sources with LFortran
(LLVM backend) to wasm32. They run in browser pages (`site/`) or with node.

- Convergence: the study of `examples/run_figure2_w16_generic.m`, meshes p x p from 2 x 2 up to a chosen one,
  relative L2 error at the 40 targets on the circle of tube centres (GL26 evaluation per panel).
- Interior field: u at the 4027 interior targets of the MATLAB example, colored by error in a 3D view
  with the panels (as its figure 3).

## Files

- `fortran/lap_demo_mod.f90`: the shared solver. Torus a=2, b=1, mp x np GL16 panels; (I + AD) mu = 2g by
  GMRES (matrix-free, far field by direct summation); u = D mu at off-surface targets. Panel geometry is the
  Legendre interpolant of the node positions (no `compute_geometry_fit`).
- `fortran/lap_convergence.f90`, `fortran/lap_field.f90`: the two programs.
- `fortran/blas_lapack.f90`: dgemm, dgemv, dgesv, dgels, dgesvd, the only BLAS/LAPACK calls of quadrature16.
- `patches/quadrature16_mid-lfortran.patch`: 9 vector-subscript assignments of `src/quadrature16_mid.f90`
  written as loops; LFortran fails LLVM verification on them under `--realloc-lhs-arrays`.
- `build-lfortran.sh native|wasm`: one translation unit per program (LFortran declares EXTERNAL procedures
  as `() -> void` per object, which wasm rejects), `--fast --no-fast-math` (NaN checks stay valid).
- `build-native.sh`: gfortran build of both programs.
- `site/`: `index.html` + `app.js` (convergence), `field.html` + `field.js` (interior field), `worker.js` (runs a
  program in a fresh module instance in a Web Worker), `style.css`. `site/wasm/` is generated.

## Toolchain

LFortran 926b69b5c1 built with `-DWITH_TARGET_WASM=yes` (`EMSDK_PATH` pointing at an emsdk-layout shim for
Homebrew emscripten 7.0.1), node 26.

```bash
EM_CACHE=$HOME/.cache/lfortran-emscripten ./build-lfortran.sh wasm
node build/wasm/lap_convergence.js 8        # sweep 2x2, 3x3, ..., 8x8
node build/wasm/lap_convergence.js 5 10     # one mesh
node build/wasm/lap_field.js 4 8            # mesh 4x8, prints u and u_exact at every target
python3 -m http.server 8000 -d site         # pages at http://localhost:8000
```

## Results (wasm32)

The two sources sit at distance 4 from the torus axis, as in the MATLAB examples (`src_radius` in
`fortran/lap_demo_mod.f90`). As in `run_figure2_w16_generic.m`, each on-surface target gets its parameter
point relative to the source panel (panel offset, wrapped periodically) and h = 0.

Convergence, relative L2 error at the 40 targets (native gfortran; MATLAB `run_figure2_w16_generic`):

| p x p | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|
| here | 4.429e-4 | 2.504e-5 | 2.186e-6 | 3.947e-8 | 1.099e-9 | 1.125e-10 | 8.189e-13 | 2.051e-12 |
| MATLAB | 4.429e-4 | 2.504e-5 | 2.186e-6 | 3.947e-8 | 1.099e-9 | 1.125e-10 | 8.176e-13 | 2.046e-12 |

Interior field (node): 4 x 8, 4027 points, 14 s.
