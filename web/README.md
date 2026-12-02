# quadrature16 in WebAssembly

Two Laplace examples built on `examples/run_figure2_w16.m`, compiled from the Fortran sources with LFortran
(LLVM backend) to wasm32. They run in browser pages (`site/`) or with node.

- Convergence: error on the 21^3 interior grid of the MATLAB example, for the meshes k x 2k from 2 x 4 up
  to a chosen one (at most 8 x 16).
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
node build/wasm/lap_convergence.js 8        # sweep 2x4, 3x6, ..., 8x16
node build/wasm/lap_convergence.js 5 10     # one mesh
node build/wasm/lap_field.js 4 8            # mesh 4x8, prints u and u_exact at every target
python3 -m http.server 8000 -d site         # pages at http://localhost:8000
```

## Results (wasm32)

The two sources sit at distance 4 from the torus axis, 1 from the outer equator, as in
`examples/run_figure2_w16.m` (`src_radius` in `fortran/lap_demo_mod.f90`).

Convergence, max 8 x 16 (max error; native gfortran, the wasm values agree):

| mp x np | 2 x 4 | 3 x 6 | 4 x 8 | 5 x 10 | 6 x 12 | 7 x 14 | 8 x 16 |
|---|---|---|---|---|---|---|---|
| max err | 6.5e-4 | 8.1e-6 | 5.4e-8 | 2.9e-8 | 2.7e-8 | 1.2e-9 | 2.3e-11 |

The MATLAB example gives 5.423e-08 at 4 x 8, as here. From 4 x 8 to 6 x 12 the error is set by how well
the panels resolve the data near the sources; it depends on np, not mp (12 x 12 gives the same 2.7e-8 as
6 x 12). With src_radius = 5 the same sweep goes 4.8e-6, 4.5e-8, 2.3e-10, 7.8e-11, 1.0e-11, 4.8e-13,
2.0e-14. A wasm mesh takes about 10 s (2 x 4) to 45 s (8 x 16).

Interior field (node): 4 x 8, 4027 points, 14 s.
