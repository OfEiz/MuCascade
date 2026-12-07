# MuDirac crash on recent macOS (heap overflow in `shootPotentialLog`)

Symptom: `mudirac input.in` exits immediately with code 139 (or 133) and no `.xr.out`, even for the minimal
example in the MuDirac docs. Seen with commit `af28ef4` on macOS 27 (arm64), both with an old binary and a fresh build.

Cause: `Atom::Atom` always builds an `EConfPotential`. With no `electronic_config` (and in other cases where
the background grid has a single point) the grid has N = 1 point, but `shootPotentialLog` in
`lib/integrate.cpp` writes `V[1]` and `V[2]` unconditionally. Older allocators tolerated the
out-of-bounds write; the current macOS allocator aborts. AddressSanitizer:

```
heap-buffer-overflow in shootPotentialLog(...) integrate.cpp:280
  BkgGridPotential::initPotential potential.cpp:344
  EConfPotential::EConfPotential potential.cpp:439
  Atom::Atom atom.cpp:88
```

Fix (`tools/mudirac_integrate.patch`, apply in the MuDirac checkout with `patch -p1 < .../mudirac_integrate.patch`):

```cpp
  if (N < 1) return;
  V[0] = rho[0] / 6;
  if (N < 3) { for (int i = 1; i < N; ++i) V[i] = V[0]; return; }
```

With the patch, MuDirac reproduces the Cu-63 level table of the original session to the last printed digit.
The Galaxy service runs Linux and is not affected. Worth reporting upstream
(github.com/muon-spectroscopy-computational-project/mudirac).

# High-n states with an electron background (`tools/mudirac_highn.patch`)

MuDirac 1.0.1 fails to converge many screened states with n >= 10 and l >= 2 (with `electronic_config` set), and
sometimes returns a neighbouring eigenstate under the requested label. Causes and fixes:

1. Matching point. `shootDiracLog` matches the outward and inward solutions at the turning point of the bare
   potential V(r) = E, ignoring the centrifugal barrier. For high-l states this point lies far in the forbidden
   region, where the outward solution is dominated by the growing branch: the Q/P mismatch then has a pole instead of
   a zero at the eigenvalue and the Newton step never converges. The patch matches at the outer turning point of
   V + k(k+1)/(2 m r^2). The eigenvalue does not depend on the matching point: levels n <= 7 that converged before
   are reproduced exactly (Al, Fe; max difference 0.1 eV = print precision).
2. Starting energy. `convergeState` replaces the energy found by the node search with the bare hydrogenic energy,
   which with screening lies at the bottom of the search window. The patch keeps the node-search energy when an
   electron background is present.
3. Energy window. For screened l >= 2 states the search is bounded to [E_point, E_point + V_e(0)].
4. Grid. The outer radius is extended (3 x the Coulomb turning point), and the lower energy bound uses the
   state's own point-Coulomb energy, so high-n states are not skipped.
5. `devel_EdEscan` debug task: energy unit fixed (eV vs hartree) and Q/P mismatch written to EdEscan_err.dat.

`avcascade/mudirac.py` also checks every returned state by counting the nodes of P(r) (must be n - l - 1),
retries failed states with other settings (node_tol, damping, grid step, another E1 partner line), and checks that
E rises with n and that the fine-structure doublets are consistent.
