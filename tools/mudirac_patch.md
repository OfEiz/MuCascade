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
