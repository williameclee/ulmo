# Numeric Array Identifiers

`ulmo.util.hashArray(A)` returns a string scalar of 32 lowercase hexadecimal
characters.
The identifier depends on the array's class, shape and exact element bits.
The function accepts real, dense arrays of `single`, `double` or any built-in integer class, including empty arrays.

## Build and Use

From the ULMO root, build the MEX file once per platform.
You need a 64-bit little-endian system and a MATLAB-supported C compiler.
ULMO includes xxHash.

```matlab
addpath(genpath(pwd))
buildHashArray

A = [1, -2, 0.5; -0.25, 4, -8];
digest = ulmo.util.hashArray(A);
assert(digest == "5412b0a74ff7d560551b603374fd6032")
assert(ulmo.util.hashArray(A(:)) ~= digest)  % Same elements, different shape
```

## Identifier Format

The [implementation](../tools/hashArray.c) uses non-cryptographic XXH3-128
with seed zero for both hashes.

1. Hash the raw little-endian element bytes in MATLAB column order.
2. Concatenate the NUL-terminated ASCII class name, `ndims(A)` and `size(A)`
   as little-endian `uint64` values, and the first hash as 16 big-endian bytes.
   Hash this sequence without padding.

Encode the final hash in big-endian hexadecimal order, retaining leading zeros.

## Slepian Cache Identifiers

`ulmo.slepian.kernelcp` saves the hash of its first output as the global netCDF attribute `kernel_hash`.
A new geographical basis records the same attribute for the full source kernel at the maximum degree, before taking the complement or selecting a degree range.
Circular caps have no source kernel.
For a centred cap, the hash identifies the full basis after rotation.

`ulmo.slepian.glmalpha` saves `slep_basis_hash` for the full basis in file order.
The basis hash is independent of the retained count.
The calculation preserves signs and order.

```matlab
gHash = ulmo.util.hashArray(G);
vHash = ulmo.util.hashArray(V);
slepBasisHash = ulmo.util.hashArray(uint8(char(gHash + vHash)));
```

To obtain the saved identifier and the number of modes to retain without
loading matrices or writing files, use

```matlab
[~, truncation, slepBasisHash] = prepareslepianbasis(region, L, "Shannon", ReadMetadataOnly=true);
```

If the file is missing, incomplete, or lacks the hash, all outputs are empty.
An ordinary read with saving enabled adds a missing hash once, reading the full array even for a subset request.
This preserves `date_created` and leaves unknown source kernels unspecified.

A complete basis remains usable after deleting its kernel.
If the two saved kernel hashes differ, the reader warns and reuses the basis.
Use `ForceNew=true` in `ulmo.slepian.glmalpha` to recompute both.
