# Numeric array identifiers

`ulmo.util.hashArray(A)` returns a string scalar of 32 lowercase hexadecimal
characters. The identifier depends on the array’s class, shape and exact
element bits. The function accepts real, dense arrays of `single`, `double` or any
built-in integer class, including empty arrays.

## Build and use

From the ULMO root, build the MEX file once per platform. You need a 64-bit
little-endian system and a MATLAB-supported C compiler. ULMO includes xxHash.

```matlab
addpath(genpath(pwd))
buildHashArray

A = [1, -2, 0.5; -0.25, 4, -8];
digest = ulmo.util.hashArray(A);
assert(digest == "5412b0a74ff7d560551b603374fd6032")
assert(ulmo.util.hashArray(A(:)) ~= digest)  % Same elements, different shape
```

## Identifier format

The [implementation](../tools/hashArray.c) uses non-cryptographic XXH3-128
with seed zero for both hashes.

1. Hash the raw little-endian element bytes in MATLAB column order.
2. Concatenate the NUL-terminated ASCII class name, `ndims(A)` and `size(A)`
   as little-endian `uint64` values, and the first hash as 16 big-endian bytes.
   Hash this sequence without padding.

Encode the final hash in big-endian hexadecimal order, retaining leading zeros.
