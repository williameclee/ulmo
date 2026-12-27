/* Computes a 128-bit identifier for a real, dense MATLAB array.
 * Build with buildHashArray. Call as digest = ulmo.util.hashArray(A).
 */

#include "mex.h"
#include <stdint.h>
#include <string.h>

#define XXH_INLINE_ALL
#include "xxhash.h"

#if SIZE_MAX < UINT64_MAX || defined(MX_COMPAT_32)
#error "ulmo.util.hashArray requires the 64-bit MATLAB array API."
#endif

/* Use typed accessors so the input retains every bit in MATLAB column order. */
static const void *elementData(const mxArray *a)
{
    if (!mxIsSparse(a) && !mxIsComplex(a))
    {
        switch (mxGetClassID(a))
        {
        case mxDOUBLE_CLASS:
            return mxGetDoubles(a);
        case mxSINGLE_CLASS:
            return mxGetSingles(a);
        case mxINT8_CLASS:
            return mxGetInt8s(a);
        case mxUINT8_CLASS:
            return mxGetUint8s(a);
        case mxINT16_CLASS:
            return mxGetInt16s(a);
        case mxUINT16_CLASS:
            return mxGetUint16s(a);
        case mxINT32_CLASS:
            return mxGetInt32s(a);
        case mxUINT32_CLASS:
            return mxGetUint32s(a);
        case mxINT64_CLASS:
            return mxGetInt64s(a);
        case mxUINT64_CLASS:
            return mxGetUint64s(a);
        default:
            break;
        }
    }
    mexErrMsgIdAndTxt("ULMO:hashArray:InvalidArray",
                      "A must be a real, dense array of a built-in numeric class.");
    return NULL;
}

/* Hash the data (accessed by its pointer and length) */
static XXH128_canonical_t hashBytes(const void *data, size_t length)
{
    XXH128_canonical_t digest;
    XXH128_canonicalFromHash(&digest, XXH3_128bits(data, length));
    return digest;
}

static XXH128_canonical_t hashElements(const mxArray *a)
{
    const void *data = elementData(a);
    const size_t count = mxGetNumberOfElements(a);
    const size_t width = mxGetElementSize(a);
    if (count > SIZE_MAX / width)
    {
        mexErrMsgIdAndTxt("ULMO:hashArray:Size", "The array byte count exceeds size_t.");
    }

    // An empty array may have a null data pointer
    // Hash the empty byte sequence
    return hashBytes(count ? data : "", count * width);
}

/* The array is hashed in two passes:
 * 1. Inner hash: Hash the elements in the array
 * 2. Outer (final) hash: Hash the information of the array (dimension, size, class)
 *    plus the inner hash.
 */
static XXH128_canonical_t hashArray(const mxArray *a)
{
    // Checking that the storage layout must be little-endian
    const uint16_t one = 1;
    if (*(const unsigned char *)&one != 1)
    {
        mexErrMsgIdAndTxt("ULMO:hashArray:ByteOrder",
                          "ulmo.util.hashArray requires little-endian array storage.");
    }

    const XXH128_canonical_t inner = hashElements(a);

    // Get the metadata of the array (and the sizes of them) that will also enter the hashing
    const char *name = mxGetClassName(a);
    const size_t nameBytes = strlen(name) + 1;
    const uint64_t rank = mxGetNumberOfDimensions(a);
    const mwSize *shape = mxGetDimensions(a);
    const size_t fixedBytes = nameBytes + sizeof(rank) + sizeof(inner.digest);
    if (rank > (SIZE_MAX - fixedBytes) / sizeof(uint64_t))
    {
        mexErrMsgIdAndTxt("ULMO:hashArray:Size", "The array header exceeds size_t.");
    }

    // Allocate the metadata + inner hash
    const size_t length = fixedBytes + rank * sizeof(uint64_t);
    unsigned char *message = mxMalloc(length);
    // Fill in the metadata
    memcpy(message, name, nameBytes);
    memcpy(message + nameBytes, &rank, sizeof(rank));
    // Fill in the metadata - the sizes along each direction
    unsigned char *next = message + nameBytes + sizeof(rank);
    for (mwSize i = 0; i < rank; ++i)
    {
        const uint64_t extent = shape[i];
        memcpy(next, &extent, sizeof(extent));
        next += sizeof(extent);
    }
    // Copy the inner hash
    memcpy(next, inner.digest, sizeof(inner.digest));

    // Get the outer hash
    const XXH128_canonical_t outer = hashBytes(message, length);
    mxFree(message);
    return outer;
}

/* MATLAB entry point */
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    if (nrhs != 1 || nlhs > 1) // nrhs = nargin; nlhs = nargout
    {
        mexErrMsgIdAndTxt("ULMO:hashArray:Arguments", "Use digest = ulmo.util.hashArray(A).");
    }

    const XXH128_canonical_t hash = hashArray(prhs[0]); // prhs = varargin

    // Convert to hexadecimal
    static const char digits[] = "0123456789abcdef";
    char hex[2 * sizeof(hash.digest) + 1];
    for (size_t i = 0; i < sizeof(hash.digest); ++i)
    {
        hex[2 * i] = digits[hash.digest[i] >> 4];
        hex[2 * i + 1] = digits[hash.digest[i] & 15];
    }
    hex[sizeof(hex) - 1] = '\0';

    // Return a string scalar
    mxArray *row = mxCreateString(hex); // this is actually a char array
    mexCallMATLAB(1, plhs, 1, &row, "string"); // plhs = varargout; convert to string
    mxDestroyArray(row);
}
