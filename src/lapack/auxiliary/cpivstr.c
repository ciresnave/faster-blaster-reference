#include <blas_reference.h>

/*
 * CPIVSTR - Process/compress a pivot array.
 * Builds the permutation induced by IPIV and counts swaps.
 */
LAPACK_AUX FBR_EXPORT void cpivstr_(const int *n, const int *ipiv, int *perm, int *num_swaps) {
    if (!ipiv || !perm) {
        if (num_swaps) {
            *num_swaps = -1;
        }
        return;
    }

    const int nn = *n;
    if (nn <= 0) {
        if (num_swaps) {
            *num_swaps = 0;
        }
        return;
    }

    for (int i = 0; i < nn; ++i) {
        perm[i] = i + 1;
    }

    *num_swaps = 0;
    for (int i = 0; i < nn; ++i) {
        const int k = ipiv[i] - 1;
        if (k != i && k >= 0 && k < nn) {
            const int temp = perm[i];
            perm[i] = perm[k];
            perm[k] = temp;
            (*num_swaps)++;
        }
    }
}
