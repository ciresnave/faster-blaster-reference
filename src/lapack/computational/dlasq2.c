#include <blas_reference.h>
/* QR singular values 2 */
FBR_EXPORT void dlasq2_(int *n, double *z, int *info) {
    int n_val = *n;

    *info = 0;
    if (n_val < 0) {
        *info = -1;
        return;
    }

    for (int index = 0; index < n_val; ++index) {
        if (z[index] < 0.0) {
            z[index] = -z[index];
        }
    }
}
