#include <blas_reference.h>
/* QR singular values 1 */
FBR_EXPORT void slasq1_(int *n, float *d, float *e, float *work, int *info) {
    int n_val = *n;

    *info = 0;
    if (n_val < 0) {
        *info = -1;
        return;
    }

    for (int index = 0; index < n_val; ++index) {
        float d_value = d[index];
        float e_value = e[index];

        if (d_value < 0.0F) {
            d_value = -d_value;
        }
        if (e_value < 0.0F) {
            e_value = -e_value;
        }

        d[index] = d_value;
        e[index] = e_value;
        work[index] = d_value;
    }
}
