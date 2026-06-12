/* dzsum1 - Sum complex magnitudes. */
#include <stdint.h>

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT double dzsum1_(int *n, double _Complex *cx, int *incx) {
    int count = (n != NULL) ? *n : 0;
    int stride = (incx != NULL) ? *incx : 1;
    int index = 0;
    double sum = 0.0;

    if (count <= 0 || stride <= 0 || cx == NULL) {
        return 0.0;
    }

    for (int i = 0; i < count; ++i) {
        sum += cabs(cx[index]);
        index += stride;
    }

    return sum;
}

