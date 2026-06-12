/* icmax1 - Index of first maximum complex magnitude. */
#include <stdint.h>

#include <blas_reference.h>

LAPACK_AUX FBR_EXPORT int icmax1_(int *n, float _Complex *cx, int *incx) {
    int count = (n != NULL) ? *n : 0;
    int stride = (incx != NULL) ? *incx : 1;
    int index;
    int max_index = 1;
    float max_value;

    if (count < 1 || stride <= 0 || cx == NULL) {
        return 0;
    }

    max_value = cabsf(cx[0]);
    if (count == 1) {
        return 1;
    }

    index = stride;
    for (int i = 2; i <= count; ++i) {
        float value = cabsf(cx[index]);
        if (value > max_value) {
            max_value = value;
            max_index = i;
        }
        index += stride;
    }

    return max_index;
}

