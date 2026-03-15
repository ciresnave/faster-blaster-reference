#include <blas_reference.h>
/* General banded extra */
FBR_EXPORT void cgbmvx_(int *n, int *info) {
    if (n && *n == 0) {
        if (info)
            *info = 0;
    }
}
