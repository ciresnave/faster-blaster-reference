/* ZTRRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ztrrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztrrfs: no-underscore C alias for Fortran-convention ztrrfs_ */
void ztrrfs(int *info) {
    ztrrfs_(info);
}
