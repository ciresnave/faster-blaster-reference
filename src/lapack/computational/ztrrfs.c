/* ZTRRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztrrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztrrfs: no-underscore C alias for Fortran-convention ztrrfs_ */
FBR_EXPORT void ztrrfs(int *info) {
    ztrrfs_(info);
}
