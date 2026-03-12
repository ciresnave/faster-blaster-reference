/* DSTEVR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dstevr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dstevr: no-underscore C alias for Fortran-convention dstevr_ */
FBR_EXPORT void dstevr(int *info) {
    dstevr_(info);
}
