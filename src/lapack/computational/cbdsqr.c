/* CBDSQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cbdsqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cbdsqr: no-underscore C alias for Fortran-convention cbdsqr_ */
FBR_EXPORT void cbdsqr(int *info) {
    cbdsqr_(info);
}
