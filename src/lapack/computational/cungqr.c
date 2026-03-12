/* CUNGQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cungqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cungqr: no-underscore C alias for Fortran-convention cungqr_ */
FBR_EXPORT void cungqr(int *info) {
    cungqr_(info);
}
