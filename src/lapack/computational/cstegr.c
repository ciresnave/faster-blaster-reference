/* CSTEGR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cstegr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cstegr: no-underscore C alias for Fortran-convention cstegr_ */
FBR_EXPORT void cstegr(int *info) {
    cstegr_(info);
}
