/* CUNGBR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cungbr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cungbr: no-underscore C alias for Fortran-convention cungbr_ */
FBR_EXPORT void cungbr(int *info) {
    cungbr_(info);
}
