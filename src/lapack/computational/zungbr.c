/* ZUNGBR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zungbr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zungbr: no-underscore C alias for Fortran-convention zungbr_ */
FBR_EXPORT void zungbr(int *info) {
    zungbr_(info);
}
