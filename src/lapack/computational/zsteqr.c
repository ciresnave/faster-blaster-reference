/* ZSTEQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zsteqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsteqr: no-underscore C alias for Fortran-convention zsteqr_ */
FBR_EXPORT void zsteqr(int *info) {
    zsteqr_(info);
}
