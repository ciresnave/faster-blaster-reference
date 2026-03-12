/* ZPOCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpocon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpocon: no-underscore C alias for Fortran-convention zpocon_ */
FBR_EXPORT void zpocon(int *info) {
    zpocon_(info);
}
