/* ZUNG2L: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zung2l_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zung2l: no-underscore C alias for Fortran-convention zung2l_ */
FBR_EXPORT void zung2l(int *info) {
    zung2l_(info);
}
