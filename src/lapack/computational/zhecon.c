/* ZHECON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zhecon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhecon: no-underscore C alias for Fortran-convention zhecon_ */
FBR_EXPORT void zhecon(int *info) {
    zhecon_(info);
}
