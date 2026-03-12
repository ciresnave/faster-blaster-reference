/* ZUNGTR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zungtr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zungtr: no-underscore C alias for Fortran-convention zungtr_ */
FBR_EXPORT void zungtr(int *info) {
    zungtr_(info);
}
