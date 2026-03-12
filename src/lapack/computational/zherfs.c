/* ZHERFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zherfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zherfs: no-underscore C alias for Fortran-convention zherfs_ */
FBR_EXPORT void zherfs(int *info) {
    zherfs_(info);
}
