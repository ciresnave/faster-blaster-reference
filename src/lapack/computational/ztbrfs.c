/* ZTBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztbrfs: no-underscore C alias for Fortran-convention ztbrfs_ */
FBR_EXPORT void ztbrfs(int *info) {
    ztbrfs_(info);
}
