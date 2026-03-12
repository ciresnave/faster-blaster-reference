/* DTBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dtbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtbrfs: no-underscore C alias for Fortran-convention dtbrfs_ */
FBR_EXPORT void dtbrfs(int *info) {
    dtbrfs_(info);
}
