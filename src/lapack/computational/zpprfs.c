/* ZPPRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpprfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpprfs: no-underscore C alias for Fortran-convention zpprfs_ */
FBR_EXPORT void zpprfs(int *info) {
    zpprfs_(info);
}
