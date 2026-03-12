/* ZPBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zpbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpbrfs: no-underscore C alias for Fortran-convention zpbrfs_ */
FBR_EXPORT void zpbrfs(int *info) {
    zpbrfs_(info);
}
