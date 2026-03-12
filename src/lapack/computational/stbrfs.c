/* STBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void stbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stbrfs: no-underscore C alias for Fortran-convention stbrfs_ */
FBR_EXPORT void stbrfs(int *info) {
    stbrfs_(info);
}
