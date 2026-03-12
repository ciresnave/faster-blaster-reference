/* CTBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctbrfs: no-underscore C alias for Fortran-convention ctbrfs_ */
FBR_EXPORT void ctbrfs(int *info) {
    ctbrfs_(info);
}
