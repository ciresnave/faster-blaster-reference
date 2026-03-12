/* CGERFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgerfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgerfs: no-underscore C alias for Fortran-convention cgerfs_ */
FBR_EXPORT void cgerfs(int *info) {
    cgerfs_(info);
}
