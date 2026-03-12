/* SPBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void spbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* spbrfs: no-underscore C alias for Fortran-convention spbrfs_ */
FBR_EXPORT void spbrfs(int *info) {
    spbrfs_(info);
}
