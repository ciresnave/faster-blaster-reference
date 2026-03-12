/* CGBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgbrfs: no-underscore C alias for Fortran-convention cgbrfs_ */
FBR_EXPORT void cgbrfs(int *info) {
    cgbrfs_(info);
}
