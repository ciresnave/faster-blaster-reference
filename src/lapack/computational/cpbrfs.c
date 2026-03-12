/* CPBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cpbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpbrfs: no-underscore C alias for Fortran-convention cpbrfs_ */
FBR_EXPORT void cpbrfs(int *info) {
    cpbrfs_(info);
}
