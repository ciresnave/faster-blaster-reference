/* SSBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ssbtrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ssbtrf: no-underscore C alias for Fortran-convention ssbtrf_ */
FBR_EXPORT void ssbtrf(int *info) {
    ssbtrf_(info);
}
