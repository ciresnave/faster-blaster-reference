/* SSYCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ssycon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ssycon: no-underscore C alias for Fortran-convention ssycon_ */
FBR_EXPORT void ssycon(int *info) {
    ssycon_(info);
}
