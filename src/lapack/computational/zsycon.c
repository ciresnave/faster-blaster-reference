/* ZSYCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zsycon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsycon: no-underscore C alias for Fortran-convention zsycon_ */
FBR_EXPORT void zsycon(int *info) {
    zsycon_(info);
}
