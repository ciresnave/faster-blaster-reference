/* ZHPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zhptrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhptrf: no-underscore C alias for Fortran-convention zhptrf_ */
FBR_EXPORT void zhptrf(int *info) {
    zhptrf_(info);
}
