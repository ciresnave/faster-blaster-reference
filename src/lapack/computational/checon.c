/* CHECON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void checon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* checon: no-underscore C alias for Fortran-convention checon_ */
FBR_EXPORT void checon(int *info) {
    checon_(info);
}
