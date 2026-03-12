/* SPBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void spbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* spbcon: no-underscore C alias for Fortran-convention spbcon_ */
FBR_EXPORT void spbcon(int *info) {
    spbcon_(info);
}
