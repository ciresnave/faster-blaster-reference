/* CGEHD2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgehd2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgehd2: no-underscore C alias for Fortran-convention cgehd2_ */
FBR_EXPORT void cgehd2(int *info) {
    cgehd2_(info);
}
