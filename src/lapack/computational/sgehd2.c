/* SGEHD2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sgehd2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sgehd2: no-underscore C alias for Fortran-convention sgehd2_ */
FBR_EXPORT void sgehd2(int *info) {
    sgehd2_(info);
}
