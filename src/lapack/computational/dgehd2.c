/* DGEHD2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dgehd2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dgehd2: no-underscore C alias for Fortran-convention dgehd2_ */
FBR_EXPORT void dgehd2(int *info) {
    dgehd2_(info);
}
