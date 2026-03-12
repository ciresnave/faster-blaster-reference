/* ZTGSY2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztgsy2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztgsy2: no-underscore C alias for Fortran-convention ztgsy2_ */
FBR_EXPORT void ztgsy2(int *info) {
    ztgsy2_(info);
}
