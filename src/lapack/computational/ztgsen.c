/* ZTGSEN: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztgsen_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztgsen: no-underscore C alias for Fortran-convention ztgsen_ */
FBR_EXPORT void ztgsen(int *info) {
    ztgsen_(info);
}
