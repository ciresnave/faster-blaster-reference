/* ZTGEXC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztgexc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztgexc: no-underscore C alias for Fortran-convention ztgexc_ */
FBR_EXPORT void ztgexc(int *info) {
    ztgexc_(info);
}
