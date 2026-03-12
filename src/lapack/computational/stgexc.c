/* STGEXC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void stgexc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stgexc: no-underscore C alias for Fortran-convention stgexc_ */
FBR_EXPORT void stgexc(int *info) {
    stgexc_(info);
}
