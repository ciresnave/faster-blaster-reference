/* CTGEXC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctgexc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctgexc: no-underscore C alias for Fortran-convention ctgexc_ */
FBR_EXPORT void ctgexc(int *info) {
    ctgexc_(info);
}
