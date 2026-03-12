/* ZTPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ztpcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztpcon: no-underscore C alias for Fortran-convention ztpcon_ */
FBR_EXPORT void ztpcon(int *info) {
    ztpcon_(info);
}
