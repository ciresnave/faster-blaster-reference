/* DPTCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dptcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dptcon: no-underscore C alias for Fortran-convention dptcon_ */
FBR_EXPORT void dptcon(int *info) {
    dptcon_(info);
}
