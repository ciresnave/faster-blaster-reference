/* DORG2L: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dorg2l_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dorg2l: no-underscore C alias for Fortran-convention dorg2l_ */
FBR_EXPORT void dorg2l(int *info) {
    dorg2l_(info);
}
