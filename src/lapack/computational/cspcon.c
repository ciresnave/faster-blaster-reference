/* CSPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cspcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cspcon: no-underscore C alias for Fortran-convention cspcon_ */
FBR_EXPORT void cspcon(int *info) {
    cspcon_(info);
}
