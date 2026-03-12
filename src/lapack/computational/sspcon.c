/* SSPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sspcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sspcon: no-underscore C alias for Fortran-convention sspcon_ */
FBR_EXPORT void sspcon(int *info) {
    sspcon_(info);
}
