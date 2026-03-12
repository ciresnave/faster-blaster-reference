/* CPTCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cptcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cptcon: no-underscore C alias for Fortran-convention cptcon_ */
FBR_EXPORT void cptcon(int *info) {
    cptcon_(info);
}
