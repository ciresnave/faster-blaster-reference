/* SPTCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sptcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sptcon: no-underscore C alias for Fortran-convention sptcon_ */
FBR_EXPORT void sptcon(int *info) {
    sptcon_(info);
}
