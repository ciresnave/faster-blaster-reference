/* SORG2L: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sorg2l_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sorg2l: no-underscore C alias for Fortran-convention sorg2l_ */
FBR_EXPORT void sorg2l(int *info) {
    sorg2l_(info);
}
