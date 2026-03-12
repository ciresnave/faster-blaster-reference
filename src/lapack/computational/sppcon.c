/* SPPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sppcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sppcon: no-underscore C alias for Fortran-convention sppcon_ */
FBR_EXPORT void sppcon(int *info) {
    sppcon_(info);
}
