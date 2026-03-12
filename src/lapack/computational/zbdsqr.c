/* ZBDSQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zbdsqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zbdsqr: no-underscore C alias for Fortran-convention zbdsqr_ */
FBR_EXPORT void zbdsqr(int *info) {
    zbdsqr_(info);
}
