/* ZUNMRZ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zunmrz_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zunmrz: no-underscore C alias for Fortran-convention zunmrz_ */
FBR_EXPORT void zunmrz(int *info) {
    zunmrz_(info);
}
