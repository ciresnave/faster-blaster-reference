/* ZUNMR3: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zunmr3_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zunmr3: no-underscore C alias for Fortran-convention zunmr3_ */
FBR_EXPORT void zunmr3(int *info) {
    zunmr3_(info);
}
