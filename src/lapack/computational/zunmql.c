/* ZUNMQL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zunmql_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zunmql: no-underscore C alias for Fortran-convention zunmql_ */
FBR_EXPORT void zunmql(int *info) {
    zunmql_(info);
}
