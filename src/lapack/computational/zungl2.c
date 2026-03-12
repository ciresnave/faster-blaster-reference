/* ZUNGL2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zungl2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zungl2: no-underscore C alias for Fortran-convention zungl2_ */
FBR_EXPORT void zungl2(int *info) {
    zungl2_(info);
}
