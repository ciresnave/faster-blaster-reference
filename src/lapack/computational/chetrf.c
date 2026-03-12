/* CHETRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void chetrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chetrf: no-underscore C alias for Fortran-convention chetrf_ */
FBR_EXPORT void chetrf(int *info) {
    chetrf_(info);
}
