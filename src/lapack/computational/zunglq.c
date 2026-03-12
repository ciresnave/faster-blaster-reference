/* ZUNGLQ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zunglq_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zunglq: no-underscore C alias for Fortran-convention zunglq_ */
FBR_EXPORT void zunglq(int *info) {
    zunglq_(info);
}
