/* ZUNMLQ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zunmlq_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zunmlq: no-underscore C alias for Fortran-convention zunmlq_ */
FBR_EXPORT void zunmlq(int *info) {
    zunmlq_(info);
}
