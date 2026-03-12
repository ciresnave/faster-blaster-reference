/* CGEQLF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgeqlf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgeqlf: no-underscore C alias for Fortran-convention cgeqlf_ */
FBR_EXPORT void cgeqlf(int *info) {
    cgeqlf_(info);
}
