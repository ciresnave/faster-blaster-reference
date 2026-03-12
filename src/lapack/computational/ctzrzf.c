/* CTZRZF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void ctzrzf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctzrzf: no-underscore C alias for Fortran-convention ctzrzf_ */
FBR_EXPORT void ctzrzf(int *info) {
    ctzrzf_(info);
}
