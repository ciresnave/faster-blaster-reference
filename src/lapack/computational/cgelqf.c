/* CGELQF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgelqf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgelqf: no-underscore C alias for Fortran-convention cgelqf_ */
FBR_EXPORT void cgelqf(int *info) {
    cgelqf_(info);
}
