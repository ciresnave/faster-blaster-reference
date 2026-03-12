/* CGERQF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgerqf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgerqf: no-underscore C alias for Fortran-convention cgerqf_ */
FBR_EXPORT void cgerqf(int *info) {
    cgerqf_(info);
}
