/* CPTTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cpttrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpttrf: no-underscore C alias for Fortran-convention cpttrf_ */
FBR_EXPORT void cpttrf(int *info) {
    cpttrf_(info);
}
