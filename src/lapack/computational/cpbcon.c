/* CPBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cpbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpbcon: no-underscore C alias for Fortran-convention cpbcon_ */
FBR_EXPORT void cpbcon(int *info) {
    cpbcon_(info);
}
