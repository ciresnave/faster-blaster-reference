/* DPBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dpbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpbcon: no-underscore C alias for Fortran-convention dpbcon_ */
FBR_EXPORT void dpbcon(int *info) {
    dpbcon_(info);
}
