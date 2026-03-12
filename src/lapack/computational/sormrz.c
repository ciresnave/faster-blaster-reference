/* SORMRZ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sormrz_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sormrz: no-underscore C alias for Fortran-convention sormrz_ */
FBR_EXPORT void sormrz(int *info) {
    sormrz_(info);
}
