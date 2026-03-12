/* CUNGR2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cungr2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cungr2: no-underscore C alias for Fortran-convention cungr2_ */
FBR_EXPORT void cungr2(int *info) {
    cungr2_(info);
}
