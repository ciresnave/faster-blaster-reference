/* CGEQL2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cgeql2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgeql2: no-underscore C alias for Fortran-convention cgeql2_ */
FBR_EXPORT void cgeql2(int *info) {
    cgeql2_(info);
}
