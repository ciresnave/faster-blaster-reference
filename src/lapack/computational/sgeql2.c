/* SGEQL2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sgeql2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sgeql2: no-underscore C alias for Fortran-convention sgeql2_ */
FBR_EXPORT void sgeql2(int *info) {
    sgeql2_(info);
}
