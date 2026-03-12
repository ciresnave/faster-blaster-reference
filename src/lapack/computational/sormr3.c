/* SORMR3: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sormr3_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sormr3: no-underscore C alias for Fortran-convention sormr3_ */
FBR_EXPORT void sormr3(int *info) {
    sormr3_(info);
}
