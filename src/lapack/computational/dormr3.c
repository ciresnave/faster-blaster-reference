/* DORMR3: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dormr3_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dormr3: no-underscore C alias for Fortran-convention dormr3_ */
FBR_EXPORT void dormr3(int *info) {
    dormr3_(info);
}
