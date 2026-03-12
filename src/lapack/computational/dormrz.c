/* DORMRZ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dormrz_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dormrz: no-underscore C alias for Fortran-convention dormrz_ */
FBR_EXPORT void dormrz(int *info) {
    dormrz_(info);
}
