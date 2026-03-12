/* CUNMRZ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cunmrz_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cunmrz: no-underscore C alias for Fortran-convention cunmrz_ */
FBR_EXPORT void cunmrz(int *info) {
    cunmrz_(info);
}
