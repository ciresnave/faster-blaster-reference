/* SORGL2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sorgl2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sorgl2: no-underscore C alias for Fortran-convention sorgl2_ */
FBR_EXPORT void sorgl2(int *info) {
    sorgl2_(info);
}
