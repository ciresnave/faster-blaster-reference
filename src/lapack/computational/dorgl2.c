/* DORGL2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void dorgl2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dorgl2: no-underscore C alias for Fortran-convention dorgl2_ */
FBR_EXPORT void dorgl2(int *info) {
    dorgl2_(info);
}
