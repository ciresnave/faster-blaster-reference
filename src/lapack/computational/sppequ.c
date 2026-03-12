/* SPPEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void sppequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sppequ: no-underscore C alias for Fortran-convention sppequ_ */
FBR_EXPORT void sppequ(int *info) {
    sppequ_(info);
}
