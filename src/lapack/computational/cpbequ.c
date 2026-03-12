/* CPBEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cpbequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpbequ: no-underscore C alias for Fortran-convention cpbequ_ */
FBR_EXPORT void cpbequ(int *info) {
    cpbequ_(info);
}
