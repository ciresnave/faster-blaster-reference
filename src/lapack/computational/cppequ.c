/* CPPEQU: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cppequ_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cppequ: no-underscore C alias for Fortran-convention cppequ_ */
FBR_EXPORT void cppequ(int *info) {
    cppequ_(info);
}
