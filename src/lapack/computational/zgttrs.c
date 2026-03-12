/* ZGTTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgttrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgttrs: no-underscore C alias for Fortran-convention zgttrs_ */
FBR_EXPORT void zgttrs(int *info) {
    zgttrs_(info);
}
