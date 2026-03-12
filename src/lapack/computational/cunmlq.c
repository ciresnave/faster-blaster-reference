/* CUNMLQ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cunmlq_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cunmlq: no-underscore C alias for Fortran-convention cunmlq_ */
FBR_EXPORT void cunmlq(int *info) {
    cunmlq_(info);
}
