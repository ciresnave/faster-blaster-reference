/* CUNGRQ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cungrq_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cungrq: no-underscore C alias for Fortran-convention cungrq_ */
FBR_EXPORT void cungrq(int *info) {
    cungrq_(info);
}
