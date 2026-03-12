/* CUNGLQ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void cunglq_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cunglq: no-underscore C alias for Fortran-convention cunglq_ */
FBR_EXPORT void cunglq(int *info) {
    cunglq_(info);
}
