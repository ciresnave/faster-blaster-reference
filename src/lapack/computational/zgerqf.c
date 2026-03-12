/* ZGERQF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zgerqf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgerqf: no-underscore C alias for Fortran-convention zgerqf_ */
FBR_EXPORT void zgerqf(int *info) {
    zgerqf_(info);
}
