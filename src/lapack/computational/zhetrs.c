/* ZHETRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
#include <fbr_export.h>
FBR_EXPORT void zhetrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhetrs: no-underscore C alias for Fortran-convention zhetrs_ */
FBR_EXPORT void zhetrs(int *info) {
    zhetrs_(info);
}
