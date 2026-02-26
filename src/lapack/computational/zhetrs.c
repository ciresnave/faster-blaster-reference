/* ZHETRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zhetrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhetrs: no-underscore C alias for Fortran-convention zhetrs_ */
void zhetrs(int *info) {
    zhetrs_(info);
}
