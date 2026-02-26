/* ZSTEIN: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zstein_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zstein: no-underscore C alias for Fortran-convention zstein_ */
void zstein(int *info) {
    zstein_(info);
}
