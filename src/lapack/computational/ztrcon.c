/* ZTRCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ztrcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ztrcon: no-underscore C alias for Fortran-convention ztrcon_ */
void ztrcon(int *info) {
    ztrcon_(info);
}
