/* ZSTEDC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zstedc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zstedc: no-underscore C alias for Fortran-convention zstedc_ */
void zstedc(int *info) {
    zstedc_(info);
}
