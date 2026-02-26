/* ZGTCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgtcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgtcon: no-underscore C alias for Fortran-convention zgtcon_ */
void zgtcon(int *info) {
    zgtcon_(info);
}
