/* ZPPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zppcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zppcon: no-underscore C alias for Fortran-convention zppcon_ */
void zppcon(int *info) {
    zppcon_(info);
}
