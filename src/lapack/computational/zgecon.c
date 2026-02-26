/* ZGECON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgecon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgecon: no-underscore C alias for Fortran-convention zgecon_ */
void zgecon(int *info) {
    zgecon_(info);
}
