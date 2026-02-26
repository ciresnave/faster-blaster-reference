/* ZPTCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zptcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zptcon: no-underscore C alias for Fortran-convention zptcon_ */
void zptcon(int *info) {
    zptcon_(info);
}
