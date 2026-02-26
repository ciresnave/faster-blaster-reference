/* ZGEBAK: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgebak_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgebak: no-underscore C alias for Fortran-convention zgebak_ */
void zgebak(int *info) {
    zgebak_(info);
}
