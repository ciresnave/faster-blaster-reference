"""Fix cgtcon and zgtcon declarations in lapack_forward_decls.h - remove iwork."""
import re

HEADER = 'include/lapack_forward_decls.h'

with open(HEADER, 'r', encoding='utf-8') as f:
    content = f.read()

# Fix cgtcon - replace declarations that have iwork
old_cgtcon = ("void cgtcon(const char *norm, const int *n, const float _Complex *dl,\n"
              "        const float _Complex *d, const float _Complex *du, const float _Complex *du2, const int *ipiv, \n"
              "        const float *anorm, float *rcond, float _Complex *work, int *iwork, int *info);")

new_cgtcon = ("void cgtcon(const char *norm, const int *n, const float _Complex *dl,\n"
              "        const float _Complex *d, const float _Complex *du, const float _Complex *du2, const int *ipiv,\n"
              "        const float *anorm, float *rcond, float _Complex *work, int *info);")

old_zgtcon = ("void zgtcon(const char *norm, const int *n, const double _Complex *dl,\n"
              "        const double _Complex *d, const double _Complex *du, const double _Complex *du2, const int *ipiv,\n"
              "        const double *anorm, double *rcond, double _Complex *work, int *iwork, int *info);")

new_zgtcon = ("void zgtcon(const char *norm, const int *n, const double _Complex *dl,\n"
              "        const double _Complex *d, const double _Complex *du, const double _Complex *du2, const int *ipiv,\n"
              "        const double *anorm, double *rcond, double _Complex *work, int *info);")

# Use regex to replace all occurrences (handles both copies)
cgtcon_pattern = (r'void cgtcon\(const char \*norm, const int \*n, const float _Complex \*dl,\n'
                  r'\s+const float _Complex \*d, const float _Complex \*du, const float _Complex \*du2, const int \*ipiv,?\s*\n'
                  r'\s+const float \*anorm, float \*rcond, float _Complex \*work, int \*iwork, int \*info\);')

zgtcon_pattern = (r'void zgtcon\(const char \*norm, const int \*n, const double _Complex \*dl,\n'
                  r'\s+const double _Complex \*d, const double _Complex \*du, const double _Complex \*du2, const int \*ipiv,?\s*\n'
                  r'\s+const double \*anorm, double \*rcond, double _Complex \*work, int \*iwork, int \*info\);')

content, n1 = re.subn(cgtcon_pattern, 
    "void cgtcon(const char *norm, const int *n, const float _Complex *dl,\n        const float _Complex *d, const float _Complex *du, const float _Complex *du2, const int *ipiv,\n        const float *anorm, float *rcond, float _Complex *work, int *info);",
    content)

content, n2 = re.subn(zgtcon_pattern,
    "void zgtcon(const char *norm, const int *n, const double _Complex *dl,\n        const double _Complex *d, const double _Complex *du, const double _Complex *du2, const int *ipiv,\n        const double *anorm, double *rcond, double _Complex *work, int *info);",
    content)

print(f"Fixed cgtcon: {n1} occurrences, zgtcon: {n2} occurrences")

with open(HEADER, 'w', encoding='utf-8') as f:
    f.write(content)
