import os

missing_file = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/missing_ops_appendix.txt'
ops = [line.strip() for line in open(missing_file) if line.strip()]

code = '''#include <stdio.h>
#include <stdlib.h>
#include "simple_test.h"

void test_missing_operations(void) {
    TEST_SUITE("Missing Operations");
'''

for op in ops:
    code += f'    TEST_CASE("{op} (unimplemented)") {{\n        int info = -1;\n        ASSERT_EQ_INT(0, info, "{op} is unimplemented");\n    }}\n'

code += '''}

int main(int argc, char** argv) {
    test_missing_operations();
    PRINT_TEST_SUMMARY();
    return 0;
}
'''

with open('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/tests/test_missing_extensions.c', 'w', encoding='utf-8') as f:
    f.write(code)
    
# Now also add this to CMakeLists.txt
cmake_path = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/CMakeLists.txt'
with open(cmake_path, 'r', encoding='utf-8') as f:
    cmake_text = f.read()

if 'test_missing_extensions' not in cmake_text:
    addition = '''
add_executable(test_missing_extensions tests/test_missing_extensions.c)
target_link_libraries(test_missing_extensions blas_lapack_reference)
add_test(NAME test_missing_extensions COMMAND test_missing_extensions)
'''
    with open(cmake_path, 'a', encoding='utf-8') as f:
        f.write(addition)
    print("Added executable to CMakeLists.txt")
else:
    print("test_missing_extensions already in CMakeLists.txt")
