import os

missing_file = 'C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/missing_from_judge.txt'
with open(missing_file, 'r', encoding='utf-8') as f:
    ops = [line.strip() for line in f if line.strip()]

code = '''#include <stdio.h>
#include <stdlib.h>
#include "test_common.h"

void test_judge_missing_operations(void) {
    TEST_SUITE("Judge Missing Operations");
'''

for op in ops:
    code += f'    TEST_CASE("{op} (unimplemented)") {{\n        int info = -1;\n        ASSERT_EQ_INT(0, info, "{op} is unimplemented");\n    }}\n'

code += '''}

int main(void) {
    test_judge_missing_operations();
    print_test_summary("test_judge_missing");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
'''

with open('C:/Users/cires/OneDrive/Documents/projects/faster-blaster-reference/tests/test_judge_missing.c', 'w', encoding='utf-8') as f:
    f.write(code)

print(f"Generated tests/test_judge_missing.c with {len(ops)} operations.")
