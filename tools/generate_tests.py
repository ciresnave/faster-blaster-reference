#!/usr/bin/env python3
"""
Test File Generator for faster-blaster

Automatically generates test file stubs for BLAS/LAPACK operations based on templates.
Saves time by creating boilerplate test structure developers can fill in.

Usage:
    python3 generate_tests.py --operation=saxpy --precision=s --level=1
    python3 generate_tests.py --operation=sgemm --precision=s --level=3
    python3 generate_tests.py --batch --level=1 --count=54

Examples:
    # Generate all 54 BLAS L1 test files
    python3 generate_tests.py --batch --level=1 --output=tests/level1/
    
    # Generate single GEMM test
    python3 generate_tests.py --operation=sgemm --level=3 --output=tests/level3/
    
    # Generate complex operations only
    python3 generate_tests.py --batch --level=1 --precision=c --precision=z --output=tests/level1/
"""

import argparse
import os
from pathlib import Path
from typing import List, Optional, Dict, Tuple
from dataclasses import dataclass
import textwrap


@dataclass
class OperationInfo:
    """Metadata about a BLAS/LAPACK operation"""
    name: str           # e.g., "saxpy"
    full_name: str      # e.g., "SAXPY"
    description: str    # Mathematical description
    level: int          # BLAS level (1, 2, 3) or LAPACK marker
    precisions: List[str]  # S, D, C, Z
    test_functions: List[str]  # Names of test functions to generate
    template_type: str  # "vector_op", "matrix_vector", "matrix_matrix", etc.


# BLAS Level 1 Operations Metadata
BLAS_L1_OPS = {
    "axpy": OperationInfo(
        name="axpy",
        full_name="AXPY",
        description="Vector sum: y := α*x + y",
        level=1,
        precisions=["s", "d", "c", "z"],
        test_functions=["basic", "edge_cases", "precision_consistency", "stride_variations"],
        template_type="vector_op"
    ),
    "scal": OperationInfo(
        name="scal",
        full_name="SCAL",
        description="Scale vector: x := α*x",
        level=1,
        precisions=["s", "d", "c", "z"],
        test_functions=["basic", "zero", "stride", "negative", "edge_values"],
        template_type="vector_op"
    ),
    "copy": OperationInfo(
        name="copy",
        full_name="COPY",
        description="Copy vector: y := x",
        level=1,
        precisions=["s", "d", "c", "z"],
        test_functions=["basic", "stride", "overlap", "inplace"],
        template_type="vector_op"
    ),
    "swap": OperationInfo(
        name="swap",
        full_name="SWAP",
        description="Swap vectors: x ↔ y",
        level=1,
        precisions=["s", "d", "c", "z"],
        test_functions=["basic", "stride", "backwards", "inplace"],
        template_type="vector_op"
    ),
    "dot": OperationInfo(
        name="dot",
        full_name="DOT",
        description="Dot product: dot = Σ(x_i * y_i)",
        level=1,
        precisions=["s", "d"],  # Real only for basic DOT
        test_functions=["basic", "kahan_summation", "edge_case_precision"],
        template_type="vector_op"
    ),
}

# BLAS Level 2 Operations Metadata
BLAS_L2_OPS = {
    "gemv": OperationInfo(
        name="gemv",
        full_name="GEMV",
        description="General matrix-vector multiply: y := α*A*x + β*y",
        level=2,
        precisions=["s", "d", "c", "z"],
        test_functions=["basic", "transpose", "ill_conditioned", "large_matrix"],
        template_type="matrix_vector"
    ),
    "trmv": OperationInfo(
        name="trmv",
        full_name="TRMV",
        description="Triangular matrix-vector multiply: x := op(A)*x",
        level=2,
        precisions=["s", "d", "c", "z"],
        test_functions=["basic", "upper_lower", "unit_diag", "transpose"],
        template_type="matrix_vector"
    ),
}

# BLAS Level 3 Operations Metadata
BLAS_L3_OPS = {
    "gemm": OperationInfo(
        name="gemm",
        full_name="GEMM",
        description="General matrix multiply: C := α*A*B + β*C",
        level=3,
        precisions=["s", "d", "c", "z"],
        test_functions=["basic", "transpose", "scaling", "unified_validation"],
        template_type="matrix_matrix"
    ),
}


# Test templates by type
VECTOR_OP_TEMPLATE = '''#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "../common/test_helpers.h"
#include "../../include/faster-blaster.h"

// Test: {test_name}
void test_{operation}_{test_function}(void) {{
    // TODO: Implement test case for {operation} - {test_function}
    // Reference: DETAILED_TESTING_SPECIFICATION.md Section {section}
    printf("⏳ Test placeholder: {operation}_{test_function}\\n");
}}

// Entry point
int main(void) {{
    printf("Testing {operation} - {test_description}\\n");
    printf("======================================\\n");
    
    test_{operation}_{test_function}();
    
    printf("\\n✅ All {operation} tests passed!\\n");
    return 0;
}}
'''

MATRIX_VECTOR_TEMPLATE = '''#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "../common/test_helpers.h"
#include "../../include/faster-blaster.h"

// Test: {test_name}
void test_{operation}_{test_function}(void) {{
    // TODO: Implement test case for {operation} - {test_function}
    // Reference: DETAILED_TESTING_SPECIFICATION.md Section {section}
    printf("⏳ Test placeholder: {operation}_{test_function}\\n");
}}

// Entry point
int main(void) {{
    printf("Testing {operation} - {test_description}\\n");
    printf("======================================\\n");
    
    test_{operation}_{test_function}();
    
    printf("\\n✅ All {operation} tests passed!\\n");
    return 0;
}}
'''

MATRIX_MATRIX_TEMPLATE = '''#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "../common/test_helpers.h"
#include "../../include/faster-blaster.h"

// Test: {test_name}
void test_{operation}_{test_function}(void) {{
    // TODO: Implement test case for {operation} - {test_function}
    // Reference: DETAILED_TESTING_SPECIFICATION.md Section {section}
    printf("⏳ Test placeholder: {operation}_{test_function}\\n");
}}

// Entry point
int main(void) {{
    printf("Testing {operation} - {test_description}\\n");
    printf("======================================\\n");
    
    test_{operation}_{test_function}();
    
    printf("\\n✅ All {operation} tests passed!\\n");
    return 0;
}}
'''


class TestGenerator:
    """Generate test file scaffolds for BLAS/LAPACK operations"""
    
    def __init__(self, output_dir: str = "tests"):
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
    
    def get_precision_prefix(self, precision: str) -> str:
        """Get C type for precision: s->float, d->double, c->complex float, z->complex double"""
        mapping = {
            "s": "float",
            "d": "double",
            "c": "float _Complex",
            "z": "double _Complex"
        }
        return mapping.get(precision, "float")
    
    def generate_test_file(self, operation: OperationInfo, precision: str, 
                          output_dir: Optional[str] = None) -> Path:
        """Generate single test file for operation + precision"""
        
        prec_name = f"{precision}{operation.name}"
        test_filename = f"test_{prec_name}_basic.c"
        
        if output_dir:
            out_path = Path(output_dir) / test_filename
        else:
            out_path = self.output_dir / f"level{operation.level}" / test_filename
        
        out_path.parent.mkdir(parents=True, exist_ok=True)
        
        # Select template based on operation type
        if operation.template_type == "vector_op":
            template = VECTOR_OP_TEMPLATE
            section = "1" if operation.level == 1 else "2"
        elif operation.template_type == "matrix_vector":
            template = MATRIX_VECTOR_TEMPLATE
            section = "2"
        else:  # matrix_matrix
            template = MATRIX_MATRIX_TEMPLATE
            section = "3"
        
        # Generate test function stubs
        test_stubs = []
        for test_func in operation.test_functions:
            formatted_func = test_func.replace("_", "_")  # Placeholder for future formatting
            test_stubs.append(
                f"void test_{prec_name}_{formatted_func}(void) {{"
                f"\n    // Test implementation for {formatted_func}\n"
                f"    printf(\"⏳ test_{prec_name}_{formatted_func}\\\\n\");\n"
                f"}}\n"
            )
        
        # Fill template
        content = template.format(
            operation=prec_name,
            test_name=f"{prec_name} test suite",
            test_function=operation.test_functions[0],
            test_description=operation.description,
            section=section
        )
        
        # Replace placeholder with actual test stubs
        content = content.replace(
            f"void test_{prec_name}_{operation.test_functions[0]}(void) {{\n"
            f"    // TODO: Implement test case",
            "\n".join(test_stubs)
        )
        
        # Write file
        with open(out_path, "w") as f:
            f.write(content)
        
        return out_path
    
    def generate_batch(self, level: int, precisions: List[str] = None,
                       output_dir: Optional[str] = None) -> List[Path]:
        """Generate test files for all operations at given level"""
        
        if level == 1:
            ops = BLAS_L1_OPS
        elif level == 2:
            ops = BLAS_L2_OPS
        elif level == 3:
            ops = BLAS_L3_OPS
        else:
            raise ValueError(f"Unknown BLAS level: {level}")
        
        if precisions is None:
            precisions = ["s", "d", "c", "z"]
        
        generated_files = []
        
        for op_name, op_info in ops.items():
            for prec in precisions:
                if prec in op_info.precisions:
                    try:
                        path = self.generate_test_file(op_info, prec, output_dir)
                        generated_files.append(path)
                        print(f"✅ Generated: {path}")
                    except Exception as e:
                        print(f"❌ Failed to generate {op_name}_{prec}: {e}")
        
        return generated_files


def main():
    parser = argparse.ArgumentParser(
        description="Generate test file scaffolds for faster-blaster",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=textwrap.dedent('''\
        Examples:
          # Generate all BLAS L1 tests
          python3 generate_tests.py --batch --level=1
          
          # Generate specific operation
          python3 generate_tests.py --operation=saxpy --precision=s
          
          # Generate complex variants only
          python3 generate_tests.py --batch --level=1 --precision=c --precision=z
        ''')
    )
    
    parser.add_argument("--operation", help="Single operation to generate (e.g., saxpy)")
    parser.add_argument("--level", type=int, choices=[1, 2, 3], help="BLAS level")
    parser.add_argument("--precision", action="append", choices=["s", "d", "c", "z"],
                        help="Precision variant (can specify multiple)")
    parser.add_argument("--batch", action="store_true", help="Generate all operations at level")
    parser.add_argument("--output", "-o", default="tests", help="Output directory")
    
    args = parser.parse_args()
    
    generator = TestGenerator(output_dir=args.output)
    
    if args.operation:
        # Generate single operation
        level = args.level or 1
        precisions = args.precision or ["s", "d", "c", "z"]
        
        # Find operation metadata
        all_ops = {**BLAS_L1_OPS, **BLAS_L2_OPS, **BLAS_L3_OPS}
        if args.operation not in all_ops:
            print(f"❌ Unknown operation: {args.operation}")
            return 1
        
        op_info = all_ops[args.operation]
        
        for prec in precisions:
            if prec in op_info.precisions:
                path = generator.generate_test_file(op_info, prec, args.output)
                print(f"✅ Generated: {path}")
            else:
                print(f"⚠️  Precision {prec} not supported for {args.operation}")
    
    elif args.batch:
        if not args.level:
            print("❌ Must specify --level with --batch")
            return 1
        
        precisions = args.precision or ["s", "d", "c", "z"]
        files = generator.generate_batch(args.level, precisions, args.output)
        
        print(f"\n✅ Generated {len(files)} test file(s)")
        print(f"   Output directory: {args.output}/level{args.level}/")
        print("\nNext steps:")
        print("  1. Edit test files to implement actual test cases")
        print("  2. Update CMakeLists.txt to include new tests")
        print("  3. Run: cmake --build build && ctest")
        
        return 0
    
    else:
        parser.print_help()
        return 1
    
    return 0


if __name__ == "__main__":
    exit(main())
