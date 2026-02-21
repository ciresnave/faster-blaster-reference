#!/usr/bin/env python3
"""
Cross-Backend Test Validation Tool

Purpose: Compare operation results across multiple backends (Reference, MKL, OpenBLAS, BLIS)
Usage: python3 compare_backends.py [operation] --backends=mkl,openblas,reference
Example: python3 compare_backends.py saxpy --backends=mkl,openblas,reference
"""

import subprocess
import json
import sys
from pathlib import Path
from dataclasses import dataclass
from typing import List, Dict, Optional
import difflib

@dataclass
class TestResult:
    """Single operation test result"""
    operation: str
    backend: str
    passed: bool
    error: Optional[str] = None
    tolerance: float = 1e-5
    max_ulp: float = 0.0
    test_cases: int = 0
    
    def __str__(self):
        status = "✅ PASS" if self.passed else "❌ FAIL"
        if self.error:
            return f"{status} [{self.backend}] {self.operation}: {self.error}"
        else:
            return f"{status} [{self.backend}] {self.operation} ({self.test_cases} cases, max ULP: {self.max_ulp:.2f})"

class BackendTester:
    """Test runner for cross-backend validation"""
    
    def __init__(self, project_root: Path):
        self.project_root = project_root
        self.build_dir = project_root / "build"
        self.results: Dict[str, List[TestResult]] = {}
        
    def test_operation(self, operation: str, backends: List[str]) -> Dict[str, TestResult]:
        """Test single operation across multiple backends"""
        
        results = {}
        
        for backend in backends:
            result = self._run_test(operation, backend)
            results[backend] = result
            
        return results
    
    def _run_test(self, operation: str, backend: str) -> TestResult:
        """Run test for single operation on single backend"""
        
        test_name = f"test_{operation}"
        test_file = self.build_dir / f"{test_name}"
        
        # Detect platform executable extension
        if sys.platform == "win32":
            test_file = test_file.with_suffix(".exe")
        
        if not test_file.exists():
            return TestResult(
                operation=operation,
                backend=backend,
                passed=False,
                error=f"Test executable not found: {test_file}",
                test_cases=0
            )
        
        try:
            # Run test with timeout
            result = subprocess.run(
                [str(test_file), f"--backend={backend}"],
                capture_output=True,
                text=True,
                timeout=30
            )
            
            passed = result.returncode == 0
            
            # Parse output for metrics
            output = result.stdout + result.stderr
            error = None if passed else result.stderr
            
            # Extract test statistics from output
            max_ulp = self._extract_max_ulp(output)
            test_cases = self._extract_test_count(output)
            
            return TestResult(
                operation=operation,
                backend=backend,
                passed=passed,
                error=error,
                max_ulp=max_ulp,
                test_cases=test_cases
            )
            
        except subprocess.TimeoutExpired:
            return TestResult(
                operation=operation,
                backend=backend,
                passed=False,
                error=f"Test timeout (>30s)"
            )
        except Exception as e:
            return TestResult(
                operation=operation,
                backend=backend,
                passed=False,
                error=str(e)
            )
    
    def _extract_max_ulp(self, output: str) -> float:
        """Extract maximum ULP value from test output"""
        # Look for pattern: "max ULP: X.XX"
        import re
        match = re.search(r'max ULP:?\s*([\d.]+)', output, re.IGNORECASE)
        return float(match.group(1)) if match else 0.0
    
    def _extract_test_count(self, output: str) -> int:
        """Extract test case count from output"""
        # Look for pattern: "X test cases" or "X tests"
        import re
        match = re.search(r'(\d+)\s+(?:test\s+)?cases?', output, re.IGNORECASE)
        return int(match.group(1)) if match else 0
    
    def compare_results(self, results: Dict[str, TestResult]) -> Dict:
        """Compare results across backends"""
        
        comparison = {
            "all_passed": all(r.passed for r in results.values()),
            "passed": [b for b, r in results.items() if r.passed],
            "failed": [b for b, r in results.items() if not r.passed],
            "max_ulps": {b: r.max_ulp for b, r in results.items()},
        }
        
        # Highlight discrepancies
        ulps = [r.max_ulp for r in results.values() if r.passed]
        if ulps:
            comparison["ulp_spread"] = max(ulps) - min(ulps)
            if comparison["ulp_spread"] > 0.5:
                comparison["warning"] = f"ULP spread: {comparison['ulp_spread']:.2f} (may indicate numerical differences)"
        
        return comparison

def generate_report(all_results: Dict[str, Dict[str, TestResult]], 
                   operations: List[str], backends: List[str]) -> str:
    """Generate summary report"""
    
    report = []
    report.append("=" * 80)
    report.append("CROSS-BACKEND TEST COMPARISON REPORT")
    report.append("=" * 80)
    report.append("")
    
    # Summary statistics
    total_ops = len(operations)
    total_backends = len(backends)
    total_tests = total_ops * total_backends
    
    passed_count = sum(
        1 for op in operations 
        for backend in backends 
        if all_results.get(op, {}).get(backend, TestResult("", "", False)).passed
    )
    
    report.append(f"Summary: {passed_count}/{total_tests} tests passed")
    report.append(f"Operations: {total_ops}, Backends: {total_backends}")
    report.append("")
    
    # Per-operation breakdown
    report.append("PER-OPERATION RESULTS")
    report.append("-" * 80)
    
    for operation in sorted(operations):
        results = all_results.get(operation, {})
        
        passed = sum(1 for r in results.values() if r.passed)
        total = len(results)
        
        status = "✅" if passed == total else "⚠️" if passed > 0 else "❌"
        report.append(f"{status} {operation}: {passed}/{total} backends passed")
        
        # Detail each backend
        for backend in backends:
            if backend in results:
                result = results[backend]
                print(f"    {result}")
        
        # Highlight discrepancies
        passed_results = [r for r in results.values() if r.passed]
        if passed_results and len(passed_results) > 1:
            ulps = [r.max_ulp for r in passed_results]
            max_spread = max(ulps) - min(ulps)
            if max_spread > 0.5:
                report.append(f"    ⚠️  ULP variation: {max_spread:.2f} across backends")
        
        report.append("")
    
    # Backend summary
    report.append("PER-BACKEND SUMMARY")
    report.append("-" * 80)
    
    for backend in backends:
        passed = sum(
            1 for op in operations 
            if all_results.get(op, {}).get(backend, TestResult("", "", False)).passed
        )
        total = len(operations)
        percentage = 100.0 * passed / total if total > 0 else 0
        
        status = "✅" if passed == total else "⚠️" if passed > total//2 else "❌"
        report.append(f"{status} {backend}: {passed}/{total} ({percentage:.1f}%)")
    
    report.append("")
    report.append("=" * 80)
    
    return "\n".join(report)

def main():
    import argparse
    
    parser = argparse.ArgumentParser(
        description="Compare operation results across multiple BLAS/LAPACK backends"
    )
    parser.add_argument("operations", nargs="+", help="Operation names to test (e.g., saxpy dgemm)")
    parser.add_argument("--backends", default="reference,mkl,openblas",
                       help="Comma-separated list of backends to test")
    parser.add_argument("--project-root", default=".",
                       help="Project root directory")
    parser.add_argument("--output", help="Output file for report")
    parser.add_argument("--json", action="store_true", help="Output JSON format")
    
    args = parser.parse_args()
    
    project_root = Path(args.project_root)
    backends = [b.strip() for b in args.backends.split(",")]
    operations = args.operations
    
    # Create tester
    tester = BackendTester(project_root)
    
    # Run tests
    print(f"Testing {len(operations)} operations across {len(backends)} backends...")
    print(f"Operations: {', '.join(operations)}")
    print(f"Backends: {', '.join(backends)}")
    print()
    
    all_results = {}
    for operation in operations:
        print(f"Testing {operation}...")
        results = tester.test_operation(operation, backends)
        all_results[operation] = results
        
        for backend, result in results.items():
            print(f"  {result}")
    
    # Generate report
    report = generate_report(all_results, operations, backends)
    print("\n" + report)
    
    # Output JSON if requested
    if args.json:
        json_output = {
            "operations": operations,
            "backends": backends,
            "results": {
                op: {
                    backend: {
                        "passed": result.passed,
                        "max_ulp": result.max_ulp,
                        "test_cases": result.test_cases,
                        "error": result.error
                    }
                    for backend, result in res.items()
                }
                for op, res in all_results.items()
            }
        }
        
        if args.output:
            with open(args.output, "w") as f:
                json.dump(json_output, f, indent=2)
            print(f"JSON report written to {args.output}")
        else:
            print(json.dumps(json_output, indent=2))
    
    # Write text report if output file specified
    if args.output and not args.json:
        with open(args.output, "w") as f:
            f.write(report)
        print(f"Report written to {args.output}")
    
    # Exit with error if any test failed
    if not all(all(r.passed for r in res.values()) for res in all_results.values()):
        sys.exit(1)

if __name__ == "__main__":
    main()

