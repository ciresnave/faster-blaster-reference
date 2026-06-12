from pathlib import Path
import re


ROOT = Path(__file__).resolve().parent
EXPECTED_FILE = ROOT / "all_operations_expected.txt"
SOURCE_ROOT = ROOT / "src"
OUTPUT_FILE = ROOT / "tests" / "test_missing_extensions.c"

EXPORT_RE = re.compile(r"\bFBR_EXPORT\b[^;{}]*?\b([A-Za-z_][A-Za-z0-9_]*)\s*\(", re.DOTALL)


def load_expected_operations() -> list[str]:
    return [line.strip() for line in EXPECTED_FILE.read_text(encoding="utf-8").splitlines() if line.strip()]


def collect_implemented_symbols() -> set[str]:
    implemented: set[str] = set()

    for source_path in SOURCE_ROOT.rglob("*.c"):
        implemented.add(source_path.stem.lower())
        source_text = source_path.read_text(encoding="utf-8", errors="ignore")
        for symbol in EXPORT_RE.findall(source_text):
            implemented.add(symbol)
            if symbol.endswith("_") and not symbol.startswith("fb_"):
                implemented.add(symbol[:-1])

    return implemented


def generate_test_source(missing_ops: list[str]) -> str:
    lines = [
        "/* Auto-generated from all_operations_expected.txt against current FBR_EXPORT symbols.",
        " * Regenerate with: python generate_missing.py",
        " */",
        "#include \"test_common.h\"",
        "",
        "static void test_missing_extensions(void) {",
        '    TEST_SUITE("test_missing_extensions");',
    ]

    if not missing_ops:
        lines.extend([
            '    TEST_CASE("all expected operations implemented");',
            '    ASSERT_EQ_INT(0, 0, "all expected operations are implemented");',
        ])
    else:
        for op in missing_ops:
            lines.extend([
                f'    TEST_CASE("{op} (unimplemented)");',
                "    {",
                "        int info = -1;",
                f'        ASSERT_EQ_INT(info, 0, "{op} is unimplemented");',
                "    }",
            ])

    lines.extend([
        "}",
        "",
        "int main(void) {",
        "    test_missing_extensions();",
        '    print_test_summary("test_missing_extensions");',
        "    return (global_stats.failed_tests > 0) ? 1 : 0;",
        "}",
        "",
    ])

    return "\n".join(lines)


def main() -> None:
    expected_ops = load_expected_operations()
    implemented_symbols = collect_implemented_symbols()
    missing_ops = sorted(op for op in expected_ops if op not in implemented_symbols)
    OUTPUT_FILE.write_text(generate_test_source(missing_ops), encoding="utf-8")
    print(f"Wrote {OUTPUT_FILE} with {len(missing_ops)} missing operations.")


if __name__ == "__main__":
    main()
