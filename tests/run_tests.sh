
#!/data/data/com.termux/files/usr/bin/bash

# Seq-Lite automated test runner

set -u

PASS=0
FAIL=0

run_test() {
    local name="$1"
    local expected="$2"
    local expected_exit="$3"
    shift 3

    local output
    local actual_exit

    if output=$("$@" 2>&1); then
        actual_exit=0
    else
        actual_exit=$?
    fi

    if [ "$actual_exit" -eq "$expected_exit" ] &&
       echo "$output" | grep -Fqi -- "$expected"; then
        echo "[PASS] $name"
        PASS=$((PASS + 1))
    else
        echo "[FAIL] $name"
        echo "Expected message: $expected"
        echo "Expected exit code: $expected_exit"
        echo "Actual exit code: $actual_exit"
        echo "Actual output:"
        echo "$output"
        FAIL=$((FAIL + 1))
    fi
}

echo "=================================="
echo "       SEQ-LITE TEST SUITE"
echo "=================================="

run_test "Identical sequences" \
    "sequences are identical" 0 \
    ./seq_lite tests/identical_ref.fa tests/identical_sample.fa

run_test "Silent mutation" \
    "Silent (synonymous)" 0 \
    ./seq_lite tests/silent_ref.fa tests/silent_sample.fa

run_test "Missense mutation" \
    "Missense; Glu -> Val" 0 \
    ./seq_lite tests/missense_ref.fa tests/missense_sample.fa

run_test "Nonsense mutation" \
    "Nonsense (stop gained)" 0 \
    ./seq_lite tests/nonsense_ref.fa tests/nonsense_sample.fa

run_test "Incomplete codon" \
    "Trailing incomplete codon: 1 base(s)" 0 \
    ./seq_lite tests/incomplete.fa tests/incomplete.fa

run_test "Invalid nucleotide" \
    "invalid character 'X'" 1 \
    ./seq_lite tests/invalid.fa tests/invalid.fa

echo "=================================="
echo "PASSED: $PASS"
echo "FAILED: $FAIL"
echo "=================================="

if [ "$FAIL" -gt 0 ]; then
    exit 1
fi

exit 0

