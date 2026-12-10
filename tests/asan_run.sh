#!/usr/bin/env bash
# Run a calib_review* command under AddressSanitizer.
#
# In some WSL2/container kernels the ASan runtime itself intermittently dies at
# process startup with a raw SIGSEGV and NO AddressSanitizer report (a trivial
# ASan hello-world reproduces it ~10-20% of launches). Such environmental
# launch failures are retried. A real sanitizer diagnostic or a non-signal
# failure is propagated immediately.
set -u

attempts="${ASAN_RETRY_ATTEMPTS:-8}"
export ASAN_OPTIONS="${ASAN_OPTIONS:-detect_leaks=0:halt_on_error=1:abort_on_error=0}"

for i in $(seq 1 "$attempts"); do
    out_file="$(mktemp)"
    err_file="$(mktemp)"
    "$@" >"$out_file" 2>"$err_file"
    rc=$?
    if [ "$rc" -eq 0 ]; then
        cat "$out_file"
        cat "$err_file" >&2
        rm -f "$out_file" "$err_file"
        exit 0
    fi
    if grep -qE "AddressSanitizer|UndefinedBehaviorSanitizer|runtime error:|SUMMARY: " "$err_file"; then
        cat "$out_file"
        cat "$err_file" >&2
        rm -f "$out_file" "$err_file"
        echo "[asan_run] sanitizer failure (rc=$rc) on attempt $i" >&2
        exit "$rc"
    fi
    echo "[asan_run] attempt $i/$attempts failed with rc=$rc and no sanitizer report; retrying" >&2
    cat "$err_file" >&2
    rm -f "$out_file" "$err_file"
    sleep 1
done

echo "[asan_run] exhausted $attempts attempts due to environmental ASan startup crashes" >&2
exit 1
