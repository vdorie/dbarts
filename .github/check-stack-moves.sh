#!/bin/bash
# check-stack-moves.sh <library>: fails where the library moves 32 bytes to or
# from memory by an instruction that faults off a 32-byte boundary, or where the
# loops most likely to (src/misc/leafLoops_avx2.c) were left out of it.
set -euo pipefail

code=$(objdump -d "$1" | grep -F '%ymm' || true)
aligned=$(grep -cE 'vmov(aps|apd|dqa) .*\(' <<< "$code" || true)
shuffles=$(grep -cE 'vpshufb ' <<< "$code" || true)
echo "$1: $aligned aligned 32-byte moves; $shuffles shuffles of the AVX2 loops"
[ "$aligned" -eq 0 ] && [ "$shuffles" -gt 0 ]
