#!/usr/bin/env bash
# Simulated pipeline run: run.sh OUTPUT_DIR MODE
#   hold SEC   lock, then sleep SEC (in short steps, like the sample pool loop)
#   subshell   lock, run two "sample" subshells that exit, then report whether the lock survived
#   die        lock, then die
#   ok         lock, then exit 0
source "$(dirname "$0")/proto.sh"
OUTPUT_DIR="$1"; MODE="$2"
mkdir -p "$OUTPUT_DIR"
acquire_output_lock
case "$MODE" in
    hold)     end=$(( SECONDS + $3 )); while (( SECONDS < end )); do sleep 0.2; done ;;
    subshell) ( exit 0 ) & ( set -e; false ) & wait || true
              if [[ -d "$LOCK_DIR" ]]; then echo "LOCK_AFTER_SUBSHELLS=present"; else echo "LOCK_AFTER_SUBSHELLS=gone"; fi ;;
    die)      die "simulated failure" ;;
    ok)       : ;;
esac
