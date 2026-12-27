#!/usr/bin/env bash
# CI runners allow unshare via sudo. Create the network namespace first,
# then drop all privileges before running any code from this checkout.
set -euo pipefail
exec sudo unshare --net bash -euc '
    ip link set lo up
    exec setpriv --reuid="$SUDO_UID" --regid="$SUDO_GID" --init-groups --reset-env \
        env PATH="$1" GENOSCOPE_USAGE_LOG=off "${@:2}"
' _ "$PATH" "$@"
