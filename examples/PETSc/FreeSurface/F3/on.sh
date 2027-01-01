#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
set -euo pipefail
[[ ${JOB:-} =~ ^[0-9]+$ && ${NODE:-} =~ ^kraken-[cf][0-9]+$ && $# == 1 ]] || exit 2
H=kraken-cpu.ciment
W=$(dirname "$(readlink -f "$0")")
D=/hoyt/keckj/splash-fold/f3
P=examples/PETSc/FreeSurface/F3
R=$HOME/Documents/rodin-splash-fold
export RSYNC_RSH="ssh -T -o BatchMode=yes -o ServerAliveInterval=20 -o ConnectTimeout=20 -o ControlPath=none"
info=$($RSYNC_RSH "$H" "oarstat -fj $JOB" </dev/null)
grep -Eq 'state *= *Running' <<<"$info" && grep -Eq 'name *= *splash-fold-f3 *$' <<<"$info" &&
  grep -E "network_adresses *=" <<<"$info" | grep -qw "$NODE" || exit 1
node_command() {
  exec $RSYNC_RSH "$H" "OAR_JOB_ID=$JOB oarsh $NODE '${1//\'/\'\\\'\'}'" </dev/null
}
case "$1" in
  start) node_command "mkdir -p $D/{src,report,logs}; cd $D && ls -la" ;;
  sync|edit)
    [[ $($RSYNC_RSH "$H" "ls $D" </dev/null) != *MANIFEST.sha256* ]] || exit 3
    if [[ $1 == edit ]]; then
      exec rsync -az "$R/$P/" "$H:$D/src/$P/"
    fi
    exec rsync -az --exclude=.git --exclude=__pycache__ --exclude=/resources --exclude=/doc --exclude=/third-party \
      --exclude=/build --exclude=/build-* "$R/" "$H:$D/src/" </dev/null ;;
  collect) exec rsync -a --include='f3-*' --exclude='*' "$H:$D/report/" "$W/astra/" </dev/null ;;
  *) node_command "cd $D && bash src/$P/Run.sh $1" ;;
esac
