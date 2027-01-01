#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# JOB=... NODE=... ./on.sh --s3 sync|collect|'<node command>'
if [[ $1 == --s3 || $1 == --s4 || $1 == --s5 ]]; then
  phase=${1#--}
  set -euo pipefail
  shift
  [[ ${JOB:-} =~ ^[0-9]+$ && ${NODE:-} =~ ^kraken-[cf][0-9]+$ && $# == 1 ]] || {
    echo "$phase needs explicit JOB, NODE and one action" >&2
    exit 2
  }
  H=kraken-cpu.ciment
  W=$(dirname "$(readlink -f "$0")")
  D=/hoyt/keckj/splash-soft/$phase
  export RSYNC_RSH="ssh -T -o BatchMode=yes -o ServerAliveInterval=20 -o ConnectTimeout=20 -o ControlMaster=auto -o ControlPath=$W/.$phase-%h -o ControlPersist=15"
  if [[ $phase == s4 || $phase == s5 ]]; then
    export RSYNC_RSH="ssh -T -o BatchMode=yes -o ServerAliveInterval=20 -o ConnectTimeout=20 -o ControlPath=none"
  fi
  info=$($RSYNC_RSH "$H" "oarstat -fj $JOB" </dev/null)
  grep -Eq 'state *= *Running' <<<"$info" && grep -E "network_adresses *=" <<<"$info" | grep -qw "$NODE" || {
    echo "Missing running allocation $JOB on $NODE" >&2
    exit 1
  }
  case "$1" in
    sync)
      $RSYNC_RSH "$H" "OAR_JOB_ID=$JOB oarsh $NODE 'mkdir -p $D/src'" </dev/null
      exec rsync -az --exclude=.git --exclude=__pycache__ --exclude=/resources --exclude=/doc --exclude=/third-party \
        --exclude=/build --exclude=/build-* "$HOME/Documents/rodin-splash-soft/" "$H:$D/src/" </dev/null ;;
    collect) exec rsync -a "$H:$D/report/" "$W/astra/" </dev/null ;;
    *) exec $RSYNC_RSH "$H" "OAR_JOB_ID=$JOB oarsh $NODE 'cd $D && ${1//\'/\'\\\'\'}'" </dev/null ;;
  esac
fi
# Usage: ./on.sh '<command>'   [JOB=<oar id>] [NODE=<kraken-cN>]
echo "[on.sh] LEAD: in shared job 2135579 (ends about 21:00 UTC, never oardel it) you have kraken-f10 (default) and NODE=kraken-f12 only. Job 2135844 (96 cores, 12 h) is also yours when it starts: JOB=2135844 NODE=<its node>; release it when done. Bind cores and memory, no mail."
H=kraken-cpu.ciment; D=/hoyt/keckj/splash-soft; W=$(dirname "$(readlink -f "$0")"); J=${JOB:-2135579}
export RSYNC_RSH="ssh -T -o BatchMode=yes -o ServerAliveInterval=20 -o ControlMaster=auto -o ControlPath=$W/.kraken-%h -o ControlPersist=900"
if [[ $1 == 'oarstat -u' ]]; then
  exec $RSYNC_RSH "$H" 'oarstat -u; oarstat -fj 2135844 | grep -Ei "state|network|scheduled|walltime"' </dev/null
fi
if [[ $1 == 'collect-s2' ]]; then
  exec rsync -a "$H:$D/s2/report/" "$W/astra/"
fi
if [[ $1 == 'formatted-s2' ]]; then
  exec rsync -a "$H:$D/s2/formatted/" ~/Documents/rodin-splash-soft/examples/PETSc/FreeSurface/
fi
if [[ $1 == 'collect' ]]; then
  exec rsync -a "$H:$D/s1/report/" "$W/astra/"
fi
if [[ $1 == 'formatted' ]]; then
  exec rsync -a "$H:$D/s1/formatted/" ~/Documents/rodin-splash-soft/examples/PETSc/FreeSurface/
fi
info=$(timeout 30 $RSYNC_RSH "$H" "oarstat -fj $J" </dev/null) || { echo "$info" | tail -3 >&2; exit 1; }
grep -q Running <<<"$info" || { echo "job $J is not running yet"; grep -i "state\|scheduled" <<<"$info"; exit 1; }
N=${NODE:-kraken-f10}
[ -n "$N" ] || { echo "job split over several nodes, set NODE="; grep -i network <<<"$info"; exit 1; }
rsync -a --delete --exclude .git --include 'build-targets.cmake' --exclude 'build*' ~/Documents/rodin-splash-soft/ "$H:$D/src/" </dev/null || exit 1
rsync -a "$W/cluster/" "$H:$D/" </dev/null || exit 1
$RSYNC_RSH "$H" "OAR_JOB_ID=$J oarsh $N 'cd $D && $*'" </dev/null
