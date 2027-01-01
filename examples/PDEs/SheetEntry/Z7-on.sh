#!/bin/bash
# Usage: ./on.sh '<command>'   [JOB=<oar id>] [NODE=<kraken-cN>]
echo "[on.sh] LEAD: job 2137241 is yours, two NUMA domains, 48 cores. Brief: astra/z7.md. Never /bettik, nothing on the front end."
H=kraken-cpu.ciment; D=/hoyt/keckj/splash-axis; W=$(dirname "$(readlink -f "$0")"); J=${JOB:-2137241}
export RSYNC_RSH="ssh -T -o BatchMode=yes -o ServerAliveInterval=20 -o ControlMaster=auto -o ControlPath=$W/.kraken-%h -o ControlPersist=900"
if [[ $1 == --status ]]; then
  [[ $J == 2137241 ]] || exit 1
  exec timeout 30 $RSYNC_RSH "$H" "oarstat -u && oarstat -fj $J" </dev/null
fi
info=$(timeout 30 $RSYNC_RSH "$H" "oarstat -fj $J" </dev/null) || { echo "$info" | tail -3 >&2; exit 1; }
grep -q Running <<<"$info" || { echo "job $J is not running yet"; grep -i "state\|scheduled" <<<"$info"; exit 1; }
if [[ $1 == --release ]]; then
  [[ -f $W/astra/allow-release ]] || { echo "LEAD: release blocked until Z2 is archived and the lead creates astra/allow-release"; exit 1; }
  [[ $J == 2137241 && $info == *"name = splash-axis"* && $info == *"user = keckj"* ]] || exit 1
  exec timeout 30 $RSYNC_RSH "$H" "oardel 2137241" </dev/null
fi
N=${NODE:-$(grep -oE 'kraken-[a-z]+[0-9]+' <<<"$(grep -iE 'assigned_hostnames|network_add?resses' <<<"$info")" | head -1)}
[ -n "$N" ] || { echo "node not found, set NODE="; grep -i -E "network|host" <<<"$info"; exit 1; }
if [[ $1 == --z7* ]]; then
  [[ $J == 2137241 && $N == kraken-c10 ]] || exit 1
  D=$D/z7
  case "$1" in
    --z7-sync)
      rsync -a --exclude __pycache__ "$HOME/Documents/rodin-splash-axis/examples/PDEs/SheetEntry/" "$H:$D/code/" </dev/null || exit 1 ;;
    --z7-get)
      rsync -a --include 'z7-*' --exclude '*' "$H:$D/out/" "$W/astra/" </dev/null
      exit $? ;;
    --z7) ;;
    *) exit 1 ;;
  esac
  shift
  cmd=$(printf %q "mkdir -p $D && cd $D && $*")
  exec $RSYNC_RSH "$H" "OAR_JOB_ID=$J oarsh $N $cmd" </dev/null
fi
if [[ $1 == --z6* ]]; then
  [[ $J == 2137241 && $N == kraken-c10 ]] || exit 1
  D=$D/z6
  case "$1" in
    --z6-sync)
      rsync -a --exclude __pycache__ "$HOME/Documents/rodin-splash-axis/examples/PDEs/ObliqueEntry/" "$H:$D/code/" </dev/null || exit 1 ;;
    --z6-get)
      rsync -a --include 'z6-*' --exclude '*' "$H:$D/out/" "$W/astra/" </dev/null
      exit $? ;;
    --z6) ;;
    *) exit 1 ;;
  esac
  shift
  cmd=$(printf %q "mkdir -p $D && cd $D && $*")
  exec $RSYNC_RSH "$H" "OAR_JOB_ID=$J oarsh $N $cmd" </dev/null
fi
if [[ $1 == --z5* ]]; then
  [[ $J == 2137241 && $N == kraken-c10 ]] || exit 1
  D=$D/z5
  case "$1" in
    --z5-sync)
      rsync -a --exclude __pycache__ "$HOME/Documents/rodin-splash-axis/examples/PDEs/SharpEntry/" "$H:$D/code/" </dev/null || exit 1 ;;
    --z5-get)
      rsync -a --include 'z5-*' --exclude '*' "$H:$D/out/" "$W/astra/" </dev/null
      exit $? ;;
    --z5) ;;
    *) exit 1 ;;
  esac
  shift
  exec $RSYNC_RSH "$H" "OAR_JOB_ID=$J oarsh $N 'mkdir -p $D && cd $D && $*'" </dev/null
fi
if [[ $1 == --z4* ]]; then
  [[ $J == 2137241 && $N == kraken-c10 ]] || exit 1
  D=$D/z4
  case "$1" in
    --z4-sync)
      rsync -a "$W/cluster/z4/" "$W/on.sh" "$W/astra/z4.md" "$H:$D/inputs/" </dev/null || exit 1
      ;&
    --z4-code)
      rsync -a --exclude __pycache__ "$HOME/Documents/rodin-splash-axis/examples/PDEs/SharpEntry/" "$H:$D/code/" </dev/null || exit 1 ;;
    --z4-get)
      rsync -a --include 'z4-*' --exclude '*' "$H:$D/out/" "$W/astra/" </dev/null
      exit $? ;;
    --z4) ;;
    *) exit 1 ;;
  esac
  shift
  exec $RSYNC_RSH "$H" "OAR_JOB_ID=$J oarsh $N 'mkdir -p $D && cd $D && $*'" </dev/null
fi
if [[ $1 == --z3* ]]; then
  [[ $J == 2137241 && $N == kraken-c10 ]] || exit 1
  D=$D/z3
  case "$1" in
    --z3-sync)
      rsync -a "$W/cluster/z3/" "$W/on.sh" "$W/astra/z3.md" "$H:$D/inputs/" </dev/null || exit 1
      rsync -a "$W/astra/z3-film/" "$H:$D/film/" </dev/null || exit 1
      ;&
    --z3-code)
      rsync -a --exclude __pycache__ "$HOME/Documents/rodin-splash-axis/examples/PDEs/SharpEntry/" "$H:$D/code/" </dev/null || exit 1 ;;
    --z3-format)
      mkdir -p "$W/cluster/z3-formatted"
      rsync -a --include '*.py' --exclude '*' "$H:$D/formatted/" "$W/cluster/z3-formatted/" </dev/null
      exit $? ;;
    --z3-get)
      rsync -a --include 'z3-*' --exclude '*' "$H:$D/out/" "$W/astra/" </dev/null
      exit $? ;;
    --z3) ;;
    *) exit 1 ;;
  esac
  shift
  exec $RSYNC_RSH "$H" "OAR_JOB_ID=$J oarsh $N 'mkdir -p $D && cd $D && $*'" </dev/null
fi
if [[ $1 == --z2* ]]; then
  [[ $J == 2137241 && $N == kraken-c10 ]] || exit 1
  D=$D/z2
  case "$1" in
    --z2-sync)
      rsync -a "$W/cluster/z2/" "$H:$D/deps/" </dev/null || exit 1
      rsync -a --exclude .git --include 'build-targets.cmake' --exclude 'build*' ~/Documents/rodin-splash-axis/ "$H:$D/" </dev/null || exit 1 ;;
    --z2-code)
      rsync -a "$W/on.sh" "$W/astra/z2.md" "$H:$D/inputs/" </dev/null || exit 1
      rsync -a ~/Documents/rodin-splash-axis/examples/PDEs/SharpEntry/ "$H:$D/examples/PDEs/SharpEntry/" </dev/null || exit 1 ;;
    --z2-get)
      shift
      for file in "$@"; do
        [[ $file =~ ^z2-[a-z-]+\.(md|csv|txt|svg)$ ]] || exit 1
        rsync -a "$H:$D/out/$file" "$W/astra/" </dev/null || exit 1
      done
      exit 0 ;;
    --z2) ;;
    *) exit 1 ;;
  esac
  shift
  exec $RSYNC_RSH "$H" "OAR_JOB_ID=$J oarsh $N 'mkdir -p $D && cd $D && $*'" </dev/null
fi
if [[ $1 == --get ]]; then
  shift
  for file in "$@"; do
    [[ $file =~ ^z1-[a-z-]+\.(md|csv|txt|svg)$ ]] || exit 1
    rsync -a "$H:$D/z1/$file" "$W/astra/" </dev/null || exit 1
  done
  exit 0
fi
rsync -a --delete --exclude .git --include 'build-targets.cmake' --exclude 'build*' ~/Documents/rodin-splash-axis/ "$H:$D/src/" </dev/null || exit 1
rsync -a "$W/cluster/" "$H:$D/" </dev/null || exit 1
$RSYNC_RSH "$H" "OAR_JOB_ID=$J oarsh $N 'cd $D && $*'" </dev/null
