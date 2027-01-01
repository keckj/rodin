#!/bin/bash
# Distributed under the Boost Software License, Version 1.0.
# This is the OAR job, independent of the client that submits requests.
set -eu
[[ -n ${OAR_JOB_ID:-} && $(hostname -s) == kraken-[cf][0-9]* && $PWD == /hoyt/keckj/splash-fold/f3 ]]
q=/tmp/$USER-splash-fold-f3-$OAR_JOB_ID/queue
echo "$$ $OAR_JOB_ID $(hostname)" > logs/supervisor
shopt -s nullglob
while [[ ! -e $q/finish ]]; do
  for request in "$q"/*.ready; do
    tag=${request##*/}
    tag=${tag%.ready}
    file=$q/$tag
    mv "$request" "$file.active"
    (
      mapfile -t args < "$file.active"
      code=0
      bash src/examples/PETSc/FreeSurface/F3/Run.sh process "$tag" "${args[@]}" || code=$?
      echo "$code" > "$file.exit"
      mv "$file.active" "$file.done"
    ) > "logs/$tag" 2>&1 &
    echo "$!" > "$file.pid"
  done
  sleep 3
done
wait
