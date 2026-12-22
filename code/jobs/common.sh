#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
cd "$root"
export DATA_PATH="${DATA_PATH:-$root/data}"
export OUTPUT_PATH="${OUTPUT_PATH:-$root/output}"
export REPLICATION_LIBRARY="${REPLICATION_LIBRARY:-$root/.replication/library}"
export R_LIBS_USER="$REPLICATION_LIBRARY"
export APM_MAX_THREADS="${APM_MAX_THREADS:-1}"
export APM_SEED="${APM_SEED:-9001}"
export DRIVER_DATA="${DRIVER_DATA:-synthetic}"
export VWH_DATA="${VWH_DATA:-real}"
# Keep synthetic VWH results and completion records apart from the paper's.
case "$(basename -- "$0")" in
  figure_1a*) data_source="DRIVER_DATA=$DRIVER_DATA" ;;
  *) data_source="VWH_DATA=$VWH_DATA"
     if [[ "$VWH_DATA" == synthetic ]]; then export OUTPUT_PATH="$OUTPUT_PATH/synthetic_vwh"; fi ;;
esac
state="$OUTPUT_PATH/.replication/stamps"
mkdir -p "$state"

begin_stage() {
  stage=$1
  echo "Stage $stage: $data_source, OUTPUT_PATH=$OUTPUT_PATH"
  rm -f "$state/$stage.done"
}

finish_stage() {
  touch "$state/$stage.done.tmp.$$"
  mv "$state/$stage.done.tmp.$$" "$state/$stage.done"
  rm -f "$state/$stage.started"
}
