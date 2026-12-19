#!/bin/bash
set -euo pipefail

SELF=$(cd "$(dirname "$0")" && pwd)/$(basename "$0")
REPO=$(cd "$(dirname "$0")/.." && pwd)

sync_one() {
  local src=$1 rel dst tmp
  [ -f "$src" ] || return 0
  [ -n "${DRIVE_DIR:-}" ] || return 0
  if [ -n "${LOCAL_OUT:-}" ] && [[ "$src" == "$LOCAL_OUT"/* ]]; then
    rel=${src#"$LOCAL_OUT"/}
  else
    rel=$(basename "$src")
  fi
  dst="$DRIVE_DIR/$rel"
  mkdir -p "$(dirname "$dst")"
  tmp="${dst}.tmp.$$"
  cp "$src" "$tmp"
  sync "$tmp" 2>/dev/null || true
  mv -f "$tmp" "$dst"
}

if [ "${1:-}" = "--sync-one" ]; then
  sync_one "${2:?missing source path}"
  exit 0
fi

cd "$REPO"

ENV_FILE=${ENV_FILE:-/tmp/webgcm-colab.env}
if [ -f "$ENV_FILE" ]; then . "$ENV_FILE"; fi

RUN_NAME=${RUN_NAME:-webgcm}
DRIVER=${DRIVER:-spinup}
N=${N:-128}
TAG=${TAG:-${RUN_NAME}}
PREFIX=${PREFIX:-${RUN_NAME}}
LOCAL_OUT=${LOCAL_OUT:-/content/runs/$RUN_NAME}
DRIVE_DIR=${DRIVE_DIR:-/content/drive/MyDrive/webgcm-runs/$RUN_NAME}
KEEP=${KEEP:-2}
PER_YEAR=${PER_YEAR:-12}
UNTIL=${UNTIL:-365}
SEGMENT_MINUTES=${SEGMENT_MINUTES:-25}
RESTORE_ALL=${RESTORE_ALL:-0}
SEED_FILE=${SEED_FILE:-}
SPINUP_CMD=${SPINUP_CMD:-scripts/spinup.mjs}
PAIRED_CMD=${PAIRED_CMD:-scripts/pairedSpinup.sh}
ASYNC_CMD=${ASYNC_CMD:-scripts/asyncSpinup.sh}

mkdir -p "$LOCAL_OUT"
if [ -n "$DRIVE_DIR" ]; then mkdir -p "$DRIVE_DIR"; fi

export LOCAL_OUT DRIVE_DIR
export OUT="$LOCAL_OUT"
export SYNC_CMD="bash \"$SELF\" --sync-one \"\$1\""

restore_from_drive() {
  [ -n "$DRIVE_DIR" ] && [ -d "$DRIVE_DIR" ] || return 0
  node -e '
    const fs = require("fs"), path = require("path");
    const drive = process.argv[1], local = process.argv[2], all = process.argv[3] === "1";
    const entries = fs.readdirSync(drive);
    const metaRe = /\.(log|md|txt)$|^(SETTINGS|UNTIL|STOP)_/;
    for (const name of entries) {
      if (!metaRe.test(name)) continue;
      const src = path.join(drive, name), dst = path.join(local, name);
      if (!fs.statSync(src).isFile()) continue;
      if (!fs.existsSync(dst) || fs.statSync(src).mtimeMs > fs.statSync(dst).mtimeMs) {
        fs.copyFileSync(src, dst);
      }
    }
    if (all) {
      for (const name of entries) {
        if (!name.endsWith(".bin")) continue;
        const src = path.join(drive, name), dst = path.join(local, name);
        if (fs.statSync(src).isFile() && !fs.existsSync(dst)) {
          console.log("Restoring snapshot from Drive:", name);
          fs.copyFileSync(src, dst);
        }
      }
      process.exit(0);
    }
    const whole = new Map(), step = new Map();
    for (const name of entries) {
      const mWhole = name.match(/^(.+)_day(\d+)\.bin$/);
      if (mWhole) {
        const [, tag, dStr] = mWhole, d = Number(dStr);
        if (!whole.has(tag) || d > whole.get(tag).d) whole.set(tag, { d, name });
        continue;
      }
      const mStep = name.match(/^(.+)_day(\d+)_step(\d+)\.bin$/);
      if (mStep) {
        const [, tag, dStr, sStr] = mStep, d = Number(dStr), s = Number(sStr);
        const prev = step.get(tag);
        if (!prev || d > prev.d || (d === prev.d && s > prev.s)) step.set(tag, { d, s, name });
      }
    }
    for (const { name } of whole.values()) {
      const dst = path.join(local, name);
      if (!fs.existsSync(dst)) {
        console.log("Restoring snapshot from Drive:", name);
        fs.copyFileSync(path.join(drive, name), dst);
      }
    }
    for (const [tag, info] of step.entries()) {
      const wd = whole.has(tag) ? whole.get(tag).d : -1;
      const dst = path.join(local, info.name);
      if (info.d >= wd && !fs.existsSync(dst)) {
        console.log("Restoring in-day checkpoint from Drive:", info.name);
        fs.copyFileSync(path.join(drive, info.name), dst);
      }
    }
  ' "$DRIVE_DIR" "$LOCAL_OUT" "$RESTORE_ALL"
}

prepare_seed() {
  [ -n "$SEED_FILE" ] || return 0
  local src=$SEED_FILE
  if [ ! -f "$src" ] && [ -n "$DRIVE_DIR" ] && [ -f "$DRIVE_DIR/$src" ]; then
    src="$DRIVE_DIR/$src"
  fi
  if [ ! -f "$src" ]; then
    echo "ERROR: SEED_FILE not found: $SEED_FILE" >&2
    exit 1
  fi
  local local_seed="$LOCAL_OUT/_seed_$(basename "$src")"
  if [ ! -f "$local_seed" ]; then
    echo "Copying seed state to local SSD: $(basename "$src")"
    cp "$src" "$local_seed"
  fi
  export FROM="$local_seed"
}

sync_logs() {
  [ -n "$DRIVE_DIR" ] || return 0
  local f
  for f in "$LOCAL_OUT"/*.log "$LOCAL_OUT"/*.md "$LOCAL_OUT"/*.txt "$LOCAL_OUT"/STARTED_* "$LOCAL_OUT"/ENDED_*; do
    if [ -f "$f" ]; then sync_one "$f"; fi
  done
}

state_file_day() {
  node -e '
    const fs = require("fs");
    const file = process.argv[1];
    if (file && fs.existsSync(file)) {
      const fd = fs.openSync(file, "r");
      try {
        const head = Buffer.alloc(8);
        if (fs.readSync(fd, head, 0, 8, 0) === 8 && head.toString("ascii", 0, 4) === "GCMS") {
          const len = head.readUInt32LE(4);
          const buf = Buffer.alloc(len);
          if (fs.readSync(fd, buf, 0, len, 8) === len) {
            const meta = JSON.parse(buf.toString("utf8"));
            if (typeof meta.day === "number") { console.log(Math.floor(meta.day)); process.exit(0); }
          }
        }
      } catch {} finally { fs.closeSync(fd); }
    }
    const m = String(file || "").match(/_(?:state_)?day(\d+)/);
    console.log(m ? Number(m[1]) : 0);
  ' "${1:-}"
}

newest_day() {
  ls "$LOCAL_OUT" 2>/dev/null | grep -E "^${TAG}_day[0-9]+\.bin$" | sed -E 's/.*_day0*([0-9]+)\.bin$/\1/' | sort -n | tail -1 || true
}

newest_position() {
  ls "$LOCAL_OUT" 2>/dev/null | grep -E "^${TAG}_day[0-9]+(_step[0-9]+)?\.bin$" | sort | tail -1 || true
}

next_target() {
  local d=$1
  awk -v d="$d" -v q="$PER_YEAR" -v u="$UNTIL" 'BEGIN {
    for (k = 1; ; k++) {
      t = int(k * 365 / q + 0.5);
      if (t > d) { print (t < u ? t : u); exit }
    }
  }'
}

child=
stopping=
on_signal() {
  stopping=1
  if [ -n "$child" ] && kill -0 "$child" 2>/dev/null; then
    kill -TERM "$child" 2>/dev/null || true
    wait "$child" 2>/dev/null || true
  fi
  sync_logs
  exit 0
}
trap on_signal TERM INT
trap sync_logs EXIT

restore_from_drive
prepare_seed

date -u '+%Y-%m-%dT%H:%M:%SZ' > "$LOCAL_OUT/STARTED_${TAG}"
sync_one "$LOCAL_OUT/STARTED_${TAG}"

case "$DRIVER" in
  spinup)
    while [ -z "$stopping" ] && [ ! -f "$LOCAL_OUT/STOP_${TAG}" ] && [ ! -f "$DRIVE_DIR/STOP_${TAG}" ]; do
      cur=$(newest_day)
      if [ -z "$cur" ]; then
        if [ -n "${FROM:-}" ]; then
          cur=$(state_file_day "$FROM")
        else
          cur=0
        fi
      fi
      if [ "$cur" -ge "$UNTIL" ]; then
        echo "Target day $UNTIL reached (current day $cur)."
        break
      fi
      target=$(next_target "$cur")
      before_pos=$(newest_position)
      echo "=== Segment: $TAG day $cur -> $target (N=$N, MINUTES=$SEGMENT_MINUTES) ==="
      failures=0
      while [ -z "$stopping" ]; do
        N="$N" TAG="$TAG" DAYS="$target" MINUTES="$SEGMENT_MINUTES" KEEP="$KEEP" OUT="$LOCAL_OUT" SYNC_CMD="$SYNC_CMD" node "$SPINUP_CMD" &
        child=$!
        set +e
        wait "$child"
        rc=$?
        set -e
        child=
        sync_logs
        if [ "$rc" -eq 0 ]; then
          break
        fi
        if [ "$rc" -eq 2 ]; then
          echo "ERROR: NaN detected (exit 2); stopping run." >&2
          exit 2
        fi
        failures=$((failures + 1))
        echo "Segment failed (exit $rc), attempt $failures/3" >&2
        if [ "$failures" -ge 3 ]; then
          echo "ERROR: three consecutive segment failures; aborting." >&2
          exit "$rc"
        fi
        sleep 15
      done
      after_pos=$(newest_position)
      if [ -z "$stopping" ] && [ "$after_pos" = "$before_pos" ]; then
        echo "ERROR: segment exited 0 without saving a new snapshot (stuck at ${after_pos:-none})." >&2
        exit 1
      fi
    done
    ;;
  paired)
    PREFIX="$PREFIX" UNTIL="$UNTIL" PER_YEAR="$PER_YEAR" KEEP="$KEEP" SEGMENT_MINUTES="$SEGMENT_MINUTES" OUT="$LOCAL_OUT" SYNC_CMD="$SYNC_CMD" bash "$PAIRED_CMD" &
    child=$!
    wait "$child"
    child=
    ;;
  async)
    N="$N" PREFIX="$PREFIX" PER_YEAR="$PER_YEAR" KEEP="$KEEP" OUT="$LOCAL_OUT" SYNC_CMD="$SYNC_CMD" bash "$ASYNC_CMD" &
    child=$!
    wait "$child"
    child=
    ;;
  *)
    echo "ERROR: unsupported DRIVER '$DRIVER' (expected spinup, paired, or async)" >&2
    exit 2
    ;;
esac

if [ -z "$stopping" ]; then
  date -u '+%Y-%m-%dT%H:%M:%SZ' > "$LOCAL_OUT/ENDED_${TAG}"
  sync_one "$LOCAL_OUT/ENDED_${TAG}"
fi
