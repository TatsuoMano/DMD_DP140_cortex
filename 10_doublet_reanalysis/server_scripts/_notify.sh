#!/usr/bin/env bash
# _notify.sh: shared Telegram notification code of the doublet reanalysis (2026-10-20; review F16, F17).
# Sourced by run_stage1.sh and run_downstream.sh; called as a command by the 05 R scripts when they run alone:
#   bash _notify.sh notify "<message>"     normal message: sent now between 06:00 and 23:00 JST, else held in the queue
#   bash _notify.sh error  "<message>"     error: sent at once at any hour
#   bash _notify.sh flush                  send the held messages now if it is not quiet time
#   bash _notify.sh sender                 the independent sender (started by nt_ensure_sender, not by hand)
#   bash _notify.sh watch "<label>" <pid>  progress message every NOTIFY_PROGRESS_SEC while <pid> runs
#
# Rules: messages between 23:00 and 06:00 JST are appended to a queue; a sender process that is independent of the job
# sends them at 06:00 (it polls the clock every NOTIFY_POLL_SEC). The sender is detached by a double fork plus setsid: its
# parent is a short-lived subshell, so it is reparented away from the job and from the watchdog, and it runs in its own
# session; its real PID is written to <queue>.sender.pid under the queue lock (audit R11). Every queue operation runs under
# flock on <queue>.lock. A message leaves the queue only when the send succeeded; a message whose immediate send failed is
# queued for the sender. TZ is Asia/Tokyo.
# Length (audit R04): Telegram's sendMessage takes at most 4,096 characters. The morning batch is cut into parts of at most
# NOTIFY_MAX_CHARS characters (default 3,800, heading included); under the queue lock the parts are fixed, sent in order,
# and only the lines of parts that were sent leave the queue. When a part fails, it and everything after it stay in the
# queue (a line split across parts keeps its unsent remainder). A single line longer than a part is split. Immediate
# messages longer than the limit are split the same way; such a message stops at the first failed part and only its unsent
# remainder is queued (audit S01). Before each part of a normal message or of the morning batch the quiet hours are checked
# again; once 23:00 has passed, the sent position is kept and the rest waits in the queue for 06:00 (S02). Errors are exempt.
# Dry runs (NOTIFY_DRY=1): nothing is sent, no sender is started, the real queue is neither read nor modified; the helper
# only writes what it would do to NOTIFY_DRY_LOG (default: stderr).
#
# Environment:
#   NOTIFY_CMD           notifier, default ~/bin/notify_telegram.sh (tests point it at a stub)
#   NOTIFY_QUEUE         queue file, default <reanalysis root>/logs/notify_queue.txt (shared by both drivers and 05)
#   NOTIFY_DRY           1 = dry run
#   NOTIFY_DRY_LOG       where a dry run logs
#   NOTIFY_LOG           log of every message handled (default <queue dir>/notifications.log)
#   NOTIFY_POLL_SEC      sender poll interval, default 60
#   NOTIFY_PROGRESS_SEC  progress interval, default 1800
#   NOTIFY_MAX_CHARS     longest message sent, default 3800 (Telegram's limit is 4096)
#   NOTIFY_CLOCK_FILE    TEST ONLY: a file holding HH:MM used instead of the JST clock
export TZ=Asia/Tokyo

NT_SELF=$(readlink -f "${BASH_SOURCE[0]}")
if [[ -z ${NOTIFY_QUEUE:-} ]]; then   # fallback for the 05 scripts that call this file as a command; the drivers pass NOTIFY_QUEUE
  _nt_host=$(hostname -s 2>/dev/null || hostname)
  case "${_nt_host,,}" in   # lower case (review of 2026-10-21): the host name is the trx40 server
    *trx40*) NOTIFY_QUEUE=$HOME/projects/DMD-research/doublet_reanalysis_2026-10-20/logs/notify_queue.txt ;;
    *)       NOTIFY_QUEUE=${DMD_SCI3_ROOT}/doublet_reanalysis_2026-10-20/logs/notify_queue.txt ;;
  esac
fi
NOTIFY_CMD=${NOTIFY_CMD:-$HOME/bin/notify_telegram.sh}
NOTIFY_DRY=${NOTIFY_DRY:-0}
NOTIFY_POLL_SEC=${NOTIFY_POLL_SEC:-60}
NOTIFY_PROGRESS_SEC=${NOTIFY_PROGRESS_SEC:-1800}
NOTIFY_MAX_CHARS=${NOTIFY_MAX_CHARS:-3800}
NOTIFY_LOG=${NOTIFY_LOG:-$(dirname "$NOTIFY_QUEUE")/notifications.log}
export NOTIFY_QUEUE NOTIFY_CMD NOTIFY_DRY NOTIFY_POLL_SEC NOTIFY_PROGRESS_SEC NOTIFY_LOG NOTIFY_MAX_CHARS
[[ -n ${NOTIFY_CLOCK_FILE:-} ]] && export NOTIFY_CLOCK_FILE
[[ -n ${NOTIFY_DRY_LOG:-} ]] && export NOTIFY_DRY_LOG

nt_now() {      # HH:MM, JST or the test clock
  if [[ -n ${NOTIFY_CLOCK_FILE:-} && -r $NOTIFY_CLOCK_FILE ]]; then head -c 5 "$NOTIFY_CLOCK_FILE"; else date +%H:%M; fi
}
nt_hour() { local t; t=$(nt_now); echo $((10#${t%%:*})); }
nt_quiet() { local h; h=$(nt_hour); (( h >= 23 || h < 6 )); }
nt_dry() { echo "$(date '+%F %T') [clock $(nt_now)] DRY (nothing sent or queued): $*" >> "${NOTIFY_DRY_LOG:-/dev/stderr}"; }
nt_log() { mkdir -p "$(dirname "$NOTIFY_LOG")"; echo "$(date '+%F %T') [clock $(nt_now)] $*" >> "$NOTIFY_LOG"; }
nt_send() { "$NOTIFY_CMD" "$1" > /dev/null 2>&1; }   # one message, at most NOTIFY_MAX_CHARS characters
# nt_send_long <message> <normal|error>: any length, split into numbered parts of at most NOTIFY_MAX_CHARS, sent in order.
# It stops at the first part that fails (audit S01) and, for a normal message, before any part once the quiet hours have
# begun (S02; errors are exempt). It then leaves the unsent remainder (that part and everything after it) in NT_UNSENT and
# returns 1 (send failed) or 2 (quiet hours); the caller queues NT_UNSENT only, never the parts already sent.
# Explicit return codes throughout: a bare return inside a trap handler returns the pre-trap status.
NT_UNSENT=""
nt_send_long() {
  local LC_ALL=C.UTF-8 msg=$1 kind=${2:-normal} room off m i=0 part
  NT_UNSENT=""
  if (( ${#msg} <= NOTIFY_MAX_CHARS )); then room=${#msg}; m=1; else room=$(( NOTIFY_MAX_CHARS - 20 )); m=$(( (${#msg} + room - 1) / room )); fi
  for (( off = 0; off < ${#msg}; off += room )); do
    i=$(( i + 1 ))
    if [[ $kind != error ]] && nt_quiet; then NT_UNSENT=${msg:off}; nt_log "quiet hours began before part $i/$m; the rest is held"; return 2; fi
    if (( m == 1 )); then part=$msg; else part="(part $i/$m) ${msg:off:room}"; fi
    if ! nt_send "$part"; then NT_UNSENT=${msg:off}; nt_log "part $i/$m failed; parts 1-$(( i - 1 )) were sent"; return 1; fi
  done
  return 0
}

# Runs "$@" while holding the queue lock (waits up to 120 s). Safe under set -e and an ERR trap: the return code of "$@"
# is passed back, never raised. NT_LOCK_FD is closed in any child started under the lock.
NT_LOCK_FD=""
nt_locked() {
  mkdir -p "$(dirname "$NOTIFY_QUEUE")"
  local rc=0
  exec {NT_LOCK_FD}>>"$NOTIFY_QUEUE.lock"
  if ! flock -w 120 "$NT_LOCK_FD"; then exec {NT_LOCK_FD}>&-; nt_log "queue lock timeout"; return 1; fi
  if "$@"; then rc=0; else rc=$?; fi
  exec {NT_LOCK_FD}>&-
  return $rc
}
# Closes every inherited descriptor above 2 (lock files of the drivers, the queue lock), except bash's script fd 255.
nt_close_inherited_fds() {
  local f n
  for f in /proc/$$/fd/*; do n=${f##*/}; [[ $n =~ ^[0-9]+$ ]] || continue; (( n > 2 && n < 255 )) && eval "exec $n>&-" 2>/dev/null; done
  return 0
}
_nt_enqueue() { echo "$(nt_now) $1" >> "$NOTIFY_QUEUE"; }
_nt_flush() {   # under the lock: send the queue in parts of at most NOTIFY_MAX_CHARS; keep the failed part and the rest
  [[ -s $NOTIFY_QUEUE ]] || return 0
  nt_quiet && return 0
  local LC_ALL=C.UTF-8
  local head="[DMD-research] doublet reanalysis, held overnight" room n i off L body="" bl=0 bo=0 m u tmp
  local -a lines ut ul uo
  mapfile -t lines < "$NOTIFY_QUEUE"; n=${#lines[@]}
  room=$(( NOTIFY_MAX_CHARS - ${#head} - 20 ))     # 20 leaves room for " (part 999/999): "
  for (( i = 0; i < n; i++ )); do                  # fix the parts: text, first line, offset into that line
    L=${lines[i]}
    if (( ${#L} > room )); then                    # a line longer than a part is split
      if [[ -n $body ]]; then ut+=("$body"); ul+=("$bl"); uo+=("$bo"); body=""; fi
      for (( off = 0; off < ${#L}; off += room )); do ut+=("${L:off:room}"); ul+=("$i"); uo+=("$off"); done
    elif [[ -z $body ]]; then body=$L; bl=$i; bo=0
    elif (( ${#body} + 1 + ${#L} <= room )); then body+=";$L"
    else ut+=("$body"); ul+=("$bl"); uo+=("$bo"); body=$L; bl=$i; bo=0
    fi
  done
  [[ -z $body ]] || { ut+=("$body"); ul+=("$bl"); uo+=("$bo"); }
  m=${#ut[@]}
  for (( u = 0; u < m; u++ )); do
    local why=""
    if nt_quiet; then why="quiet hours began"            # S02: no new normal part after 23:00
    elif ! nt_send "$head (part $((u + 1))/$m): ${ut[u]}"; then why="part $((u + 1)) failed"; fi
    if [[ -n $why ]]; then
      tmp=$NOTIFY_QUEUE.tmp.$$
      { (( ul[u] > 0 )) && printf '%s\n' "${lines[@]:0:ul[u]}"; (( uo[u] > 0 )) && printf '%s\n' "${lines[ul[u]]:0:uo[u]}"; true; } >> "$NOTIFY_QUEUE.sent"
      { printf '%s\n' "${lines[ul[u]]:uo[u]}"; (( ul[u] + 1 < n )) && printf '%s\n' "${lines[@]:ul[u]+1}"; true; } > "$tmp"
      mv "$tmp" "$NOTIFY_QUEUE"
      nt_log "flush: sent $u of $m parts; $why, part $((u + 1)) and the rest stay in the queue ($(wc -l < "$NOTIFY_QUEUE") lines)"
      return 1
    fi
  done
  cat "$NOTIFY_QUEUE" >> "$NOTIFY_QUEUE.sent"; : > "$NOTIFY_QUEUE"; nt_log "flushed the queue ($n lines in $m parts)"
  return 0
}
_nt_sender_alive() { local p; p=$(cat "$NOTIFY_QUEUE.sender.pid" 2>/dev/null || true); [[ -n $p ]] && kill -0 "$p" 2>/dev/null; }
_nt_ensure_sender() {   # under the lock: start a detached sender unless a live one owns the queue
  [[ -s $NOTIFY_QUEUE ]] || return 0
  _nt_sender_alive && return 0
  local pid
  # double fork: the subshell starts the sender in the background and exits at once, so the sender is reparented (it is
  # never a child of the job or of the watchdog); setsid gives it its own session. The subshell is not a process-group
  # leader's direct exec, so setsid does not fork again and $! is the sender's real PID (the sender re-checks it).
  pid=$( ( setsid bash "$NT_SELF" sender >> "$NOTIFY_QUEUE.sender.log" 2>&1 < /dev/null {NT_LOCK_FD}>&- & echo $! ) )
  echo "$pid" > "$NOTIFY_QUEUE.sender.pid"
  nt_log "started sender pid $pid"
}

nt_flush() { [[ $NOTIFY_DRY == 1 ]] && { nt_dry "flush"; return 0; }; nt_locked _nt_flush; }
nt_ensure_sender() { [[ $NOTIFY_DRY == 1 ]] && { nt_dry "ensure sender"; return 0; }; nt_locked _nt_ensure_sender; }

_nt_queue_and_sender() { _nt_enqueue "$1"; _nt_ensure_sender; }
nt_notify() {   # normal message
  local msg=$1
  if [[ $NOTIFY_DRY == 1 ]]; then nt_dry "notify: $msg$(nt_quiet && echo ' (quiet hours: would be held for 06:00)')"; return 0; fi
  nt_log "notify: $msg"
  if nt_quiet; then nt_locked _nt_queue_and_sender "$msg"; nt_log "held for 06:00"; return 0; fi
  nt_locked _nt_flush || true
  local rc=0
  nt_send_long "$msg" normal || rc=$?
  if (( rc != 0 )); then
    nt_log "$( (( rc == 2 )) && echo 'quiet hours began' || echo 'send failed'); the unsent remainder (${#NT_UNSENT} characters) is queued"
    nt_locked _nt_queue_and_sender "$NT_UNSENT"
  fi
  return 0
}
nt_error() {    # error: at once, any hour
  local msg=$1
  if [[ $NOTIFY_DRY == 1 ]]; then nt_dry "error: $msg"; return 0; fi
  nt_log "error: $msg"
  local rc=0
  nt_send_long "$msg" error || rc=$?
  if (( rc != 0 )); then
    nt_log "error send failed; the unsent remainder (${#NT_UNSENT} characters) is queued for the sender"
    if [[ $NT_UNSENT == "$msg" ]]; then nt_locked _nt_queue_and_sender "ERROR $NT_UNSENT"; else nt_locked _nt_queue_and_sender "ERROR (continued) $NT_UNSENT"; fi
  fi
  return 0
}

# The independent sender: waits until 06:00 (polling), sends, exits when the queue is empty.
_nt_sender_step() {   # under the lock; return 0 = done (queue empty), 1 = keep waiting
  local me=$1 p; p=$(cat "$NOTIFY_QUEUE.sender.pid" 2>/dev/null || true)
  if [[ -n $p && $p != "$me" ]] && kill -0 "$p" 2>/dev/null; then return 0; fi   # another sender owns the queue
  [[ $p == "$me" ]] || { echo "$me" > "$NOTIFY_QUEUE.sender.pid"; nt_log "sender $me took over the pidfile (was ${p:-empty})"; }
  _nt_flush || true
  if [[ ! -s $NOTIFY_QUEUE ]]; then rm -f "$NOTIFY_QUEUE.sender.pid"; return 0; fi
  return 1
}
nt_sender() {
  [[ $NOTIFY_DRY == 1 ]] && { nt_dry "sender"; return 0; }
  nt_close_inherited_fds
  local me=$$
  while :; do
    if nt_locked _nt_sender_step "$me"; then nt_log "sender $me exits"; return 0; fi
    sleep "$NOTIFY_POLL_SEC"
  done
}

# Progress every NOTIFY_PROGRESS_SEC while <pid> runs (checked every 10 s, so the loop ends soon after <pid>). The loop keeps
# the PID of its own sleep and, on SIGTERM, kills only that sleep and exits; nt_watch_stop sends SIGTERM to the loop's
# recorded PID only. Nothing else is signalled: in particular a sender that the loop started (when a progress message was
# the first held one) is detached and is never touched (audit R11). The loop drops the caller's ERR/EXIT traps and
# errexit: a stopped sleep must not look like a job failure.
nt_watch() {
  trap - ERR EXIT INT; set +eE
  local label=$1 pid=$2 t0=$SECONDS next=$NOTIFY_PROGRESS_SEC chunk
  NT_WATCH_SLEEP_PID=""
  trap '[[ -n $NT_WATCH_SLEEP_PID ]] && kill "$NT_WATCH_SLEEP_PID" 2>/dev/null; exit 0' TERM
  chunk=$(( NOTIFY_PROGRESS_SEC < 10 ? NOTIFY_PROGRESS_SEC : 10 ))
  while :; do
    sleep "$chunk" & NT_WATCH_SLEEP_PID=$!
    wait "$NT_WATCH_SLEEP_PID"; NT_WATCH_SLEEP_PID=""
    kill -0 "$pid" 2>/dev/null || return 0
    if (( SECONDS - t0 >= next )); then
      nt_notify "$label: still running ($(( (SECONDS - t0) / 60 )) min)"; next=$(( next + NOTIFY_PROGRESS_SEC ))
    fi
  done
}
NT_WATCH_PID=""
nt_watch_start() { nt_watch_stop; nt_watch "$1" "${2:-$$}" & NT_WATCH_PID=$!; }
nt_watch_stop() {   # SIGTERM to the recorded watchdog PID only; its trap stops its own sleep
  if [[ -n ${NT_WATCH_PID:-} ]]; then
    kill -TERM "$NT_WATCH_PID" 2>/dev/null || true
    wait "$NT_WATCH_PID" 2>/dev/null || true
    NT_WATCH_PID=""
  fi
}

if [[ ${BASH_SOURCE[0]} == "$0" ]]; then
  set -uo pipefail
  case "${1:-}" in
    notify) nt_notify "$2" ;;
    error)  nt_error "$2" ;;
    flush)  nt_flush ;;
    sender) nt_sender ;;
    watch)  nt_close_inherited_fds; nt_watch "$2" "$3" ;;
    *) echo "usage: _notify.sh notify|error <message> | flush | sender | watch <label> <pid>" >&2; exit 64 ;;
  esac
fi
