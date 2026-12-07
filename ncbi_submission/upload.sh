#!/usr/bin/env bash
#
# Upload the reads for BioProject PRJNA745438 to your NCBI preload folder, one remote
# folder per SRA submission.
#
#   ncbi_submission/upload.sh all            # check only: verifies files, sends nothing
#   ncbi_submission/upload.sh --test         # upload ONE small 16S file, verify it
#   ncbi_submission/upload.sh 16S --go       # upload one assay (16S, ITS or RNAseq)
#   ncbi_submission/upload.sh all --go       # upload 16S, then ITS, then RNAseq
#
# Assay -> local source -> remote folder (under NCBI_UPLOAD_FOLDER):
#   16S    ncbi_upload_staging/16S/      SF1_16S
#   ITS    ncbi_upload_staging/ITS/      SF1_ITS
#   RNAseq ncbi_upload_staging/RNAseq/   SF1_RNA
# Staging folders are hard links to the raw reads (rebuild: FILEZILLA_UPLOAD.md). Each
# must hold exactly the files named in SF1_SRA_metadata_<assay>.tsv, or nothing is sent.
#
# Settings come from environment variables, never from this repo. The portal (SRA
# submission -> file-upload step) shows the folder as a URL such as
#   sftp://subftp@sftp-private.ncbi.nlm.nih.gov/uploads/jane.doe_a1b2c3d4/...
#
#   NCBI_UPLOAD_FOLDER   required: the uploads/<name> part of that URL, nothing after it
#   NCBI_FTP_PASS        the password from the same page; prompted for if unset
#   NCBI_FTP_USER        default subftp
#   NCBI_UPLOAD_MODE     sftp (default) or ftp, both via lftp (brew install lftp);
#                        or ascp (IBM Aspera, needs NCBI_ASPERA_KEY = key file path)
#   NCBI_PARALLEL        files transferred at once, default 3 (NCBI asks for <= 5)
#   NCBI_URL_OVERRIDE    testing only: another lftp URL in place of NCBI's server
#
# Re-running is safe: partial files resume, complete ones are skipped (compared by
# size). The preload folder expires after ~30 days of inactivity. Wait ~10 min after
# uploading before selecting the folder in the portal.

set -euo pipefail

usage() { sed -n '6,9p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }

ASSAYS=""; GO=0; TEST=0
for a in "$@"; do
  case "$a" in
    16S|ITS|RNAseq) ASSAYS="$ASSAYS $a" ;;
    all)            ASSAYS="16S ITS RNAseq" ;;
    --go)           GO=1 ;;
    --test)         TEST=1; GO=1; ASSAYS="16S" ;;
    *)              usage ;;
  esac
done
[ -n "$ASSAYS" ] || usage

remote_name() { case "$1" in 16S) echo SF1_16S ;; ITS) echo SF1_ITS ;; RNAseq) echo SF1_RNA ;; esac; }
gb() { awk -v b="$1" 'BEGIN{printf "%.2f GB", b/1073741824}'; }
hms() { printf '%dh%02dm%02ds' $(($1/3600)) $(($1%3600/60)) $(($1%60)); }

cd "$(dirname "$0")/.."                       # repo root
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
umask 077                                     # tmp files may hold the password

# --- verify locally, always ---------------------------------------------------
# verify <assay>: writes $tmp/<assay>.files (sorted names) and $tmp/<assay>.bytes
verify() {
  local assay="$1" src="ncbi_upload_staging/$1" sheet="ncbi_submission/SF1_SRA_metadata_$1.tsv"
  [ -d "$src" ]   || { echo "Missing $src (see FILEZILLA_UPLOAD.md to rebuild it)."; exit 1; }
  [ -f "$sheet" ] || { echo "Missing $sheet"; exit 1; }
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i ~ /^filename[0-9]*$/) c[i]=1; next}
              {for(i in c) if($i != "") print $i}' "$sheet" | sort > "$tmp/$assay.expected"
  (cd "$src" && find . -maxdepth 1 -type f ! -name '.*' | sed 's|^\./||' | sort) > "$tmp/$assay.files"
  if ! diff -q "$tmp/$assay.expected" "$tmp/$assay.files" >/dev/null; then
    echo "File set in $src does not match $sheet:"
    comm -23 "$tmp/$assay.expected" "$tmp/$assay.files" | sed 's/^/  in sheet, not staged: /'
    comm -13 "$tmp/$assay.expected" "$tmp/$assay.files" | sed 's/^/  staged, not in sheet: /'
    exit 1
  fi
  local n=0 bytes=0 size links f
  while IFS= read -r f; do
    n=$((n + 1)); size=$(stat -f%z "$src/$f"); links=$(stat -f%l "$src/$f")
    bytes=$((bytes + size))
    [ "$size" -gt 0 ] || { echo "ZERO-BYTE: $src/$f"; exit 1; }
    [ "$links" -ge 2 ] || echo "WARNING: $src/$f has link count $links (original copy missing?)"
  done < "$tmp/$assay.files"
  echo "$bytes" > "$tmp/$assay.bytes"
  printf '  %-7s %3d files  %10s  -> %s\n' "$assay" "$n" "$(gb "$bytes")" "$(remote_name "$assay")"
}

echo "Local check:"
for a in $ASSAYS; do verify "$a"; done

if [ "$TEST" -eq 1 ]; then
  # Smallest 16S file only. It lands in SF1_16S, where the full run will skip it.
  f=$(cd ncbi_upload_staging/16S && ls -S | tail -1)
  echo "$f" > "$tmp/16S.files"; stat -f%z "ncbi_upload_staging/16S/$f" > "$tmp/16S.bytes"
  echo "Test mode: uploading only $f ($(gb "$(cat "$tmp/16S.bytes")"))"
fi

if [ "$GO" -eq 0 ]; then
  echo "Check only, nothing sent. Add --go to upload (or --test for one small file)."
  exit 0
fi

# --- settings -----------------------------------------------------------------
FOLDER="${NCBI_UPLOAD_FOLDER:-}"; FOLDER="${FOLDER%/}"
[ -n "$FOLDER" ] || { echo "Set NCBI_UPLOAD_FOLDER (the uploads/<name> part of the portal URL)."; exit 1; }
case "$FOLDER" in uploads/*) ;; *) echo "NCBI_UPLOAD_FOLDER should start with uploads/ (got: $FOLDER)"; exit 1 ;; esac
MODE="${NCBI_UPLOAD_MODE:-sftp}"
PAR="${NCBI_PARALLEL:-3}"

case "$MODE" in
  sftp) URL="${NCBI_URL_OVERRIDE:-sftp://sftp-private.ncbi.nlm.nih.gov}" ;;
  ftp)  URL="ftp://ftp-private.ncbi.nlm.nih.gov" ;;
  ascp) command -v ascp >/dev/null || { echo "ascp not on PATH (install IBM Aspera Connect)."; exit 1; }
        [ -f "${NCBI_ASPERA_KEY:-}" ] || { echo "Set NCBI_ASPERA_KEY to the key file from the portal."; exit 1; } ;;
  *)    echo "Unknown NCBI_UPLOAD_MODE: $MODE (sftp, ftp or ascp)"; exit 1 ;;
esac

if [ "$MODE" != ascp ]; then
  command -v lftp >/dev/null || { echo "lftp not installed: brew install lftp"; exit 1; }
  if [ -z "${NCBI_FTP_PASS:-}" ]; then
    [ -t 0 ] || { echo "Set NCBI_FTP_PASS (no terminal to prompt on)."; exit 1; }
    read -rsp "NCBI upload password: " NCBI_FTP_PASS; echo
  fi
  # Connection preamble, kept in a 600 file so the password never appears in `ps`.
  {
    printf 'set ftp:passive-mode on\nset sftp:auto-confirm yes\n'
    printf 'set net:max-retries 10\nset net:reconnect-interval-base 15\nset net:timeout 60\n'
    printf 'set xfer:clobber on\n'
    printf 'open -u "%s,%s" %s\n' "${NCBI_FTP_USER:-subftp}" "$NCBI_FTP_PASS" "$URL"
  } > "$tmp/open"
fi

# --- upload one assay -----------------------------------------------------------
upload() {
  local assay="$1" src="ncbi_upload_staging/$1" dest="$FOLDER/$(remote_name "$1")"
  local n bytes f
  n=$(wc -l < "$tmp/$assay.files" | tr -d ' '); bytes=$(cat "$tmp/$assay.bytes")
  echo
  echo "=== [$2] $assay: $n files, $(gb "$bytes") -> $dest ($MODE) ==="
  local t0=$SECONDS

  if [ "$MODE" = ascp ]; then
    sed "s|^|$src/|" "$tmp/$assay.files" > "$tmp/$assay.list"
    # -k 1 resumes partial files; -d creates the destination. ascp shows its own progress.
    ascp -i "$NCBI_ASPERA_KEY" -QT -l 300m -k 1 -d --file-list="$tmp/$assay.list" \
         "subasp@upload.ncbi.nlm.nih.gov:$dest"
    echo "$assay done in $(hms $((SECONDS - t0))). Check the file count in the portal."
    return
  fi

  # List the server folder (creating it if needed) and work out which files still need
  # sending: absent, or a partial file. Complete files are skipped, so a re-run
  # resumes where it stopped.
  remote_check "$assay" "$src" "$dest" "mkdir -p -f \"$dest\""
  local todo; todo=$(wc -l < "$tmp/$assay.todo" | tr -d ' ')
  if [ "$todo" -eq 0 ]; then
    echo "All $n files already on the server with matching sizes; nothing to send."
  else
    local tbytes=0
    while IFS= read -r f; do tbytes=$((tbytes + $(stat -f%z "$src/$f"))); done < "$tmp/$assay.todo"
    echo "Sending $todo files ($(gb "$tbytes")); $((n - todo)) already complete. $PAR at a time."
    # mput -c resumes partial files. lftp draws a live status line (file, %, rate, ETA)
    # in a terminal. Its exit code is not trusted; the size check below decides.
    {
      cat "$tmp/open"
      printf 'cd "%s"\nmput -c -P %s' "$dest" "$PAR"
      while IFS= read -r f; do printf ' "%s/%s"' "$src" "$f"; done < "$tmp/$assay.todo"
      printf '\nbye\n'
    } > "$tmp/$assay.up"
    lftp -f "$tmp/$assay.up" || true
    remote_check "$assay" "$src" "$dest" ""
  fi

  local secs=$((SECONDS - t0)) left; left=$(wc -l < "$tmp/$assay.todo" | tr -d ' ')
  if [ "$left" -eq 0 ]; then
    echo "$assay OK: all $n files on the server, sizes match. $(hms $secs)."
  else
    sed 's/^/  not complete on server: /' "$tmp/$assay.todo"
    echo "$assay: $left of $n files missing or wrong size. Re-run the same command to resume."
    echo "(A file LARGER on the server than locally will not resume: delete it there first.)"
    exit 1
  fi
}

# remote_check <assay> <src> <dest> <extra lftp command run before cd>
# Lists <dest> and writes $tmp/<assay>.todo: files absent there or whose line in the
# listing lacks their exact local byte count (layout varies by server, so no fixed column).
remote_check() {
  local assay="$1" src="$2" dest="$3" pre="$4" f want line
  { cat "$tmp/open"; [ -z "$pre" ] || echo "$pre"; printf 'cd "%s"\nls\nbye\n' "$dest"; } > "$tmp/$assay.ls.cmd"
  lftp -f "$tmp/$assay.ls.cmd" > "$tmp/$assay.remote" || { echo "Could not list $dest on the server."; exit 1; }
  : > "$tmp/$assay.todo"
  while IFS= read -r f; do
    want=$(stat -f%z "$src/$f")
    line=$(awk -v f="$f" '$NF==f' "$tmp/$assay.remote")
    [ -n "$line" ] && awk -v w="$want" '{for(i=1;i<NF;i++) if($i==w) ok=1} END{exit !ok}' <<<"$line" \
      || echo "$f" >> "$tmp/$assay.todo"
  done < "$tmp/$assay.files"
}

total=$(echo $ASSAYS | wc -w | tr -d ' '); i=0; T0=$SECONDS
for a in $ASSAYS; do i=$((i + 1)); upload "$a" "$i/$total"; done
echo
echo "All done in $(hms $((SECONDS - T0))). Wait ~10 minutes, then pick the folder(s) in the portal."
