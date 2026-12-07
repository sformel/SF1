#!/usr/bin/env bash
#
# Upload one assay's reads for BioProject PRJNA745438 to your NCBI preload folder,
# so each SRA submission (16S, ITS, RNA-seq) gets its own remote folder.
#
#   ncbi_submission/upload.sh 16S          # check only: verifies files, sends nothing
#   ncbi_submission/upload.sh 16S --go     # upload to <upload folder>/SF1_16S
#
# Assays: 16S, ITS, RNAseq. Source: ncbi_upload_staging/<assay>/ (hard links to the
# raw reads; rebuild instructions in FILEZILLA_UPLOAD.md). The file set must equal the
# filename columns of SF1_SRA_metadata_<assay>.tsv, or the script refuses to run.
#
# Settings, all from environment variables (never stored in this repo). They come from
# the Submission Portal: your SRA submission -> file-upload step -> "FTP upload" /
# "Aspera command line".
#
#   NCBI_UPLOAD_FOLDER   required, your personal folder, e.g. uploads/jane.doe_a1b2c3d4
#   NCBI_UPLOAD_MODE     sftp (default; what the portal currently shows), ftp, or ascp.
#                        sftp and ftp need lftp: brew install lftp
#   NCBI_FTP_USER        sftp/ftp, default subftp
#   NCBI_FTP_PASS        sftp/ftp, required
#
# The portal shows the folder as a URL, e.g.
#   sftp://subftp@sftp-private.ncbi.nlm.nih.gov/uploads/jane.doe_a1b2c3d4/...
# NCBI_UPLOAD_FOLDER is the uploads/<name> part, without anything after it.
#   NCBI_ASPERA_KEY      ascp mode, required: path to the key file from the portal
#
# Re-running is safe: both modes resume partial files and skip complete ones.
# The preload folder expires after ~30 days of inactivity, so upload close to when
# you will finish the submission. Wait ~10 min after uploading before selecting the
# folder in the portal.

set -euo pipefail

usage() { sed -n '6,7p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }

ASSAY="${1:-}"; GO="${2:-}"
case "$ASSAY" in 16S|ITS|RNAseq) ;; *) usage ;; esac
[ -z "$GO" ] || [ "$GO" = "--go" ] || usage

cd "$(dirname "$0")/.."                     # repo root
SRC="ncbi_upload_staging/$ASSAY"
SHEET="ncbi_submission/SF1_SRA_metadata_$ASSAY.tsv"
REMOTE_SUB="SF1_$ASSAY"
[ -d "$SRC" ]   || { echo "Missing $SRC (see FILEZILLA_UPLOAD.md to rebuild it)."; exit 1; }
[ -f "$SHEET" ] || { echo "Missing $SHEET"; exit 1; }

# --- verify locally, always ---------------------------------------------------
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT

# Every filename* column of the SRA sheet, non-empty, as a sorted set.
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i ~ /^filename[0-9]*$/) c[i]=1; next}
            {for(i in c) if($i != "") print $i}' "$SHEET" | sort > "$tmp/expected"
(cd "$SRC" && find . -maxdepth 1 -type f ! -name '.*' | sed 's|^\./||' | sort) > "$tmp/staged"

if ! diff -q "$tmp/expected" "$tmp/staged" >/dev/null; then
  echo "File set in $SRC does not match $SHEET:"
  comm -23 "$tmp/expected" "$tmp/staged" | sed 's/^/  in sheet, not staged: /'
  comm -13 "$tmp/expected" "$tmp/staged" | sed 's/^/  staged, not in sheet: /'
  exit 1
fi

n=0; bytes=0; bad=0
while IFS= read -r f; do
  n=$((n + 1))
  size=$(stat -f%z "$SRC/$f"); links=$(stat -f%l "$SRC/$f")
  bytes=$((bytes + size))
  [ "$size" -gt 0 ] || { echo "ZERO-BYTE: $f"; bad=1; }
  [ "$links" -ge 2 ] || echo "WARNING: $f has link count $links (original copy missing?)"
done < "$tmp/staged"
[ "$bad" -eq 0 ] || exit 1

printf '%s: %d files, %.2f GB, match %s\n' "$ASSAY" "$n" \
       "$(awk -v b="$bytes" 'BEGIN{print b/1073741824}')" "$(basename "$SHEET")"

if [ "$GO" != "--go" ]; then
  echo "Check only, nothing sent. Add --go to upload to <NCBI_UPLOAD_FOLDER>/$REMOTE_SUB."
  exit 0
fi

# --- upload -------------------------------------------------------------------
FOLDER="${NCBI_UPLOAD_FOLDER:-}"
FOLDER="${FOLDER%/}"
[ -n "$FOLDER" ] || { echo "Set NCBI_UPLOAD_FOLDER (from the portal) first."; exit 1; }
MODE="${NCBI_UPLOAD_MODE:-sftp}"
DEST="$FOLDER/$REMOTE_SUB"

case "$MODE" in
  sftp|ftp)
    if [ "$MODE" = sftp ]; then URL="sftp://sftp-private.ncbi.nlm.nih.gov"
    else                        URL="ftp://ftp-private.ncbi.nlm.nih.gov"; fi
    command -v lftp >/dev/null || { echo "lftp not installed: brew install lftp"; exit 1; }
    [ -n "${NCBI_FTP_PASS:-}" ] || { echo "Set NCBI_FTP_PASS first."; exit 1; }
    # Credentials go to lftp in its command file (mode 600), not on the command line,
    # so the password does not show up in `ps`.
    umask 077
    {
      printf 'set ftp:passive-mode on\nset sftp:auto-confirm yes\n'
      printf 'set net:max-retries 10\nset net:reconnect-interval-base 15\n'
      printf 'open -u "%s,%s" %s\n' \
             "${NCBI_FTP_USER:-subftp}" "$NCBI_FTP_PASS" "$URL"
      printf 'mkdir -p -f "%s"\ncd "%s"\n' "$DEST" "$DEST"
      while IFS= read -r f; do printf 'put -c "%s/%s"\n' "$SRC" "$f"; done < "$tmp/staged"
      printf 'ls\nbye\n'
    } > "$tmp/cmds"
    echo "Uploading $n files to $DEST ($MODE via lftp) ..."
    lftp -f "$tmp/cmds" | tee "$tmp/remote_ls"

    # Compare remote sizes: the file's line in the server listing must contain its
    # exact local byte count as a field (layout varies by server, so no fixed column).
    missing=0
    while IFS= read -r f; do
      want=$(stat -f%z "$SRC/$f")
      line=$(awk -v f="$f" '$NF==f' "$tmp/remote_ls")
      if [ -z "$line" ]; then
        echo "ABSENT: $f"; missing=$((missing + 1))
      elif ! awk -v w="$want" '{for(i=1;i<NF;i++) if($i==w) ok=1} END{exit !ok}' <<<"$line"; then
        echo "SIZE MISMATCH: $f local=$want, server: $line"; missing=$((missing + 1))
      fi
    done < "$tmp/staged"
    if [ "$missing" -eq 0 ]; then
      echo "Done: all $n files on the server with matching sizes in $DEST."
    else
      echo "$missing file(s) missing or wrong size. Re-run the same command to resume."
      exit 1
    fi
    ;;

  ascp)
    command -v ascp >/dev/null || { echo "ascp not on PATH (install IBM Aspera Connect)."; exit 1; }
    KEY="${NCBI_ASPERA_KEY:-}"
    [ -f "$KEY" ] || { echo "Set NCBI_ASPERA_KEY to the key file from the portal."; exit 1; }
    sed "s|^|$SRC/|" "$tmp/staged" > "$tmp/filelist"
    echo "Uploading $n files to $DEST (Aspera) ..."
    # -k 1 resumes partial files; -d creates the destination folder.
    ascp -i "$KEY" -QT -l 300m -k 1 -d --file-list="$tmp/filelist" \
         "subasp@upload.ncbi.nlm.nih.gov:$DEST"
    echo "Done. Confirm $n files in $REMOTE_SUB on the portal's file-upload step."
    ;;

  *) echo "Unknown NCBI_UPLOAD_MODE: $MODE (sftp, ftp or ascp)"; exit 1 ;;
esac
