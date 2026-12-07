# Uploading the reads with FileZilla

**Command-line alternative:** `ncbi_submission/upload.sh` uploads over SFTP with lftp
(`brew install lftp`). `upload.sh --test` sends one small 16S file; `upload.sh all --go`
sends 16S, ITS and RNA-seq to `SF1_16S`, `SF1_ITS` and `SF1_RNA`. It checks each staging
folder against its SRA sheet first, skips files already complete on the server, shows
progress, and verifies remote sizes at the end. See the header of the script for settings.

A staging folder holds exactly the 104 files to submit, so you can drag one folder
instead of picking files out of directories that also contain things that must NOT
be submitted (the NC_SF1_01 negative controls, 16S test.fq, the filtered/ subfolder,
PDFs and md5 manifests).

    /Users/thedatapatch/github/SF1/ncbi_upload_staging/

It is built from `upload_filelist.txt` using **hard links**, so it consumes no extra
disk despite showing 104 GB. Deleting it is safe and will not touch the originals:

    rm -rf ncbi_upload_staging          # rebuild any time with the loop in git log

## Credentials

From the Submission Portal: your SRA submission -> the file-upload step -> "FTP or
Aspera Command Line". NCBI shows a host, username, password and a personal upload
folder path. They are per-account, not per-submission, and are not stored in this repo.

## FileZilla settings

**Site Manager -> New Site**

| Setting | Value |
|---|---|
| Protocol | SFTP - SSH File Transfer Protocol |
| Host | `sftp-private.ncbi.nlm.nih.gov` (port 22) |
| Logon Type | Normal |
| User / Password | from the portal |

As of 2026-12 the portal gives an SFTP URL, `sftp://subftp@sftp-private.ncbi.nlm.nih.gov/uploads/<name>`,
which replaced the older plain-FTP host.

**Transfer Settings tab**

| Setting | Value |
|---|---|
| Limit simultaneous connections | tick, max 5 |

**Then, before transferring:** Transfer menu -> Transfer type -> **Binary**.

Binary matters. ASCII mode silently corrupts gzip files, and you would not find out
until NCBI failed to decompress them, after the whole 104 GB had gone up.

Capping connections at 5 or fewer is NCBI's request; more will get throttled or refused.

## Doing the upload

1. Connect. On the remote side, open the upload folder the portal gave you.
2. Create a subfolder for this submission, e.g. `PRJNA745438_SF1`.
3. On the local side, open `ncbi_upload_staging`.
4. Select all 104 files and drag them across. Do not drag the folder itself if you
   want them flat in the subfolder - select the contents.
5. Leave it running. FileZilla resumes interrupted transfers: right-click a failed
   item in the queue and choose Resume, or reconnect and it will offer to resume.

Roughly 104 GB total, of which 103 GB is the RNA-seq. At 100 Mbit/s expect about
2.5 hours; at 20 Mbit/s, closer to 12.

## After it finishes

- Confirm the remote folder lists **104** files and the sizes match.
- Wait about 10 minutes before selecting the folder in the portal. NCBI scans the
  preload area on a delay and the folder will look empty if you check immediately.
- The preload folder expires after roughly 30 days of inactivity.

## Verifying afterwards

`ncbi_submission/md5_verification.log` records that all 104 local files matched the
original Novogene and Duke md5 manifests. If NCBI reports a corrupt file, re-run:

    python3 build_ncbi_metadata.py --md5

If that still passes locally, the corruption happened in transit - the usual cause
is ASCII rather than binary transfer mode.
