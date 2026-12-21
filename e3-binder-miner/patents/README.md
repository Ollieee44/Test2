# Patent PDFs for activity-table extraction

Drop a patent **PDF** in this folder to let the *Patent warhead scan* workflow
extract its per-example biological-activity table (`--pdf`). The patent's
plain-text feed usually drops that table (it's a page image, or its layout is lost
on linearisation), so the PDF is the way to recover it.

## Add one from your browser (no git needed)

1. In GitHub, open this `patents/` folder → **Add file ▸ Upload files**.
2. Drag the PDF in and commit. (The web uploader allows files up to **25 MB**; for
   larger PDFs use `git`/Git LFS, or paste a direct URL at run time — see below.)
3. **That's it — committing a PDF here auto-starts the scan** (full reconstruction
   included) under **Actions ▸ Patent warhead scan**. Open the latest run to watch
   it; its **job summary** shows the results inline, and the `patent-warhead-scan`
   artifact holds the files.

Every auto-run scans **every** PDF in this folder. To scan just a selection (or to
re-run without changing files), use **Actions ▸ Patent warhead scan ▸ Run
workflow** and type specific numbers in *patents* (blank = all). Each run's job
summary opens with a *"Patent PDFs available in `patents/`"* list, so you can see
what is here and what the numbers are without opening files.

The run's `patent-warhead-scan` artifact includes `activity_<patent>.csv`, the
cropped `tables_<patent>/*.png`, and (with reconstruct) the activity folded into
`reconstructions.{csv,sdf,xlsx,html}`.

## Naming

Name the file so the patent number shows (e.g. `WO2026215237A1.pdf`); a messy
prefix is fine (`…-WO2026215237A1_almirall.pdf` still resolves). Files with no
recognisable number are ignored. These PDFs are large and committed only for
convenience — delete ones you no longer need.

## Alternatives

- **Direct URL:** put the patent number in *patents* and a direct-download link in
  *pdf_url*; the job fetches it into this folder. (WO/PCT applications are
  generally *not* openly downloadable, so a URL works mainly for US-grant PDFs or a
  file you host yourself.)
- **Run locally:** `python -m e3miner.patent_scan --pdf-dir patents --reconstruct -o out`
  (scans this whole folder), or `... <PN> --pdf <file.pdf> ...` for one file.
